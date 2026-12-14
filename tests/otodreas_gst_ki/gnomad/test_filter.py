import json
import logging
from pathlib import Path
from typing import Any

import duckdb
import polars as pl
import pytest

from otodreas_gst_ki.gnomad import filter

FIXTURE_DIR = Path(__file__).parent / "fixtures" / "gnomad_filtering"


def _read_record(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as file:
        return json.load(file)


def _snv_frame(record: dict[str, Any]) -> pl.DataFrame:
    gene_id = record["gene_id"]
    variants = record["response"]["data"]["gene"]["variants"]
    rows = []
    for variant in variants:
        exome = variant["exome"]
        genome = variant["genome"]
        rows.append(
            {
                "gene_id": gene_id,
                "variant_id": variant["variant_id"],
                "ref": variant["ref"],
                "alt": variant["alt"],
                "exome__filters": exome["filters"] if exome is not None else None,
                "genome__filters": genome["filters"] if genome is not None else None,
            }
        )

    return pl.DataFrame(
        rows,
        schema={
            "gene_id": pl.String,
            "variant_id": pl.String,
            "ref": pl.String,
            "alt": pl.String,
            "exome__filters": pl.List(pl.String),
            "genome__filters": pl.List(pl.String),
        },
    )


def _clinvar_frame(record: dict[str, Any]) -> pl.DataFrame:
    gene_id = record["gene_id"]
    clinvar_variants = record["response"]["data"]["gene"]["clinvar_variants"]
    return pl.DataFrame(
        {
            "gene_id": [gene_id] * len(clinvar_variants),
            "variant_id": [variant["variant_id"] for variant in clinvar_variants],
        },
        schema={"gene_id": pl.String, "variant_id": pl.String},
    )


def _join_clinvar_membership(
    snv_variants: pl.DataFrame,
    clinvar_variants: pl.DataFrame,
) -> pl.DataFrame:
    with duckdb.connect(":memory:") as connection:
        connection.register("snv_variants", snv_variants)
        connection.register("clinvar_variants", clinvar_variants)
        return connection.sql(
            """
            SELECT snv_variants.*,
                EXISTS (
                    SELECT 1 FROM clinvar_variants
                    WHERE clinvar_variants.gene_id = snv_variants.gene_id
                      AND clinvar_variants.variant_id = snv_variants.variant_id
                ) AS in_clinvar
            FROM snv_variants
            """
        ).pl()


def _expected_variant_ids(path: Path, column: str) -> set[str]:
    return {
        variant_id.upper()
        for variant_id in pl.read_csv(path).get_column(column).to_list()
    }


def _variant_ids(variants: pl.DataFrame) -> set[str]:
    return {
        variant_id.upper() for variant_id in variants.get_column("variant_id").to_list()
    }


def test_filter_snv_variants_matches_default_browser_export():
    record = _read_record(FIXTURE_DIR / "snv_data" / "GSTM1_fetch.json")
    expected = _expected_variant_ids(
        FIXTURE_DIR / "snv_data" / "GSTM1_download.csv",
        "gnomAD ID",
    )

    result = filter.filter_snv_variants(_snv_frame(record))

    assert _variant_ids(result) == expected


def test_filter_snv_variants_can_include_filtered_browser_rows():
    record = _read_record(FIXTURE_DIR / "snv_data" / "GSTM1_fetch.json")
    expected = _expected_variant_ids(
        FIXTURE_DIR / "snv_data" / "GSTM1_download_include_filtered_variants.csv",
        "gnomAD ID",
    )

    result = filter.filter_snv_variants(
        _snv_frame(record),
        include_filtered_variants=True,
    )

    assert _variant_ids(result) == expected


def test_filter_snv_variants_matches_shared_gnomad_and_clinvar_export():
    record = _read_record(FIXTURE_DIR / "snv_data" / "GSTM1_fetch.json")
    expected = _expected_variant_ids(
        FIXTURE_DIR
        / "snv_data"
        / "GSTM1_download_filter_to_variants_present_in_gnomad_and_clinvar_tracks.csv",
        "gnomAD ID",
    )
    filtered_snvs = filter.filter_snv_variants(_snv_frame(record))

    sql_joined_snvs = _join_clinvar_membership(filtered_snvs, _clinvar_frame(record))
    result = filter.filter_variants_in_both_tracks(sql_joined_snvs)

    assert _variant_ids(result) == expected


def test_filter_structural_variants_matches_browser_export():
    record = _read_record(FIXTURE_DIR / "sv_data" / "GSTM1_fetch.json")
    structural_variants = record["response"]["data"]["gene"]["structural_variants"]
    variants = pl.DataFrame(
        {
            "variant_id": [variant["variant_id"] for variant in structural_variants],
            "filters": [variant["filters"] for variant in structural_variants],
        },
        schema={"variant_id": pl.String, "filters": pl.List(pl.String)},
    )
    expected = _expected_variant_ids(
        FIXTURE_DIR / "sv_data" / "GSTM1_download.csv",
        "Variant ID",
    )

    result = filter.filter_structural_variants(variants)

    assert _variant_ids(result) == expected


def test_filter_structural_variants_excludes_missing_filter_records():
    variants = pl.DataFrame(
        {
            "variant_id": ["pass", "filtered", "missing_filters"],
            "filters": [[], ["UNRESOLVED"], None],
        },
        schema={"variant_id": pl.String, "filters": pl.List(pl.String)},
    )

    result = filter.filter_structural_variants(variants)

    assert result.get_column("variant_id").to_list() == ["pass"]


def test_filter_variants_in_both_tracks_keeps_sql_matched_rows():
    sql_joined_variants = pl.DataFrame(
        {
            "gene_id": ["G1", "G2"],
            "variant_id": ["shared", "shared"],
            "in_clinvar": [True, False],
        }
    )

    result = filter.filter_variants_in_both_tracks(sql_joined_variants)

    assert result.to_dicts() == [
        {"gene_id": "G1", "variant_id": "shared", "in_clinvar": True}
    ]


def test_filter_variants_in_both_tracks_accepts_clinvar_table_membership():
    clinvar_variants = pl.DataFrame(
        {
            "variant_id": ["shared", "not_in_gnomad"],
            "in_gnomad": [True, False],
        }
    )

    result = filter.filter_variants_in_both_tracks(clinvar_variants)

    assert result.to_dicts() == [{"variant_id": "shared", "in_gnomad": True}]


def test_filter_variants_in_both_tracks_requires_membership_column():
    with pytest.raises(ValueError, match="in_clinvar or in_gnomad"):
        filter.filter_variants_in_both_tracks(pl.DataFrame({"variant_id": ["v1"]}))


def test_filters_log_the_number_of_removed_rows(caplog):
    snv_variants = pl.DataFrame(
        {
            "ref": ["A", "AT"],
            "alt": ["T", "GC"],
            "exome__filters": [[], []],
            "genome__filters": [None, None],
        },
        schema={
            "ref": pl.String,
            "alt": pl.String,
            "exome__filters": pl.List(pl.String),
            "genome__filters": pl.List(pl.String),
        },
    )
    structural_variants = pl.DataFrame(
        {"filters": [[], ["UNRESOLVED"]]},
        schema={"filters": pl.List(pl.String)},
    )
    joined_variants = pl.DataFrame({"in_clinvar": [True, False]})

    with caplog.at_level(logging.INFO, logger="otodreas_gst_ki.gnomad.filter"):
        filter.filter_snv_variants(snv_variants)
        filter.filter_structural_variants(structural_variants)
        filter.filter_variants_in_both_tracks(joined_variants)

    messages = [
        record.getMessage()
        for record in caplog.records
        if record.name == "otodreas_gst_ki.gnomad.filter"
    ]
    assert any(
        "Filtered SNV variants:" in message and "removed_rows=1" in message
        for message in messages
    )
    assert any(
        "Filtered structural variants:" in message and "removed_rows=1" in message
        for message in messages
    )
    assert any(
        "Filtered to variants in both tracks:" in message
        and "removed_rows=1" in message
        for message in messages
    )
