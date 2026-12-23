import polars as pl
import pytest

from otodreas_gst_ki.gnomad import flatten


def test_flatten_record_extracts_analysis_columns():
    record = {
        "gene_id": "ENSG1",
        "variables": {
            "datasetId": "gnomad_r4",
            "referenceGenome": "GRCh38",
        },
        "operation": "VariantsInGene",
        "response": {
            "data": {
                "meta": {"clinvar_release_date": "2026-10-11"},
                "gene": {
                    "clinvar_variants": [
                        {
                            "variant_id": "1-100-A-G",
                            "reference_genome": "GRCh38",
                            "chrom": "1",
                            "pos": 100,
                            "ref": "A",
                            "alt": "G",
                            "clinical_significance": "Pathogenic",
                            "clinvar_variation_id": "123",
                            "gold_stars": 2,
                            "in_gnomad": True,
                            "major_consequence": "missense_variant",
                            "review_status": "reviewed",
                            "transcript_id": "ENST1",
                        }
                    ],
                    "variants": [
                        {
                            "variant_id": "1-100-A-G",
                            "consequence": "missense_variant",
                            "rsids": ["rs123"],
                            "transcript_id": "ENST1",
                            "ref": "A",
                            "alt": "G",
                            "exome": {"filters": []},
                            "genome": None,
                            "joint": {"ac": 1, "an": 100},
                        },
                        {
                            "variant_id": "1-200-G-C",
                            "consequence": "intron_variant",
                            "rsids": [],
                            "transcript_id": "ENST2",
                            "ref": "G",
                            "alt": "C",
                            "exome": None,
                            "genome": None,
                            "joint": {"ac": 2, "an": 0},
                        },
                    ],
                },
            }
        },
    }

    tables = flatten.flatten_record(record)

    assert [
        (
            row["af_joint"],
            row["exonic"],
            row["in_clinvar"],
        )
        for row in tables["snv"]
    ] == [(0.01, True, True), (None, False, False)]
    assert tables["clinvar"][0]["in_gnomad"] is True


def test_add_gene_metadata_makes_variant_rows_analysis_ready():
    rows_by_table = {
        "gene": [
            {
                "gene_id": "ENSG1",
                "gene_symbol": "GSTO2",
                "canonical_transcript_id": "ENST1",
            }
        ],
        "snv": [{"gene_id": "ENSG1"}],
        "clinvar": [{"gene_id": "ENSG1"}],
        "sv": [{"gene_id": "ENSG1"}],
    }

    flatten.add_gene_metadata(rows_by_table)

    assert rows_by_table["snv"][0] == {
        "gene_id": "ENSG1",
        "gene_symbol": "GSTO2",
        "canonical_transcript_id": "ENST1",
    }
    assert rows_by_table["clinvar"][0]["gene_symbol"] == "GSTO2"
    assert rows_by_table["sv"][0]["gene_symbol"] == "GSTO2"


def test_add_gene_metadata_rejects_variant_without_gene_record():
    rows_by_table = {
        "gene": [],
        "snv": [{"gene_id": "ENSG1"}],
        "clinvar": [],
        "sv": [],
    }

    with pytest.raises(ValueError, match="no Gene response for gene_id='ENSG1'"):
        flatten.add_gene_metadata(rows_by_table)


def test_create_dataframes_applies_schemas_to_empty_and_populated_tables(
    monkeypatch,
):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.String}),
        "snv": pl.Schema({"variant_id": pl.String}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)

    frames = flatten.create_dataframes(
        {
            "gene": [{"gene_id": "G1"}],
            "snv": [],
            "sv": [],
        }
    )

    assert frames["gene"].schema == schemas["gene"]
    assert frames["gene"].get_column("gene_id").to_list() == ["G1"]
    assert frames["snv"].schema == schemas["snv"]
    assert frames["snv"].is_empty()
    assert frames["sv"].schema == schemas["sv"]
    assert frames["sv"].is_empty()


def test_create_dataframes_reports_missing_and_extra_columns(monkeypatch):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.String, "symbol": pl.String}),
        "snv": pl.Schema({"variant_id": pl.String}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)

    with pytest.raises(
        ValueError,
        match=r"Flattened gene row 1.*missing columns: \['symbol'\].*extra columns: \['unexpected'\]",
    ):
        flatten.create_dataframes(
            {
                "gene": [{"gene_id": "G1", "unexpected": "value"}],
                "snv": [],
                "sv": [],
            }
        )


def test_create_dataframes_adds_table_context_to_polars_type_errors(monkeypatch):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.Int64}),
        "snv": pl.Schema({"variant_id": pl.String}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)

    with pytest.raises(ValueError, match="gene values do not match its Polars schema"):
        flatten.create_dataframes(
            {
                "gene": [{"gene_id": "not-an-integer"}],
                "snv": [],
                "sv": [],
            }
        )
