"""Tests for extracting gnomAD responses into Parquet files."""

import json
from datetime import datetime

import polars as pl
import pytest

from otodreas_gst_ki.gnomad import extract, flatten


def _configure_flattening(monkeypatch):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.String, "symbol": pl.String}),
        "snv": pl.Schema({"variant_id": pl.String, "pos": pl.Int64}),
        "clinvar": pl.Schema({"gene_id": pl.String, "variant_id": pl.String}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)
    monkeypatch.setattr(flatten, "add_gene_metadata", lambda rows: None)
    monkeypatch.setattr(
        flatten,
        "_flatten_gene",
        lambda record: [
            {"gene_id": record["gene_id"], "symbol": record["response"]["symbol"]}
        ],
    )
    monkeypatch.setattr(
        flatten,
        "_flatten_snvs",
        lambda record: [
            {"variant_id": row["variant_id"], "pos": row["pos"]}
            for row in record["response"]["variants"]
        ],
    )
    monkeypatch.setattr(
        flatten,
        "_flatten_svs",
        lambda record: [
            {"variant_id": variant_id} for variant_id in record["response"]["variants"]
        ],
    )
    monkeypatch.setattr(
        flatten,
        "_flatten_clinvar",
        lambda record: [
            {"gene_id": record["gene_id"], "variant_id": row["variant_id"]}
            for row in record["response"]["clinvar_variants"]
        ],
    )


def _write_response_file(path):
    records = [
        {"gene_id": "G1", "operation": "Gene", "response": {"symbol": "A"}},
        {
            "gene_id": "G1",
            "operation": "VariantsInGene",
            "response": {
                "variants": [{"variant_id": "N1", "pos": 1}],
                "clinvar_variants": [{"variant_id": "C1"}],
            },
        },
        {
            "gene_id": "G1",
            "operation": "StructuralVariantsInGene",
            "response": {"variants": ["S1"]},
        },
    ]
    path.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )


def _write_full_gnomad_response_file(path):
    clinvar_variant = {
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
    records = [
        {
            "gene_id": "ENSG1",
            "variables": {
                "geneId": "ENSG1",
                "geneSymbol": "GSTO2",
                "referenceGenome": "GRCh38",
            },
            "operation": "Gene",
            "response": {
                "data": {
                    "gene": {
                        "gene_id": "ENSG1",
                        "symbol": "GSTO2",
                        "canonical_transcript_id": "ENST1",
                        "flags": [],
                        "gnomad_constraint": {
                            "exp_mis": 297.8,
                            "exp_syn": 80.4,
                            "obs_mis": 125,
                            "obs_syn": 76,
                            "flags": [],
                        },
                    }
                }
            },
        },
        {
            "gene_id": "ENSG1",
            "variables": {
                "geneId": "ENSG1",
                "datasetId": "gnomad_r4",
                "referenceGenome": "GRCh38",
            },
            "operation": "VariantsInGene",
            "response": {
                "data": {
                    "meta": {"clinvar_release_date": "2026-10-11"},
                    "gene": {
                        "clinvar_variants": [clinvar_variant],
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
                            }
                        ],
                    },
                }
            },
        },
        {
            "gene_id": "ENSG1",
            "variables": {
                "geneId": "ENSG1",
                "datasetId": "gnomad_sv_r4",
                "referenceGenome": "GRCh38",
            },
            "operation": "StructuralVariantsInGene",
            "response": {
                "data": {
                    "gene": {
                        "structural_variants": [
                            {"variant_id": "DEL_1_100_200", "filters": []}
                        ]
                    }
                }
            },
        },
    ]
    path.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )


def test_extract_writes_dated_parquet_tables_manifest_and_latest(
    tmp_path,
    monkeypatch,
):
    _configure_flattening(monkeypatch)
    source = tmp_path / "responses.jsonl"
    _write_response_file(source)
    output_dir = tmp_path / "data"
    output_parent = output_dir / extract.DATA_DIR_NAME

    result, latest_path = extract.extract_gnomad_responses(source, output_dir)

    datetime.strptime(result.name, "%Y_%m_%d_%H_%M_%S_%f")
    assert result.parent == output_parent
    assert {path.name for path in result.iterdir()} == {
        "gene.parquet",
        "snv.parquet",
        "clinvar.parquet",
        "sv.parquet",
        "manifest.json",
    }
    assert pl.read_parquet(result / "gene.parquet").to_dicts() == [
        {"gene_id": "G1", "symbol": "A"}
    ]
    assert pl.read_parquet(result / "snv.parquet").to_dicts() == [
        {"variant_id": "N1", "pos": 1}
    ]
    assert json.loads((result / "manifest.json").read_text(encoding="utf-8")) == {
        "source_jsonl": str(source.resolve()),
        "tables": {"gene": 1, "snv": 1, "clinvar": 1, "sv": 1},
    }
    assert latest_path == output_parent / "latest"
    assert latest_path.is_symlink()
    assert latest_path.readlink() == result.relative_to(output_parent)
    assert latest_path.resolve() == result


def test_extract_writes_analysis_ready_parquet_columns(tmp_path):
    source = tmp_path / "responses.jsonl"
    _write_full_gnomad_response_file(source)

    result, _ = extract.extract_gnomad_responses(source, tmp_path / "data")

    gene = pl.read_parquet(result / "gene.parquet")
    snv = pl.read_parquet(result / "snv.parquet")
    clinvar = pl.read_parquet(result / "clinvar.parquet")
    sv = pl.read_parquet(result / "sv.parquet")
    assert gene.schema == flatten.TABLE_SCHEMAS["gene"]
    assert snv.schema == flatten.TABLE_SCHEMAS["snv"]
    assert snv.select(
        "gene_symbol",
        "canonical_transcript_id",
        "af_joint",
        "exonic",
        "in_clinvar",
    ).to_dicts() == [
        {
            "gene_symbol": "GSTO2",
            "canonical_transcript_id": "ENST1",
            "af_joint": 0.01,
            "exonic": True,
            "in_clinvar": True,
        }
    ]
    assert clinvar.get_column("gene_symbol").to_list() == ["GSTO2"]
    assert sv.get_column("gene_symbol").to_list() == ["GSTO2"]


def test_extract_checks_latest_before_creating_output(tmp_path, monkeypatch):
    _configure_flattening(monkeypatch)
    source = tmp_path / "responses.jsonl"
    _write_response_file(source)
    output_dir = tmp_path / "data"
    output_parent = output_dir / extract.DATA_DIR_NAME
    output_parent.mkdir(parents=True)
    latest_path = output_parent / "latest"
    latest_path.write_text("existing data", encoding="utf-8")

    with pytest.raises(FileExistsError, match="already exists"):
        extract.extract_gnomad_responses(source, output_dir)

    assert list(output_parent.iterdir()) == [latest_path]


def test_extract_refuses_existing_timestamped_output(tmp_path, monkeypatch):
    _configure_flattening(monkeypatch)
    source = tmp_path / "responses.jsonl"
    source.write_text("", encoding="utf-8")
    output_dir = tmp_path / "data"
    output_parent = output_dir / extract.DATA_DIR_NAME

    class FixedDatetime:
        @staticmethod
        def now():
            return datetime(2030, 1, 2, 3, 4, 5, 6)

    monkeypatch.setattr(extract, "datetime", FixedDatetime)
    (output_parent / "2030_01_02_03_04_05_000006").mkdir(parents=True)

    with pytest.raises(FileExistsError):
        extract.extract_gnomad_responses(source, output_dir)


def test_extract_reports_malformed_json_line(tmp_path, monkeypatch):
    _configure_flattening(monkeypatch)
    source = tmp_path / "responses.jsonl"
    source.write_text("{invalid}\n", encoding="utf-8")

    with pytest.raises(ValueError, match=r"line 1"):
        extract.extract_gnomad_responses(source, tmp_path / "data")


def test_extract_reports_unsupported_operation(tmp_path, monkeypatch):
    _configure_flattening(monkeypatch)
    source = tmp_path / "responses.jsonl"
    source.write_text(
        json.dumps({"operation": "Unexpected"}) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match=r"line 1"):
        extract.extract_gnomad_responses(source, tmp_path / "data")
