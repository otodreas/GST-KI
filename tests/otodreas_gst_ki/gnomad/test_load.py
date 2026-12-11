import json

import duckdb
import polars as pl
import pytest

from otodreas_gst_ki.gnomad import flatten, load


def test_load_gnomad_responses_writes_operation_tables(tmp_path, monkeypatch):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.String, "symbol": pl.String}),
        "snv": pl.Schema({"variant_id": pl.String, "pos": pl.Int64}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)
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
    source = tmp_path / "responses.jsonl"
    records = [
        {
            "gene_id": "G1",
            "operation": "Gene",
            "response": {"symbol": "A"},
        },
        {
            "gene_id": "G1",
            "operation": "VariantsInGene",
            "response": {"variants": [{"variant_id": "N1", "pos": 1}]},
        },
        {
            "gene_id": "G1",
            "operation": "StructuralVariantsInGene",
            "response": {"variants": ["S1"]},
        },
        {
            "gene_id": "G2",
            "operation": "Gene",
            "response": {"symbol": "B"},
        },
    ]
    source.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )
    database_path = tmp_path / "output" / "gnomad.duckdb"

    result = load.load_gnomad_responses(source, database_path)

    assert result == database_path
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute("SHOW TABLES").fetchall() == [
            ("gene",),
            ("snv",),
            ("sv",),
        ]
        assert connection.execute(
            "SELECT gene_id, symbol FROM gene ORDER BY gene_id"
        ).fetchall() == [("G1", "A"), ("G2", "B")]
        assert connection.execute("SELECT * FROM snv").fetchall() == [("N1", 1)]
        assert connection.execute("SELECT * FROM sv").fetchall() == [("S1",)]


def test_load_gnomad_responses_reports_malformed_json_line(tmp_path):
    source = tmp_path / "responses.jsonl"
    source.write_text("{invalid}\n", encoding="utf-8")

    with pytest.raises(ValueError, match=r"line 1"):
        load.load_gnomad_responses(source, tmp_path / "gnomad.duckdb")


def test_load_gnomad_responses_reports_unsupported_operation(tmp_path):
    source = tmp_path / "responses.jsonl"
    source.write_text(
        json.dumps({"operation": "Unexpected"}) + "\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match=r"line 1"):
        load.load_gnomad_responses(source, tmp_path / "gnomad.duckdb")
