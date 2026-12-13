import json

import duckdb
import polars as pl
import pytest

from otodreas_gst_ki.gnomad import flatten, load, qc


def test_jsonl_records_are_written_to_operation_tables(tmp_path):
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
                        "flags": ["gene_warning"],
                        "gnomad_constraint": {
                            "exp_mis": 297.8,
                            "exp_syn": 80.4,
                            "obs_mis": 125,
                            "obs_syn": 76,
                            "flags": ["constraint_warning"],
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
                                "transcript_id": "ENST_CV",
                            },
                            {
                                "variant_id": "1-150-C-T",
                                "reference_genome": "GRCh38",
                                "chrom": "1",
                                "pos": 150,
                                "ref": "C",
                                "alt": "T",
                                "clinical_significance": "Benign",
                                "clinvar_variation_id": "456",
                                "gold_stars": 1,
                                "in_gnomad": False,
                                "major_consequence": "synonymous_variant",
                                "review_status": "criteria_provided",
                                "transcript_id": "ENST_CV2",
                            },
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
                                "consequence": "synonymous_variant",
                                "rsids": [],
                                "transcript_id": "ENST2",
                                "ref": "G",
                                "alt": "C",
                                "exome": None,
                                "genome": {"filters": ["FAIL"]},
                                "joint": {"ac": 10, "an": 100},
                            },
                            {
                                "variant_id": "1-300-T-C",
                                "consequence": "missense_variant",
                                "rsids": [],
                                "transcript_id": "ENST1",
                                "ref": "T",
                                "alt": "C",
                                "exome": None,
                                "genome": None,
                                "joint": None,
                            },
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
                            {"variant_id": "DEL_1_100_200", "filters": ["PASS"]}
                        ]
                    }
                }
            },
        },
    ]
    source = tmp_path / "responses.jsonl"
    source.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )

    with duckdb.connect(":memory:") as connection:
        load.load_gnomad_responses(source, connection)

        assert connection.execute("SHOW TABLES").fetchall() == [
            ("clinvar",),
            ("gene",),
            ("snv",),
            ("sv",),
        ]
        assert connection.execute(
            "SELECT gene_id, gene_symbol, reference_genome, symbol, "
            "flags, gnomad_constraint__exp_mis, gnomad_constraint__flags FROM gene"
        ).fetchall() == [
            (
                "ENSG1",
                "GSTO2",
                "GRCh38",
                "GSTO2",
                ["gene_warning"],
                297.8,
                ["constraint_warning"],
            )
        ]
        assert connection.execute(
            "SELECT gene_id, dataset_id, reference_genome, variant_id, consequence, "
            "exome__filters, genome__filters, joint__ac, joint__an "
            "FROM snv ORDER BY variant_id"
        ).fetchall() == [
            (
                "ENSG1",
                "gnomad_r4",
                "GRCh38",
                "1-100-A-G",
                "missense_variant",
                [],
                None,
                1,
                100,
            ),
            (
                "ENSG1",
                "gnomad_r4",
                "GRCh38",
                "1-200-G-C",
                "synonymous_variant",
                None,
                ["FAIL"],
                10,
                100,
            ),
            (
                "ENSG1",
                "gnomad_r4",
                "GRCh38",
                "1-300-T-C",
                "missense_variant",
                None,
                None,
                None,
                None,
            ),
        ]
        qc_frame = connection.sql(
            "SELECT snv.*, gene.canonical_transcript_id "
            "FROM snv JOIN gene USING (gene_id)"
        ).pl()
        assert qc.filter_variants(qc_frame).get_column("variant_id").to_list() == [
            "1-100-A-G"
        ]
        assert connection.execute(
            "SELECT gene_id, dataset_id, reference_genome, variant_id, "
            "clinvar_reference_genome, clinical_significance, clinvar_release_date "
            "FROM clinvar ORDER BY variant_id"
        ).fetchall() == [
            (
                "ENSG1",
                "gnomad_r4",
                "GRCh38",
                "1-100-A-G",
                "GRCh38",
                "Pathogenic",
                "2026-10-11",
            ),
            (
                "ENSG1",
                "gnomad_r4",
                "GRCh38",
                "1-150-C-T",
                "GRCh38",
                "Benign",
                "2026-10-11",
            ),
        ]
        assert connection.execute(
            "SELECT gene_id, dataset_id, reference_genome, variant_id, filters FROM sv"
        ).fetchall() == [("ENSG1", "gnomad_sv_r4", "GRCh38", "DEL_1_100_200", ["PASS"])]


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
