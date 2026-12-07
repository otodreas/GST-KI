import json
from importlib.resources import files

import duckdb
import pytest
from dlt.pipeline.exceptions import PipelineStepFailed

from otodreas_gst_ki.gnomad import load_dlt

_QUERY = (
    "query Gene($geneId: String!, $referenceGenome: ReferenceGenomeId!) { "
    "gene(gene_id: $geneId, reference_genome: $referenceGenome) { gene_id "
    "symbol gnomad_constraint { exp_mis } } }\n"
    "query SNV($geneId: String!, $datasetId: DatasetId!, "
    "$referenceGenome: ReferenceGenomeId!) { gene(gene_id: $geneId, "
    "reference_genome: $referenceGenome) { variants(dataset: $datasetId) { "
    "variant_id pos rsids exome { ac filters } } } }\n"
    "query SV($geneId: String!, $datasetId: StructuralVariantDatasetId!, "
    "$referenceGenome: ReferenceGenomeId!) { gene(gene_id: $geneId, "
    "reference_genome: $referenceGenome) { structural_variants(dataset: "
    "$datasetId) { variant_id consequence filters } } }\n"
)


def _write_bundle(directory):
    directory.mkdir()
    (directory / "queries.graphql").write_text(_QUERY, encoding="utf-8")
    (directory / "schema.graphql").write_bytes(
        files("otodreas_gst_ki.gnomad")
        .joinpath("gnomad_api/schema.graphql")
        .read_bytes()
    )
    gene_id = "ENSG00000065621"
    responses = {
        "Gene": {
            "gene": {
                "gene_id": gene_id,
                "symbol": "GSTO2",
                "gnomad_constraint": {"exp_mis": 297.8},
            }
        },
        "SNV": {
            "gene": {
                "variants": [
                    {
                        "variant_id": "10-1-A-G",
                        "pos": 1,
                        "rsids": ["rs123"],
                        "exome": {"ac": 1, "filters": []},
                    }
                ]
            }
        },
        "SV": {
            "gene": {
                "structural_variants": [
                    {
                        "variant_id": "DEL_chr10_1",
                        "consequence": "lof",
                        "filters": ["UNRESOLVED"],
                    }
                ]
            }
        },
    }
    records = [
        {
            "gene_id": gene_id,
            "operation": operation,
            "response": response,
        }
        for operation, response in responses.items()
    ]
    (directory / "responses.jsonl").write_text(
        "".join(json.dumps(record, separators=(",", ":")) + "\n" for record in records),
        encoding="utf-8",
    )
    return sorted(path.name for path in directory.iterdir())


def test_load_gnomad_responses_dlt_writes_strict_tables_and_input_files(tmp_path):
    input_dir = tmp_path / "responses"
    input_files = _write_bundle(input_dir)
    database_path = tmp_path / "output" / "gnomad.duckdb"
    pipeline_dir = tmp_path / "pipeline_state"

    load_info = load_dlt.load_gnomad_responses_dlt(
        input_dir,
        database_path,
        pipelines_dir=pipeline_dir,
    )

    assert load_info.has_failed_jobs is False
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute(
            "SELECT gene_id, gene_symbol, gnomad_constraint__exp_mis "
            "FROM gnomad_data.genes"
        ).fetchone() == ("ENSG00000065621", "GSTO2", 297.8)
        assert connection.execute(
            "SELECT gene_id, gene_symbol, pos, rsids, exome__ac "
            "FROM gnomad_data.variants"
        ).fetchone() == (
            "ENSG00000065621",
            "GSTO2",
            1,
            '["rs123"]',
            1,
        )
        assert connection.execute(
            "SELECT variant_id, filters FROM gnomad_data.structural_variants"
        ).fetchone() == ("DEL_chr10_1", '["UNRESOLVED"]')
        stored_input_files = connection.execute(
            "SELECT input_files FROM gnomad_data.metadata"
        ).fetchone()[0]
        assert json.loads(stored_input_files) == input_files
        assert connection.execute(
            "SELECT length(query_sha256), length(graphql_schema_sha256), "
            "graphql_schema_source FROM gnomad_data.metadata"
        ).fetchone() == (64, 64, "response_bundle")
        assert connection.execute(
            "SELECT data_type FROM information_schema.columns "
            "WHERE table_schema = 'gnomad_data' AND table_name = 'variants' "
            "AND column_name = 'pos'"
        ).fetchone() == ("BIGINT",)


def test_load_gnomad_responses_dlt_freezes_schema_changes(tmp_path):
    input_dir = tmp_path / "responses"
    _write_bundle(input_dir)
    database_path = tmp_path / "gnomad.duckdb"
    pipeline_dir = tmp_path / "pipeline_state"
    load_dlt.load_gnomad_responses_dlt(
        input_dir,
        database_path,
        pipelines_dir=pipeline_dir,
    )

    changed_query = _QUERY.replace(
        "gene_id symbol gnomad_constraint",
        "gene_id symbol canonical_transcript_id gnomad_constraint",
    )
    (input_dir / "queries.graphql").write_text(changed_query, encoding="utf-8")
    response_path = input_dir / "responses.jsonl"
    records = [
        json.loads(line)
        for line in response_path.read_text(encoding="utf-8").splitlines()
    ]
    gene_record = next(record for record in records if record["operation"] == "Gene")
    gene_record["response"]["gene"]["canonical_transcript_id"] = "ENST00000338595"
    response_path.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )

    with pytest.raises(PipelineStepFailed):
        load_dlt.load_gnomad_responses_dlt(
            input_dir,
            database_path,
            pipelines_dir=pipeline_dir,
        )


def test_load_gnomad_responses_dlt_rejects_graphql_type_mismatch(tmp_path):
    input_dir = tmp_path / "responses"
    _write_bundle(input_dir)
    response_path = input_dir / "responses.jsonl"
    records = [
        json.loads(line)
        for line in response_path.read_text(encoding="utf-8").splitlines()
    ]
    variant_record = next(record for record in records if record["operation"] == "SNV")
    variant_record["response"]["gene"]["variants"][0]["pos"] = "1"
    response_path.write_text(
        "".join(json.dumps(record) + "\n" for record in records),
        encoding="utf-8",
    )

    with pytest.raises(TypeError, match="Invalid Int value"):
        load_dlt.load_gnomad_responses_dlt(
            input_dir,
            tmp_path / "gnomad.duckdb",
            pipelines_dir=tmp_path / "pipeline_state",
        )


def test_load_gnomad_responses_dlt_keeps_empty_tables_in_sync(tmp_path):
    input_dir = tmp_path / "responses"
    _write_bundle(input_dir)
    response_path = input_dir / "responses.jsonl"
    records = [
        json.loads(line)
        for line in response_path.read_text(encoding="utf-8").splitlines()
    ]

    def write_responses(include_sv):
        response_path.write_text(
            "".join(
                json.dumps(record) + "\n"
                for record in records
                if include_sv or record["operation"] != "SV"
            ),
            encoding="utf-8",
        )

    write_responses(include_sv=False)
    database_path = tmp_path / "gnomad.duckdb"
    pipeline_dir = tmp_path / "pipeline_state"

    load_dlt.load_gnomad_responses_dlt(
        input_dir,
        database_path,
        pipelines_dir=pipeline_dir,
    )
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute(
            "SELECT count(*) FROM gnomad_data.structural_variants"
        ).fetchone() == (0,)

    write_responses(include_sv=True)
    load_dlt.load_gnomad_responses_dlt(
        input_dir,
        database_path,
        pipelines_dir=pipeline_dir,
    )
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute(
            "SELECT count(*) FROM gnomad_data.structural_variants"
        ).fetchone() == (1,)

    write_responses(include_sv=False)
    load_dlt.load_gnomad_responses_dlt(
        input_dir,
        database_path,
        pipelines_dir=pipeline_dir,
    )
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute(
            "SELECT count(*) FROM gnomad_data.structural_variants"
        ).fetchone() == (0,)
