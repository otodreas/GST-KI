import json
from datetime import datetime
from pathlib import Path

import pytest
from graphql import OperationDefinitionNode, get_operation_ast, print_ast, validate

from otodreas_gst_ki.gnomad import config, fetch


def _operation_name(query):
    operation = get_operation_ast(query.document)
    assert operation is not None and operation.name is not None
    return operation.name.value


def _config_for_genes(
    genes: dict[str, config.GnomadGeneConfig],
) -> config.GnomadConfig:
    return config.GnomadConfig(
        genes=genes,
        config_file_path=Path(__file__),
    )


def _two_gene_config() -> config.GnomadConfig:
    return _config_for_genes(
        {
            "ENSG00000184674": config.GnomadGeneConfig(
                gene_symbol="GSTT1",
                gnomad_dataset="gnomad_r2_1",
                gnomad_sv_dataset="gnomad_sv_r2_1",
                reference_genome="GRCh37",
            ),
            "ENSG00000134184": config.GnomadGeneConfig(
                gene_symbol="GSTM1",
                gnomad_dataset="gnomad_r4",
                gnomad_sv_dataset="gnomad_sv_r4",
                reference_genome="GRCh38",
            ),
        }
    )


def test_queries_are_loaded_from_graphql_resource():
    source_operations = [
        definition
        for definition in fetch._QUERY_DOCUMENT.document.definitions
        if isinstance(definition, OperationDefinitionNode)
    ]

    assert len(fetch._QUERY_OPERATIONS) == len(source_operations)
    for (query, _), operation in zip(fetch._QUERY_OPERATIONS, source_operations):
        assert print_ast(query.document) == print_ast(operation)
    assert validate(fetch._GRAPHQL_SCHEMA, fetch._QUERY_DOCUMENT.document) == []


class FakeSession:
    def __init__(self):
        self.calls = []

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False

    def execute(self, query):
        variable_values = query.variable_values.copy()
        self.calls.append((query, variable_values))
        gene_id = variable_values["geneId"]
        operation = _operation_name(query)
        return {
            "data": {
                "gene": {
                    "gene_id": gene_id,
                    "operation": operation,
                    "nested": {"z": 1, "a": 2},
                }
            }
        }


class FakeClient:
    def __init__(self, session):
        self.session = session

    def __enter__(self):
        return self.session

    def __exit__(self, *_):
        return False


def test_fetch_genes_writes_raw_responses_sorted_query_copy_and_manifest(
    monkeypatch, tmp_path
):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    output_dir = tmp_path / "responses"

    result = fetch.fetch_genes(
        _two_gene_config(),
        output_dir=output_dir,
        gene_ids=("ENSG00000184674",),
        request_delay=0,
    )

    assert result == output_dir
    operation_names = [_operation_name(query) for query, _ in fetch._QUERY_OPERATIONS]
    expected_names = {
        *(f"ENSG00000184674_{name}.json" for name in operation_names),
        "queries.graphql",
        "manifest.json",
    }
    assert {path.name for path in output_dir.iterdir()} == expected_names

    gene_response_path = output_dir / f"ENSG00000184674_{operation_names[0]}.json"
    gene_response_text = gene_response_path.read_text(encoding="utf-8")
    gene_response = json.loads(gene_response_text)
    assert gene_response["data"]["gene"]["nested"] == {"z": 1, "a": 2}
    assert (
        gene_response_text == json.dumps(gene_response, indent=2, sort_keys=True) + "\n"
    )
    assert (
        output_dir / "queries.graphql"
    ).read_bytes() == fetch._QUERY_FILE.read_bytes()

    manifest = json.loads((output_dir / "manifest.json").read_text(encoding="utf-8"))
    assert set(manifest["files"]) == expected_names - {"manifest.json"}
    for written_at in [manifest["generated_at"], *manifest["files"].values()]:
        assert datetime.fromisoformat(written_at).utcoffset() is not None

    assert len(session.calls) == len(operation_names)
    expected_variables = {
        "geneId": "ENSG00000184674",
        "referenceGenome": "GRCh37",
        "datasetId": "gnomad_r2_1",
        "structuralVariantDatasetId": "gnomad_sv_r2_1",
    }
    assert [variables for _, variables in session.calls] == [
        expected_variables,
        expected_variables,
        expected_variables,
    ]


def test_fetch_genes_writes_query_and_manifest_without_requests_for_empty_selection(
    monkeypatch, tmp_path
):
    def fail_if_called(*_):
        pytest.fail("No client should be created for an empty selection")

    monkeypatch.setattr(fetch, "make_client", fail_if_called)
    output_dir = tmp_path / "responses"

    fetch.fetch_genes(
        _two_gene_config(),
        output_dir=output_dir,
        gene_ids=(),
        request_delay=0,
    )

    assert (output_dir / "queries.graphql").is_file()
    manifest = json.loads((output_dir / "manifest.json").read_text(encoding="utf-8"))
    assert set(manifest["files"]) == {"queries.graphql"}


def test_fetch_genes_skips_operations_with_unconfigured_dataset(monkeypatch, tmp_path):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_id = "ENSG00000184674"
    gene_config = config.GnomadGeneConfig(
        gnomad_dataset="gnomad_r2_1",
        reference_genome="GRCh37",
    )
    output_dir = tmp_path / "responses"

    fetch.fetch_genes(
        _config_for_genes({gene_id: gene_config}),
        output_dir=output_dir,
        request_delay=0,
    )

    expected_operations = [
        query
        for query, variable_names in fetch._QUERY_OPERATIONS
        if "structuralVariantDatasetId" not in variable_names
    ]
    assert [query for query, _ in session.calls] == expected_operations
    expected_operation_names = [_operation_name(query) for query in expected_operations]
    assert {path.name for path in output_dir.glob(f"{gene_id}_*.json")} == {
        f"{gene_id}_{name}.json" for name in expected_operation_names
    }


def test_fetch_genes_rejects_unconfigured_gene_before_writing(monkeypatch, tmp_path):
    output_dir = tmp_path / "responses"

    with pytest.raises(ValueError, match="No gnomAD configuration"):
        fetch.fetch_genes(
            _two_gene_config(),
            output_dir=output_dir,
            gene_ids=("UNKNOWN",),
            request_delay=0,
        )

    assert not output_dir.exists()
