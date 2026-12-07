import json
import logging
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


def test_fetch_genes_writes_raw_responses_and_graphql_copies(monkeypatch, tmp_path):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    output_dir = tmp_path / "responses"

    result = fetch.fetch_genes(
        _two_gene_config(),
        output_dir=output_dir,
        gene_ids=("ENSG00000184674",),
        request_delay=0,
    )

    assert result.parent == output_dir
    datetime.strptime(result.name, "%Y_%m_%d_%H_%M")
    operations = [_operation_name(query) for query, _ in fetch._QUERY_OPERATIONS]
    expected_names = {
        "responses.jsonl",
        "queries.graphql",
        "schema.graphql",
    }
    assert {path.name for path in result.iterdir()} == expected_names
    assert list(output_dir.iterdir()) == [result]

    jsonl_path = result / "responses.jsonl"
    jsonl_text = jsonl_path.read_text(encoding="utf-8")
    response_records = [json.loads(line) for line in jsonl_text.splitlines()]
    assert len(response_records) == len(operations)
    assert [record["operation"] for record in response_records] == operations
    assert all(record["gene_id"] == "ENSG00000184674" for record in response_records)
    assert all("response" in record for record in response_records)
    assert jsonl_text.endswith("\n")
    gene_response = response_records[0]["response"]
    assert gene_response["data"]["gene"]["nested"] == {"z": 1, "a": 2}
    assert (result / "queries.graphql").read_bytes() == fetch._QUERY_FILE.read_bytes()
    assert (result / "schema.graphql").read_bytes() == fetch._SCHEMA_FILE.read_bytes()

    assert not (result / "manifest.json").exists()

    assert len(session.calls) == len(operations)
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


def test_fetch_genes_logs_each_graphql_request(monkeypatch, tmp_path, caplog):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_id = "ENSG00000184674"

    with caplog.at_level(logging.INFO, logger="otodreas_gst_ki.gnomad.fetch"):
        fetch.fetch_genes(
            _two_gene_config(),
            output_dir=tmp_path / "responses",
            gene_ids=(gene_id,),
            request_delay=0,
        )

    messages = [
        record.getMessage()
        for record in caplog.records
        if record.name == "otodreas_gst_ki.gnomad.fetch"
    ]
    started = [message for message in messages if "GraphQL request started" in message]
    finished = [
        message for message in messages if "GraphQL request finished" in message
    ]
    operation_names = [_operation_name(query) for query, _ in session.calls]

    assert len(started) == len(session.calls)
    assert len(finished) == len(session.calls)
    for operation_name in operation_names:
        assert any(
            f"gene_id={gene_id} operation={operation_name}" in message
            for message in started
        )
        assert any(
            f"gene_id={gene_id} operation={operation_name} status=succeeded" in message
            for message in finished
        )


def test_fetch_genes_logs_failed_request(monkeypatch, tmp_path, caplog):
    class TimeoutSession(FakeSession):
        def execute(self, query):
            raise TimeoutError("simulated timeout")

    session = TimeoutSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_id = "ENSG00000184674"
    operation_name = _operation_name(fetch._QUERY_OPERATIONS[0][0])

    with (
        caplog.at_level(logging.INFO, logger="otodreas_gst_ki.gnomad.fetch"),
        pytest.raises(TimeoutError, match="simulated timeout"),
    ):
        fetch.fetch_genes(
            _two_gene_config(),
            output_dir=tmp_path / "responses",
            gene_ids=(gene_id,),
            request_delay=0,
        )

    messages = [
        record.getMessage()
        for record in caplog.records
        if record.name == "otodreas_gst_ki.gnomad.fetch"
    ]
    assert any(
        f"gene_id={gene_id} operation={operation_name}" in message
        and "GraphQL request started" in message
        for message in messages
    )
    assert any(
        f"gene_id={gene_id} operation={operation_name} status=failed" in message
        and "elapsed_seconds=" in message
        for message in messages
    )


def test_fetch_genes_writes_graphql_files_without_requests_for_empty_selection(
    monkeypatch, tmp_path
):
    def fail_if_called(*_):
        pytest.fail("No client should be created for an empty selection")

    monkeypatch.setattr(fetch, "make_client", fail_if_called)
    output_dir = tmp_path / "responses"

    result = fetch.fetch_genes(
        _two_gene_config(),
        output_dir=output_dir,
        gene_ids=(),
        request_delay=0,
    )

    assert (result / "queries.graphql").is_file()
    assert (result / "schema.graphql").is_file()
    assert {path.name for path in result.iterdir()} == {
        "responses.jsonl",
        "queries.graphql",
        "schema.graphql",
    }


def test_fetch_genes_skips_operations_with_unconfigured_dataset(monkeypatch, tmp_path):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_id = "ENSG00000184674"
    gene_config = config.GnomadGeneConfig(
        gnomad_dataset="gnomad_r2_1",
        reference_genome="GRCh37",
    )
    output_dir = tmp_path / "responses"

    result = fetch.fetch_genes(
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
    records = [
        json.loads(line)
        for line in (result / "responses.jsonl")
        .read_text(encoding="utf-8")
        .splitlines()
    ]
    assert [record["operation"] for record in records] == expected_operation_names


def test_fetch_genes_fails_if_timestamped_directory_already_exists(
    monkeypatch, tmp_path
):
    class FixedDatetime(datetime):
        @classmethod
        def now(cls, tz=None):
            return cls(2026, 1, 2, 3, 4)

    monkeypatch.setattr(fetch, "datetime", FixedDatetime)
    output_dir = tmp_path / "responses"
    config_for_empty_selection = _two_gene_config()

    fetch.fetch_genes(
        config_for_empty_selection,
        output_dir=output_dir,
        gene_ids=(),
        request_delay=0,
    )
    with pytest.raises(FileExistsError):
        fetch.fetch_genes(
            config_for_empty_selection,
            output_dir=output_dir,
            gene_ids=(),
            request_delay=0,
        )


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
