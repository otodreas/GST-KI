import json
import logging
from datetime import datetime
from pathlib import Path

import pytest
from graphql import get_operation_ast, parse

from otodreas_gst_ki.gnomad import config, fetch, queries


def _operation_name(query_text):
    operation = get_operation_ast(parse(query_text))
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
                short_tandem_repeat_dataset="gnomad_r3",
                include_short_tandem_repeats=False,
            ),
            "ENSG00000134184": config.GnomadGeneConfig(
                gene_symbol="GSTM1",
                gnomad_dataset="gnomad_r4",
                gnomad_sv_dataset="gnomad_sv_r4",
                reference_genome="GRCh38",
                short_tandem_repeat_dataset="gnomad_r3",
                include_short_tandem_repeats=True,
            ),
        }
    )


def _single_gene_config() -> config.GnomadConfig:
    two_gene_config = _two_gene_config()
    gene_id = "ENSG00000184674"
    return _config_for_genes({gene_id: two_gene_config.genes[gene_id]})


class FakeResponse:
    def __init__(self, payload):
        self.payload = payload

    def json(self):
        return self.payload


class FakeClient:
    def __init__(self, payload=None):
        self.calls = []
        self.payload = payload

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False

    def post(self, url, text):
        request = json.loads(text)
        query_text = request["query"]
        variable_values = request["variables"]
        self.calls.append((url, query_text, variable_values))
        gene_id = variable_values["geneId"]
        operation = _operation_name(query_text)
        assert request["operationName"] == operation
        payload = self.payload or {
            "data": {
                "gene": {
                    "gene_id": gene_id,
                    "symbol": variable_values.get("geneSymbol") or "GSTT1",
                    "operation": operation,
                    "nested": {"z": 1, "a": 2},
                }
            }
        }
        return FakeResponse(payload)


def test_fetch_genes_writes_raw_responses_and_graphql_copies(monkeypatch, tmp_path):
    http_client = FakeClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    output_dir = tmp_path / "responses"

    result, latest_path = fetch.fetch_genes(
        _single_gene_config(),
        output_dir=output_dir,
        request_delay=0,
    )

    output_parent = output_dir / fetch.DATA_DIR_NAME
    assert isinstance(result, Path)
    assert isinstance(latest_path, Path)
    assert result.parent == output_parent
    assert latest_path == output_parent / "latest"
    datetime.strptime(result.name, "%Y_%m_%d_%H_%M_%S_%f")
    operation_names = ["Gene", "VariantsInGene", "StructuralVariantsInGene"]
    expected_names = {
        "responses.jsonl",
        "queries.graphql",
        "schema.graphql",
    }
    assert {path.name for path in result.iterdir()} == expected_names
    assert latest_path.is_symlink()
    assert latest_path.readlink() == Path(result.name)
    assert latest_path.resolve() == result
    assert set(output_parent.iterdir()) == {result, latest_path}

    jsonl_path = result / "responses.jsonl"
    jsonl_text = jsonl_path.read_text(encoding="utf-8")
    response_records = [json.loads(line) for line in jsonl_text.splitlines()]
    assert len(response_records) == len(operation_names)
    assert all(record["gene_id"] == "ENSG00000184674" for record in response_records)
    assert [record["operation"] for record in response_records] == operation_names
    assert [record["variables"] for record in response_records] == [
        {
            "geneId": "ENSG00000184674",
            "geneSymbol": "GSTT1",
            "referenceGenome": "GRCh37",
        },
        {
            "geneId": "ENSG00000184674",
            "datasetId": "gnomad_r2_1",
            "referenceGenome": "GRCh37",
        },
        {
            "geneId": "ENSG00000184674",
            "datasetId": "gnomad_sv_r2_1",
            "referenceGenome": "GRCh37",
        },
    ]
    assert all("response" in record for record in response_records)
    assert jsonl_text.endswith("\n")
    gene_response = response_records[0]["response"]
    assert gene_response["data"]["gene"]["nested"] == {"z": 1, "a": 2}
    assert (result / "queries.graphql").read_bytes() == queries.QUERY_FILE.read_bytes()
    assert (result / "schema.graphql").read_bytes() == queries.SCHEMA_FILE.read_bytes()

    assert not (result / "manifest.json").exists()

    assert len(http_client.calls) == len(operation_names)
    assert all(call[0] == fetch.API_URL for call in http_client.calls)
    assert [
        _operation_name(query_text) for _, query_text, _ in http_client.calls
    ] == operation_names
    assert [variables for _, _, variables in http_client.calls] == [
        {
            "geneId": "ENSG00000184674",
            "geneSymbol": "GSTT1",
            "referenceGenome": "GRCh37",
        },
        {
            "geneId": "ENSG00000184674",
            "datasetId": "gnomad_r2_1",
            "referenceGenome": "GRCh37",
        },
        {
            "geneId": "ENSG00000184674",
            "datasetId": "gnomad_sv_r2_1",
            "referenceGenome": "GRCh37",
        },
    ]


def test_fetch_genes_writes_one_record_per_response(monkeypatch, tmp_path):
    http_client = FakeClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)

    result, _ = fetch.fetch_genes(
        _two_gene_config(),
        output_dir=tmp_path / "responses",
        request_delay=0,
    )

    records = [
        json.loads(line)
        for line in (result / "responses.jsonl")
        .read_text(encoding="utf-8")
        .splitlines()
    ]
    assert len(http_client.calls) == 6
    assert len(records) == 6
    assert [record["gene_id"] for record in records] == [
        "ENSG00000184674",
        "ENSG00000184674",
        "ENSG00000184674",
        "ENSG00000134184",
        "ENSG00000134184",
        "ENSG00000134184",
    ]
    expected_operations = [
        "Gene",
        "VariantsInGene",
        "StructuralVariantsInGene",
        "Gene",
        "VariantsInGene",
        "StructuralVariantsInGene",
    ]
    assert [record["operation"] for record in records] == expected_operations
    assert [_operation_name(query_text) for _, query_text, _ in http_client.calls] == [
        *expected_operations,
    ]


def test_fetch_genes_logs_each_graphql_request(monkeypatch, tmp_path, caplog):
    http_client = FakeClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    gene_id = "ENSG00000184674"

    with caplog.at_level(logging.INFO, logger="otodreas_gst_ki.gnomad.fetch"):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=tmp_path / "responses",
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
    operation_names = [
        _operation_name(query_text) for _, query_text, _ in http_client.calls
    ]

    assert operation_names == ["Gene", "VariantsInGene", "StructuralVariantsInGene"]
    assert len(started) == len(http_client.calls)
    assert len(finished) == len(http_client.calls)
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
    class TimeoutClient(FakeClient):
        def post(self, url, text):
            raise TimeoutError("simulated timeout")

    http_client = TimeoutClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    gene_id = "ENSG00000184674"
    operation_name = "Gene"

    with (
        caplog.at_level(logging.INFO, logger="otodreas_gst_ki.gnomad.fetch"),
        pytest.raises(TimeoutError, match="simulated timeout"),
    ):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=tmp_path / "responses",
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


def test_fetch_writes_each_response_before_the_next_request(monkeypatch, tmp_path):
    class SecondRequestFails(FakeClient):
        def post(self, url, text):
            if len(self.calls) == 1:
                raise TimeoutError("simulated timeout")
            return super().post(url, text)

    http_client = SecondRequestFails()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    output_dir = tmp_path / "responses"

    with pytest.raises(TimeoutError, match="simulated timeout"):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=output_dir,
            request_delay=0,
        )

    run_dir = next((output_dir / fetch.DATA_DIR_NAME).iterdir())
    records = [
        json.loads(line)
        for line in (run_dir / "responses.jsonl")
        .read_text(encoding="utf-8")
        .splitlines()
    ]
    assert len(records) == 1
    assert records[0]["gene_id"] == "ENSG00000184674"
    assert records[0]["operation"] == "Gene"


def test_fetch_genes_skips_sv_operation_without_dataset(monkeypatch, tmp_path):
    http_client = FakeClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    gene_id = "ENSG00000184674"
    gene_config = config.GnomadGeneConfig(
        gnomad_dataset="gnomad_r2_1",
        reference_genome="GRCh37",
        short_tandem_repeat_dataset="gnomad_r3",
        include_short_tandem_repeats=False,
    )

    result, _ = fetch.fetch_genes(
        _config_for_genes({gene_id: gene_config}),
        output_dir=tmp_path / "responses",
        request_delay=0,
    )

    assert [_operation_name(query_text) for _, query_text, _ in http_client.calls] == [
        "Gene",
        "VariantsInGene",
    ]
    records = [
        json.loads(line)
        for line in (result / "responses.jsonl")
        .read_text(encoding="utf-8")
        .splitlines()
    ]
    assert [record["operation"] for record in records] == [
        "Gene",
        "VariantsInGene",
    ]


def test_fetch_rejects_invalid_query_before_creating_http_client(monkeypatch, tmp_path):
    monkeypatch.setattr(
        queries,
        "QUERY_SOURCE",
        "query Gene { fieldThatDoesNotExist }",
    )

    def fail_if_called(*_):
        pytest.fail("Invalid query must be rejected before creating the HTTP client")

    monkeypatch.setattr(fetch, "HttpClient", fail_if_called)
    output_dir = tmp_path / "responses"

    with pytest.raises(ValueError, match="GraphQL query validation failed"):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=output_dir,
            request_delay=0,
        )

    assert not (output_dir / fetch.DATA_DIR_NAME).exists()


@pytest.mark.parametrize(
    ("payload", "message"),
    [
        ({"errors": [{"message": "invalid"}], "data": None}, "contains errors"),
        ({"data": None}, "does not contain data"),
        ({"errors": [{"message": "invalid"}]}, "contains errors"),
    ],
)
def test_fetch_raises_for_graphql_response_errors(
    monkeypatch, tmp_path, payload, message
):
    http_client = FakeClient(payload)
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)

    with pytest.raises(fetch.GraphQLResponseError, match=message):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=tmp_path / "responses",
            request_delay=0,
        )


def test_fetch_allows_empty_graphql_errors_array(monkeypatch, tmp_path):
    http_client = FakeClient(
        {
            "errors": [],
            "data": {
                "gene": {
                    "gene_id": "ENSG00000184674",
                    "symbol": "GSTT1",
                }
            },
        }
    )
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)

    fetch.fetch_genes(
        _single_gene_config(),
        output_dir=tmp_path / "responses",
        request_delay=0,
    )


@pytest.mark.parametrize(
    ("gene_response", "message"),
    [
        (
            {"gene_id": "ENSG00000134184", "symbol": "GSTT1"},
            "gene_id mismatch",
        ),
        (
            {"gene_id": "ENSG00000184674", "symbol": "GSTM1"},
            "symbol mismatch",
        ),
    ],
)
def test_fetch_rejects_gene_identity_mismatch(
    monkeypatch, tmp_path, gene_response, message
):
    http_client = FakeClient({"data": {"gene": gene_response}})
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)

    with pytest.raises(fetch.GraphQLResponseError, match=message):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=tmp_path / "responses",
            request_delay=0,
        )

    run_dir = next((tmp_path / "responses" / fetch.DATA_DIR_NAME).iterdir())
    assert (run_dir / "responses.jsonl").read_text(encoding="utf-8") == ""


def test_fetch_genes_fails_if_timestamped_directory_already_exists(
    monkeypatch, tmp_path
):
    class FixedDatetime(datetime):
        @classmethod
        def now(cls, tz=None):
            return cls(2026, 1, 2, 3, 4)

    monkeypatch.setattr(fetch, "datetime", FixedDatetime)
    http_client = FakeClient()
    monkeypatch.setattr(fetch, "HttpClient", lambda: http_client)
    output_dir = tmp_path / "responses"
    gene_config = _single_gene_config()

    fetch.fetch_genes(
        gene_config,
        output_dir=output_dir,
        request_delay=0,
    )
    with pytest.raises(FileExistsError):
        fetch.fetch_genes(
            gene_config,
            output_dir=output_dir,
            request_delay=0,
        )


def test_fetch_genes_updates_latest_symlink(monkeypatch, tmp_path):
    timestamps = iter(
        (
            datetime(2026, 1, 2, 3, 4, 0),
            datetime(2026, 1, 2, 3, 4, 1),
        )
    )

    class SequentialDatetime(datetime):
        @classmethod
        def now(cls, tz=None):
            return next(timestamps)

    monkeypatch.setattr(fetch, "datetime", SequentialDatetime)
    monkeypatch.setattr(fetch, "HttpClient", FakeClient)
    output_dir = tmp_path / "responses"

    first_result, latest_path = fetch.fetch_genes(
        _single_gene_config(),
        output_dir=output_dir,
        request_delay=0,
    )
    assert latest_path.resolve() == first_result

    second_result, second_latest_path = fetch.fetch_genes(
        _single_gene_config(),
        output_dir=output_dir,
        request_delay=0,
    )

    assert second_result != first_result
    assert second_latest_path == latest_path
    assert first_result.is_dir()
    assert latest_path.is_symlink()
    assert latest_path.readlink() == Path(second_result.name)
    assert latest_path.resolve() == second_result


def test_fetch_genes_preserves_existing_file_named_latest(monkeypatch, tmp_path):
    output_dir = tmp_path / "responses"
    output_parent = output_dir / fetch.DATA_DIR_NAME
    output_parent.mkdir(parents=True)
    latest_path = output_parent / "latest"
    latest_path.write_text("existing data", encoding="utf-8")

    with pytest.raises(FileExistsError, match="already exists"):
        fetch.fetch_genes(
            _single_gene_config(),
            output_dir=output_dir,
            request_delay=0,
        )

    assert latest_path.read_text(encoding="utf-8") == "existing data"
    assert list(output_parent.iterdir()) == [latest_path]
