"""Fetch and save raw gene and variant responses from the gnomAD GraphQL API."""

import json
import logging
import time
from collections.abc import Sequence
from datetime import datetime
from importlib.resources import files
from pathlib import Path
from typing import Any

from gql import Client, gql
from gql.transport.requests import RequestsHTTPTransport
from graphql import (
    OperationDefinitionNode,
    build_schema,
    get_operation_ast,
    print_ast,
)

from otodreas_gst_ki.gnomad.config import GnomadConfig, GnomadGeneConfig

logger = logging.getLogger(__name__)

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0

_QUERY_FILE = files(__package__).joinpath("gnomad_api/queries.graphql")
_SCHEMA_FILE = files(__package__).joinpath("gnomad_api/schema.graphql")
_GRAPHQL_SCHEMA = build_schema(_SCHEMA_FILE.read_text())
_QUERY_DOCUMENT = gql(_QUERY_FILE.read_text())


def _load_query_operations() -> tuple[tuple[Any, frozenset[str]], ...]:
    operations = []
    for definition in _QUERY_DOCUMENT.document.definitions:
        if not isinstance(definition, OperationDefinitionNode):
            continue
        if definition.name is None:
            raise ValueError("Every GraphQL query operation must have a name")
        query = gql(print_ast(definition))
        variable_names = frozenset(
            variable.variable.name.value
            for variable in definition.variable_definitions or ()
        )
        operations.append((query, variable_names))
    return tuple(operations)


_QUERY_OPERATIONS = _load_query_operations()


def make_client(api_url: str = API_URL, timeout: int = 60) -> Client:
    transport = RequestsHTTPTransport(url=api_url, timeout=timeout)
    return Client(
        schema=_GRAPHQL_SCHEMA,
        transport=transport,
    )


def _execute(
    session: Any,
    query: Any,
    variables: dict[str, str | None],
    request_delay: float,
) -> dict[str, Any]:
    query.variable_values = variables
    operation = get_operation_ast(query.document)
    operation_name = (
        operation.name.value
        if operation is not None and operation.name is not None
        else "unnamed"
    )
    gene_id = variables.get("geneId", "unknown")
    started_at = time.monotonic()
    request_succeeded = False
    logger.info(
        "GraphQL request started: gene_id=%s operation=%s",
        gene_id,
        operation_name,
    )
    try:
        result = session.execute(query)
        request_succeeded = True
    finally:
        logger.info(
            "GraphQL request finished: gene_id=%s operation=%s status=%s "
            "elapsed_seconds=%.2f",
            gene_id,
            operation_name,
            "succeeded" if request_succeeded else "failed",
            time.monotonic() - started_at,
        )

    if request_delay:
        time.sleep(request_delay)

    return result


def _write_response(
    output_file: Path,
    gene_id: str,
    query: Any,
    response: dict[str, Any],
) -> None:
    operation = get_operation_ast(query.document)
    if operation is None or operation.name is None:
        raise ValueError("Cannot write a response for an unnamed GraphQL operation")
    operation_name = operation.name.value
    record = {
        "gene_id": gene_id,
        "operation": operation_name,
        "response": response,
    }
    with output_file.open("a", encoding="utf-8") as file:
        file.write(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n")


def _fetch_gene(
    session: Any,
    gene_id: str,
    config: GnomadGeneConfig,
    request_delay: float,
    output_file: Path,
) -> None:
    variables = {
        "geneId": gene_id,
        "referenceGenome": config.reference_genome,
        "datasetId": config.gnomad_dataset,
        "structuralVariantDatasetId": config.gnomad_sv_dataset,
    }
    for query, variable_names in _QUERY_OPERATIONS:
        if (
            config.gnomad_sv_dataset is None
            and "structuralVariantDatasetId" in variable_names
        ):
            continue
        _write_response(
            output_file,
            gene_id,
            query,
            _execute(session, query, variables, request_delay),
        )


def fetch_genes(
    config: GnomadConfig,
    *,
    output_dir: Path | str,
    gene_ids: Sequence[str] | None = None,
    api_url: str = API_URL,
    request_delay: float = DEFAULT_REQUEST_DELAY,
) -> Path:

    selected_gene_ids = gene_ids if gene_ids is not None else config.genes
    configured_genes = []
    for gene_id in selected_gene_ids:
        try:
            gene_config = config.genes[gene_id]
        except KeyError as error:
            raise ValueError(
                f"No gnomAD configuration for {gene_id!r} in {config.config_file_path}"
            ) from error
        configured_genes.append((gene_id, gene_config))

    output_parent = Path(output_dir)
    output_parent.mkdir(parents=True, exist_ok=True)
    output_path = output_parent / datetime.now().strftime("%Y_%m_%d_%H_%M")
    output_path.mkdir()
    query_path = output_path / "queries.graphql"
    query_path.write_bytes(_QUERY_FILE.read_bytes())
    schema_path = output_path / "schema.graphql"
    schema_path.write_bytes(_SCHEMA_FILE.read_bytes())
    response_file = output_path / "responses.jsonl"
    response_file.touch()

    logger.info(
        "Fetching %d configured genes from gnomAD into %s",
        len(configured_genes),
        output_path,
    )
    if configured_genes:
        client = make_client(api_url)
        with client as session:
            if request_delay:
                time.sleep(request_delay)
            for gene_id, gene_config in configured_genes:
                _fetch_gene(
                    session,
                    gene_id,
                    gene_config,
                    request_delay,
                    response_file,
                )

    logger.info("Saved gnomAD responses and GraphQL documents to %s", output_path)
    return output_path
