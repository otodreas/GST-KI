"""Fetch and save raw gene and variant responses from the gnomAD GraphQL API."""

import json
import logging
import time
from collections.abc import Sequence
from datetime import UTC, datetime
from importlib.resources import files
from pathlib import Path
from typing import Any
from urllib.parse import quote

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
_GRAPHQL_SCHEMA = build_schema(
    files(__package__).joinpath("gnomad_api/schema.graphql").read_text()
)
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
    result = session.execute(query)
    if request_delay:
        time.sleep(request_delay)
    return result


def _timestamp() -> str:
    return datetime.now(UTC).isoformat().replace("+00:00", "Z")


def _write_response(
    output_dir: Path,
    gene_id: str,
    query: Any,
    response: dict[str, Any],
    manifest_files: dict[str, str],
) -> None:
    operation = get_operation_ast(query.document)
    if operation is None or operation.name is None:
        raise ValueError("Cannot write a response for an unnamed GraphQL operation")
    operation_name = operation.name.value
    filename = f"{quote(gene_id, safe='')}_{operation_name}.json"
    response_path = output_dir / filename
    response_path.write_text(
        json.dumps(response, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    manifest_files[filename] = _timestamp()


def _fetch_gene(
    session: Any,
    gene_id: str,
    config: GnomadGeneConfig,
    request_delay: float,
    output_dir: Path,
    manifest_files: dict[str, str],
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
            output_dir,
            gene_id,
            query,
            _execute(session, query, variables, request_delay),
            manifest_files,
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

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    query_path = output_path / "queries.graphql"
    query_path.write_bytes(_QUERY_FILE.read_bytes())
    manifest_files = {"queries.graphql": _timestamp()}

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
                    output_path,
                    manifest_files,
                )

    manifest = {
        "files": manifest_files,
        "generated_at": _timestamp(),
    }
    (output_path / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    logger.info("Saved gnomAD responses and manifest to %s", output_path)
    return output_path
