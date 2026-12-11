"""Fetch and save raw gene and variant responses from the gnomAD GraphQL API."""

import json
import logging
import time
from collections.abc import Sequence
from datetime import datetime
from pathlib import Path
from typing import Any

from otodreas_gst_ki.gnomad.config import GnomadConfig, GnomadGeneConfig
from otodreas_gst_ki.gnomad.queries import (
    QUERY_FILE,
    SCHEMA_FILE,
    QueryOperation,
    get_query_operations,
)

from .client import HttpClient

logger = logging.getLogger(__name__)

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0


class GraphQLResponseError(ValueError):
    pass


def _execute(
    http_client: HttpClient,
    api_url: str,
    query: QueryOperation,
    variables: dict[str, str | bool | None],
) -> dict[str, Any]:
    operation_name = query.name
    gene_id = variables.get("geneId", "unknown")
    started_at = time.monotonic()
    request_succeeded = False
    logger.info(
        "GraphQL request started: gene_id=%s operation=%s",
        gene_id,
        operation_name,
    )
    try:
        request_text = json.dumps(
            {
                "operationName": query.name,
                "query": query.text,
                "variables": variables,
            }
        )
        result = http_client.post(api_url, request_text).json()
        if not isinstance(result, dict):
            raise GraphQLResponseError(
                f"GraphQL response for {operation_name} must be a JSON object"
            )
        if result.get("errors"):
            raise GraphQLResponseError(
                f"GraphQL response for {operation_name} contains errors: "
                f"{result['errors']!r}"
            )
        if "data" not in result or result["data"] is None:
            raise GraphQLResponseError(
                f"GraphQL response for {operation_name} does not contain data"
            )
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

    return result


def _write_response(
    output_file: Path,
    gene_id: str,
    query: QueryOperation,
    response: dict[str, Any],
) -> None:
    record = {
        "gene_id": gene_id,
        "operation": query.name,
        "response": response,
    }
    with output_file.open("a", encoding="utf-8") as file:
        file.write(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n")


def _fetch_gene(
    http_client: HttpClient,
    api_url: str,
    gene_id: str,
    config: GnomadGeneConfig,
    query_operations: tuple[QueryOperation, ...],
    request_delay: float,
    output_file: Path,
) -> None:
    for query in query_operations:
        variables: dict[str, str | bool | None]
        if query.name == "Gene":
            variables = {
                "geneId": gene_id,
                "geneSymbol": config.gene_symbol,
                "referenceGenome": config.reference_genome,
            }
        elif query.name == "VariantsInGene":
            variables = {
                "geneId": gene_id,
                "datasetId": config.gnomad_dataset,
                "referenceGenome": config.reference_genome,
            }
        elif query.name == "StructuralVariantsInGene":
            if config.gnomad_sv_dataset is None:
                continue
            variables = {
                "geneId": gene_id,
                "datasetId": config.gnomad_sv_dataset,
                "referenceGenome": config.reference_genome,
            }
        else:
            raise ValueError(f"Unsupported per-gene query operation {query.name!r}")

        response = _execute(
            http_client,
            api_url,
            query,
            variables,
        )
        _write_response(output_file, gene_id, query, response)
        if request_delay:
            time.sleep(request_delay)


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

    operations_by_name = {
        operation.name: operation for operation in get_query_operations()
    }
    try:
        query_operations = tuple(
            operations_by_name[name]
            for name in ("Gene", "VariantsInGene", "StructuralVariantsInGene")
        )
    except KeyError as error:
        raise ValueError(
            f"queries.graphql does not define required operation {error.args[0]!r}"
        ) from error
    output_parent = Path(output_dir)
    output_parent.mkdir(parents=True, exist_ok=True)
    output_path = output_parent / datetime.now().strftime("%Y_%m_%d_%H_%M")
    output_path.mkdir()
    query_path = output_path / "queries.graphql"
    query_path.write_bytes(QUERY_FILE.read_bytes())
    schema_path = output_path / "schema.graphql"
    schema_path.write_bytes(SCHEMA_FILE.read_bytes())
    response_file = output_path / "responses.jsonl"
    response_file.touch()

    logger.info(
        "Fetching %d configured genes from gnomAD into %s",
        len(configured_genes),
        output_path,
    )
    if configured_genes:
        with HttpClient() as http_client:
            if request_delay:
                time.sleep(request_delay)
            for gene_id, gene_config in configured_genes:
                _fetch_gene(
                    http_client,
                    api_url,
                    gene_id,
                    gene_config,
                    query_operations,
                    request_delay,
                    response_file,
                )

    logger.info("Saved gnomAD responses and GraphQL documents to %s", output_path)
    return output_path
