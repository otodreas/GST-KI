"""Fetch and save raw gene and variant responses from the gnomAD GraphQL API."""

import json
import logging
import time
from datetime import datetime
from pathlib import Path
from typing import Any
from uuid import uuid4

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
    variables: dict[str, str | bool | None],
    response: dict[str, Any],
) -> None:
    record = {
        "gene_id": gene_id,
        "operation": query.name,
        "variables": variables,
        "response": response,
    }
    with output_file.open("a", encoding="utf-8") as file:
        file.write(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n")


def _validate_gene_identity(
    response: dict[str, Any],
    gene_id: str,
    gene_config: GnomadGeneConfig,
) -> None:
    data = response["data"]
    gene = data.get("gene") if isinstance(data, dict) else None
    if not isinstance(gene, dict):
        raise GraphQLResponseError("Gene response does not contain a gene object")

    response_gene_id = gene.get("gene_id")
    response_symbol = gene.get("symbol")
    if not isinstance(response_gene_id, str) or not isinstance(response_symbol, str):
        raise GraphQLResponseError(
            "Gene response must contain string gene_id and symbol values"
        )
    if response_gene_id != gene_id:
        raise GraphQLResponseError(
            f"Gene response gene_id mismatch: requested {gene_id!r}, "
            f"received {response_gene_id!r}"
        )
    if (
        gene_config.gene_symbol is not None
        and response_symbol != gene_config.gene_symbol
    ):
        raise GraphQLResponseError(
            f"Gene response symbol mismatch for {gene_id!r}: "
            f"configured {gene_config.gene_symbol!r}, received {response_symbol!r}"
        )


def _fetch_gene(
    http_client: HttpClient,
    api_url: str,
    gene_id: str,
    gene_config: GnomadGeneConfig,
    query_operations: tuple[QueryOperation, ...],
    request_delay: float,
    output_file: Path,
) -> None:
    for query in query_operations:
        variables: dict[str, str | bool | None]
        if query.name == "Gene":
            variables = {
                "geneId": gene_id,
                "geneSymbol": gene_config.gene_symbol,
                "referenceGenome": gene_config.reference_genome,
            }
        elif query.name == "VariantsInGene":
            variables = {
                "geneId": gene_id,
                "datasetId": gene_config.gnomad_dataset,
                "referenceGenome": gene_config.reference_genome,
            }
        elif query.name == "StructuralVariantsInGene":
            if gene_config.gnomad_sv_dataset is None:
                continue
            variables = {
                "geneId": gene_id,
                "datasetId": gene_config.gnomad_sv_dataset,
                "referenceGenome": gene_config.reference_genome,
            }
        else:
            raise ValueError(f"Unsupported per-gene query operation {query.name!r}")

        response = _execute(
            http_client,
            api_url,
            query,
            variables,
        )
        if query.name == "Gene":
            _validate_gene_identity(response, gene_id, gene_config)
        _write_response(output_file, gene_id, query, variables, response)
        if request_delay:
            time.sleep(request_delay)


def fetch_genes(
    config: GnomadConfig,
    *,
    output_dir: Path | str,
    api_url: str = API_URL,
    request_delay: float = DEFAULT_REQUEST_DELAY,
) -> tuple[Path, Path]:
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
    latest_path = output_parent / "latest"
    if latest_path.exists() and not latest_path.is_symlink():
        raise FileExistsError(
            f"Cannot create latest symlink because {latest_path} already exists"
        )
    output_path = output_parent / datetime.now().strftime("%Y_%m_%d_%H_%M")
    output_path.mkdir()
    temporary_latest_path = output_parent / f".latest-{uuid4().hex}"
    try:
        temporary_latest_path.symlink_to(
            output_path.name,
            target_is_directory=True,
        )
        temporary_latest_path.replace(latest_path)
    finally:
        temporary_latest_path.unlink(missing_ok=True)
    logger.info(
        "Updated latest gnomAD output symlink: %s -> %s", latest_path, output_path
    )
    # TODO: dump config into data dir. decide if we should just essentially cp the file or dump the model that was used
    query_path = output_path / "queries.graphql"
    query_path.write_bytes(QUERY_FILE.read_bytes())
    schema_path = output_path / "schema.graphql"
    schema_path.write_bytes(SCHEMA_FILE.read_bytes())
    response_file = output_path / "responses.jsonl"
    response_file.touch()

    logger.info(
        "Fetching %d configured genes from gnomAD into %s",
        len(config.genes),
        output_path,
    )
    with HttpClient() as http_client:
        if request_delay:
            time.sleep(request_delay)
        for gene_id, gene_config in config.genes.items():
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
    return (output_path, latest_path)
