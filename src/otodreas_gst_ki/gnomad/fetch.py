"""Fetch gene and variant tables from the gnomAD GraphQL API."""

import time
from collections.abc import Sequence
from dataclasses import dataclass
from importlib.resources import files
from typing import Any

import polars as pl
from gql import Client, gql
from gql.transport.requests import RequestsHTTPTransport
from graphql import build_schema, get_operation_ast, print_ast

from otodreas_gst_ki.gnomad.config import GnomadConfig, GnomadGeneConfig

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0

_GRAPHQL_SCHEMA = build_schema(
    files(__package__).joinpath("gnomad_api/schema.graphql").read_text()
)
_QUERY_DOCUMENT = gql(
    files(__package__).joinpath("gnomad_api/queries.graphql").read_text()
)


def _query_for(operation_name: str):
    operation = get_operation_ast(_QUERY_DOCUMENT.document, operation_name)
    if operation is None:
        raise ValueError(f"GraphQL operation {operation_name!r} not found")
    return gql(print_ast(operation))


GENE_QUERY = _query_for("Gene")
VARIANT_QUERY = _query_for("SNV")
STRUCTURAL_VARIANT_QUERY = _query_for("SV")


_GENE_SCHEMA = pl.Schema(
    {
        "gene_id": pl.String,
        "gene_symbol": pl.String,
        "canonical_transcript_id": pl.String,
        "flags": pl.List(pl.String),
        "exp_syn": pl.Float64,
        "obs_syn": pl.Int64,
        "exp_mis": pl.Float64,
        "obs_mis": pl.Int64,
    }
)
_VARIANT_SCHEMA = pl.Schema(
    {
        "gene_id": pl.String,
        "gene_symbol": pl.String,
        "variant_id": pl.String,
        "pos": pl.Int64,
        "rsids": pl.List(pl.String),
        "transcript_id": pl.String,
        "consequence": pl.String,
        "hgvsc": pl.String,
        "hgvsp": pl.String,
        "lof": pl.String,
        "flags": pl.List(pl.String),
        "ac_exome": pl.Int64,
        "an_exome": pl.Int64,
        "af_exome": pl.Float64,
        "filters_exome": pl.List(pl.String),
        "ac_genome": pl.Int64,
        "an_genome": pl.Int64,
        "af_genome": pl.Float64,
        "filters_genome": pl.List(pl.String),
        "ac_joint": pl.Int64,
        "an_joint": pl.Int64,
        "af_joint": pl.Float64,
        "filters_joint": pl.List(pl.String),
    }
)
_STRUCTURAL_VARIANT_SCHEMA = pl.Schema(
    {
        "gene_id": pl.String,
        "gene_symbol": pl.String,
        "variant_id": pl.String,
        "consequence": pl.String,
        "filters": pl.List(pl.String),
    }
)


@dataclass(frozen=True)
class GnomadTables:
    """The three tables returned by a gnomAD fetch."""

    genes: pl.DataFrame
    variants: pl.DataFrame
    structural_variants: pl.DataFrame


def make_client(api_url: str = API_URL, timeout: int = 60) -> Client:
    """Create a client that validates queries against the local API schema."""
    transport = RequestsHTTPTransport(url=api_url, timeout=timeout)
    return Client(
        schema=_GRAPHQL_SCHEMA,
        transport=transport,
        fetch_schema_from_transport=False,
    )


def _dataframe(rows: list[dict[str, Any]], schema: pl.Schema) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=schema)


def _execute(
    session: Any,
    query: Any,
    variables: dict[str, str],
    request_delay: float,
) -> dict[str, Any]:
    query.variable_values = variables
    result = session.execute(query)
    if request_delay:
        time.sleep(request_delay)
    return result


def _fetch_gene(
    session: Any,
    gene_id: str,
    config: GnomadGeneConfig,
    request_delay: float,
) -> tuple[dict[str, Any], list[dict[str, Any]], list[dict[str, Any]]]:
    variables = {
        "geneId": gene_id,
        "referenceGenome": config.reference_genome,
    }
    gene_data = _execute(session, GENE_QUERY, variables, request_delay)["gene"]
    if gene_data is None:
        raise ValueError(f"gnomAD returned no gene for {gene_id}")

    gene_symbol = gene_data["symbol"]
    if config.gene_symbol is not None and config.gene_symbol != gene_symbol:
        raise ValueError(
            f"Configured gene symbol {config.gene_symbol!r} does not match "
            f"gnomAD symbol {gene_symbol!r} for {gene_id}"
        )

    constraint = gene_data.get("gnomad_constraint") or {}
    gene_row = {
        "gene_id": gene_data["gene_id"],
        "gene_symbol": gene_symbol,
        "canonical_transcript_id": gene_data["canonical_transcript_id"],
        "flags": gene_data.get("flags"),
        "exp_syn": constraint.get("exp_syn"),
        "obs_syn": constraint.get("obs_syn"),
        "exp_mis": constraint.get("exp_mis"),
        "obs_mis": constraint.get("obs_mis"),
    }
    base_variables = {**variables, "datasetId": config.gnomad_dataset}
    variant_data = _execute(session, VARIANT_QUERY, base_variables, request_delay)[
        "gene"
    ]
    if variant_data is None:
        raise ValueError(f"gnomAD returned no variants result for {gene_id!r}")

    variant_rows: list[dict[str, Any]] = []
    for variant in variant_data.get("variants") or []:
        row = {
            "gene_id": gene_data["gene_id"],
            "gene_symbol": gene_symbol,
            **{
                key: variant.get(key)
                for key in (
                    "variant_id",
                    "pos",
                    "rsids",
                    "transcript_id",
                    "consequence",
                    "hgvsc",
                    "hgvsp",
                    "lof",
                    "flags",
                )
            },
        }
        for source in ("exome", "genome", "joint"):
            cohort = variant.get(source)
            ac = cohort.get("ac", 0) if cohort else 0
            an = cohort.get("an", 0) if cohort else 0
            row[f"ac_{source}"] = ac
            row[f"an_{source}"] = an
            row[f"af_{source}"] = ac / an if an else None
            row[f"filters_{source}"] = cohort.get("filters") if cohort else None
        variant_rows.append(row)

    structural_variant_rows: list[dict[str, Any]] = []
    if config.gnomad_sv_dataset is not None:
        sv_variables = {
            **variables,
            "structuralVariantDatasetId": config.gnomad_sv_dataset,
        }
        sv_data = _execute(
            session, STRUCTURAL_VARIANT_QUERY, sv_variables, request_delay
        )["gene"]
        if sv_data is None:
            raise ValueError(
                f"gnomAD returned no structural variants result for {gene_id}"
            )
        for variant in sv_data.get("structural_variants") or []:
            row = {
                "gene_id": gene_data["gene_id"],
                "gene_symbol": gene_symbol,
                **variant,
            }
            structural_variant_rows.append(row)
    return gene_row, variant_rows, structural_variant_rows


def fetch_genes(
    config: GnomadConfig,
    *,
    gene_ids: Sequence[str] | None = None,
    api_url: str = API_URL,
    request_delay: float = DEFAULT_REQUEST_DELAY,
) -> GnomadTables:
    """Fetch tables for every gene in the configuration."""
    gene_rows: list[dict[str, Any]] = []
    variant_rows: list[dict[str, Any]] = []
    structural_variant_rows: list[dict[str, Any]] = []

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

    if configured_genes:
        client = make_client(api_url)
        with client as session:
            if request_delay:
                time.sleep(request_delay)
            for gene_id, gene_config in configured_genes:
                gene_row, variants, structural_variants = _fetch_gene(
                    session,
                    gene_id,
                    gene_config,
                    request_delay,
                )
                gene_rows.append(gene_row)
                variant_rows.extend(variants)
                structural_variant_rows.extend(structural_variants)

    return GnomadTables(
        genes=_dataframe(gene_rows, _GENE_SCHEMA),
        variants=_dataframe(variant_rows, _VARIANT_SCHEMA),
        structural_variants=_dataframe(
            structural_variant_rows, _STRUCTURAL_VARIANT_SCHEMA
        ),
    )
