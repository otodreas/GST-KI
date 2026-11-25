"""Fetch gene and variant tables from the gnomAD GraphQL API."""

import time
from collections.abc import Sequence
from dataclasses import dataclass
from importlib.resources import files
from types import UnionType
from typing import Any, TypedDict, get_args, get_origin, get_type_hints

import polars as pl
from gql import Client, gql
from gql.transport.requests import RequestsHTTPTransport
from graphql import get_operation_ast, print_ast
from pydantic import ConfigDict, TypeAdapter

from otodreas_gst_ki.gnomad.config import GnomadConfig, GnomadGeneConfig

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0

_QUERY_DOCUMENT = gql(files(__package__).joinpath("data/queries.graphql").read_text())


def _query_for(operation_name: str):
    operation = get_operation_ast(_QUERY_DOCUMENT.document, operation_name)
    if operation is None:
        raise ValueError(f"GraphQL operation {operation_name!r} not found")
    return gql(print_ast(operation))


GENE_QUERY = _query_for("Gene")
VARIANT_QUERY = _query_for("VariantsInGene")
STRUCTURAL_VARIANT_QUERY = _query_for("StructuralVariantsInGene")


class GeneRow(TypedDict):
    gene_id: str
    symbol: str
    canonical_transcript_id: str
    flags: list[str] | None
    exp_syn: float | None
    obs_syn: int | None
    exp_mis: float | None
    obs_mis: int | None


VariantRow = TypedDict(
    "VariantRow",
    {
        "gene_id": str,
        "gene_symbol": str,
        "variant_id": str,
        "pos": int,
        "rsids": list[str] | None,
        "transcript_id": str | None,
        "consequence": str | None,
        "hgvsc": str | None,
        "hgvsp": str | None,
        "lof": str | None,
        "flags": list[str] | None,
        "ac_exome": int,
        "an_exome": int,
        "af_exome": float | None,
        "pass_exome": bool,
        "ac_genome": int,
        "an_genome": int,
        "af_genome": float | None,
        "pass_genome": bool,
        "ac_joint": int,
        "an_joint": int,
        "af_joint": float | None,
        "pass_joint": bool,
        "pass": bool,
    },
)


StructuralVariantRow = TypedDict(
    "StructuralVariantRow",
    {
        "gene_id": str,
        "gene_symbol": str,
        "variant_id": str,
        "consequence": str | None,
        "filters": list[str] | None,
        "pass": bool,
    },
)

for _row_type in (GeneRow, VariantRow, StructuralVariantRow):
    _row_type.__pydantic_config__ = ConfigDict(strict=True, extra="forbid")

_ROW_VALIDATORS = {
    row_type: TypeAdapter(row_type)
    for row_type in (GeneRow, VariantRow, StructuralVariantRow)
}


@dataclass(frozen=True)
class GnomadTables:
    """The three tables returned by a gnomAD fetch."""

    genes: pl.DataFrame
    variants: pl.DataFrame
    structural_variants: pl.DataFrame


def make_client(api_url: str = API_URL, timeout: int = 60) -> Client:
    """Create a synchronous client and validate queries against the API schema."""
    transport = RequestsHTTPTransport(url=api_url, timeout=timeout)
    return Client(transport=transport, fetch_schema_from_transport=True)


def _polars_type(annotation: Any) -> pl.DataType:
    origin = get_origin(annotation)
    if origin in (UnionType,):
        annotation = next(arg for arg in get_args(annotation) if arg is not type(None))
        origin = get_origin(annotation)
    if origin is list:
        return pl.List(_polars_type(get_args(annotation)[0]))
    return {
        str: pl.String,
        int: pl.Int64,
        float: pl.Float64,
        bool: pl.Boolean,
    }[annotation]


def _polars_schema(row_type: type[TypedDict]) -> dict[str, pl.DataType]:
    return {
        name: _polars_type(annotation)
        for name, annotation in get_type_hints(row_type).items()
    }


def _typed_frame(rows: list[dict[str, Any]], row_type: type[TypedDict]) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=_polars_schema(row_type))


def _validate_row(row_type: type[TypedDict], row: dict[str, Any]) -> dict[str, Any]:
    return _ROW_VALIDATORS[row_type].validate_python(row)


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
    gene_symbol: str,
    gene_id: str,
    config: GnomadGeneConfig,
    request_delay: float,
) -> tuple[GeneRow, list[VariantRow], list[StructuralVariantRow]]:
    variables = {
        "geneId": gene_id,
        "referenceGenome": config.reference_genome,
    }
    gene_data = _execute(session, GENE_QUERY, variables, request_delay)["gene"]
    if gene_data is None:
        raise ValueError(f"gnomAD returned no gene for {gene_id}")

    constraint = gene_data.get("gnomad_constraint") or {}
    gene_row = _validate_row(
        GeneRow,
        {
            "gene_id": gene_data["gene_id"],
            "symbol": gene_symbol,
            "canonical_transcript_id": gene_data["canonical_transcript_id"],
            "flags": gene_data.get("flags"),
            "exp_syn": constraint.get("exp_syn"),
            "obs_syn": constraint.get("obs_syn"),
            "exp_mis": constraint.get("exp_mis"),
            "obs_mis": constraint.get("obs_mis"),
        },
    )
    base_variables = {**variables, "datasetId": config.gnomad_dataset}
    variant_data = _execute(session, VARIANT_QUERY, base_variables, request_delay)[
        "gene"
    ]
    if variant_data is None:
        raise ValueError(f"gnomAD returned no variants result for {gene_id}")

    variant_rows: list[VariantRow] = []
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
            row[f"pass_{source}"] = bool(cohort) and not cohort.get("filters")
        row["pass"] = row["pass_exome"] or row["pass_genome"]
        variant_rows.append(_validate_row(VariantRow, row))

    sv_variables = {**variables, "datasetId": config.gnomad_sv_dataset}
    sv_data = _execute(session, STRUCTURAL_VARIANT_QUERY, sv_variables, request_delay)[
        "gene"
    ]
    if sv_data is None:
        raise ValueError(f"gnomAD returned no structural variants result for {gene_id}")
    structural_variant_rows: list[StructuralVariantRow] = []
    for variant in sv_data.get("structural_variants") or []:
        row = {
            "gene_id": gene_data["gene_id"],
            "gene_symbol": gene_symbol,
            **variant,
        }
        row["pass"] = not row["filters"]
        structural_variant_rows.append(_validate_row(StructuralVariantRow, row))
    return gene_row, variant_rows, structural_variant_rows


def fetch_genes(
    config: GnomadConfig,
    *,
    gene_ids: Sequence[str] | None = None,
    api_url: str = API_URL,
    request_delay: float = DEFAULT_REQUEST_DELAY,
) -> GnomadTables:
    """Fetch tables for all configured genes, or a selected subset."""
    gene_rows: list[dict[str, Any]] = []
    variant_rows: list[dict[str, Any]] = []
    structural_variant_rows: list[dict[str, Any]] = []

    selected_gene_ids = gene_ids if gene_ids is not None else config.genes
    configured_genes = []
    for gene_id in selected_gene_ids:
        try:
            gene_config = config.genes[gene_id]
        except KeyError as error:
            raise ValueError(f"No gnomAD configuration for {gene_id}") from error
        configured_genes.append((gene_id, gene_config))

    if configured_genes:
        client = make_client(api_url)
        with client as session:
            if request_delay:
                time.sleep(request_delay)
            for gene_id, gene_config in configured_genes:
                gene_row, variants, structural_variants = _fetch_gene(
                    session,
                    gene_config.gene_symbol,
                    gene_id,
                    gene_config,
                    request_delay,
                )
                gene_rows.append(gene_row)
                variant_rows.extend(variants)
                structural_variant_rows.extend(structural_variants)

    return GnomadTables(
        genes=_typed_frame(gene_rows, GeneRow),
        variants=_typed_frame(variant_rows, VariantRow),
        structural_variants=_typed_frame(structural_variant_rows, StructuralVariantRow),
    )
