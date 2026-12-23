"""Polars schemas and hand-authored gnomAD response flattening."""

import logging
from typing import Any

import polars as pl

logger = logging.getLogger(__name__)

TABLE_SCHEMAS: dict[str, pl.Schema] = {
    "gene": pl.Schema(
        {
            "gene_id": pl.String(),
            "gene_symbol": pl.String(),
            "reference_genome": pl.String(),
            "symbol": pl.String(),
            "canonical_transcript_id": pl.String(),
            "flags": pl.List(pl.String()),
            "gnomad_constraint__exp_mis": pl.Float64(),
            "gnomad_constraint__exp_syn": pl.Float64(),
            "gnomad_constraint__obs_mis": pl.Int64(),
            "gnomad_constraint__obs_syn": pl.Int64(),
            "gnomad_constraint__flags": pl.List(pl.String()),
        }
    ),
    "snv": pl.Schema(
        {
            "gene_id": pl.String(),
            "gene_symbol": pl.String(),
            "canonical_transcript_id": pl.String(),
            "dataset_id": pl.String(),
            "reference_genome": pl.String(),
            "variant_id": pl.String(),
            "consequence": pl.String(),
            "rsids": pl.List(pl.String()),
            "transcript_id": pl.String(),
            "ref": pl.String(),
            "alt": pl.String(),
            "exome__filters": pl.List(pl.String()),
            "genome__filters": pl.List(pl.String()),
            "joint__ac": pl.Int64(),
            "joint__an": pl.Int64(),
            "af_joint": pl.Float64(),
            "exonic": pl.Boolean(),
            "in_clinvar": pl.Boolean(),
        }
    ),
    "clinvar": pl.Schema(
        {
            "gene_id": pl.String(),
            "gene_symbol": pl.String(),
            "dataset_id": pl.String(),
            "reference_genome": pl.String(),
            "variant_id": pl.String(),
            "clinvar_reference_genome": pl.String(),
            "chrom": pl.String(),
            "pos": pl.UInt64(),
            "ref": pl.String(),
            "alt": pl.String(),
            "clinical_significance": pl.String(),
            "clinvar_variation_id": pl.String(),
            "gold_stars": pl.UInt8(),
            "in_gnomad": pl.Boolean(),
            "major_consequence": pl.String(),
            "review_status": pl.String(),
            "transcript_id": pl.String(),
            "clinvar_release_date": pl.String(),
        }
    ),
    "sv": pl.Schema(
        {
            "gene_id": pl.String(),
            "gene_symbol": pl.String(),
            "dataset_id": pl.String(),
            "reference_genome": pl.String(),
            "variant_id": pl.String(),
            "filters": pl.List(pl.String()),
        }
    ),
}


def flatten_record(record: dict[str, Any]) -> dict[str, list[dict[str, Any]]]:
    operation = record.get("operation")
    if operation == "Gene":
        return {"gene": _flatten_gene(record)}
    if operation == "VariantsInGene":
        return {
            "snv": _flatten_snvs(record),
            "clinvar": _flatten_clinvar(record),
        }
    if operation == "StructuralVariantsInGene":
        return {"sv": _flatten_svs(record)}
    raise ValueError(f"Unsupported gnomAD operation {operation!r}")


def create_dataframes(
    rows_by_table: dict[str, list[dict[str, Any]]],
) -> dict[str, pl.DataFrame]:
    frames: dict[str, pl.DataFrame] = {}
    for table, schema in TABLE_SCHEMAS.items():
        if not schema:
            raise NotImplementedError(f"Define the Polars schema for {table}")
        expected_columns = set(schema.names())
        for row_number, row in enumerate(rows_by_table[table], start=1):
            actual_columns = set(row)
            missing_columns = sorted(expected_columns - actual_columns)
            extra_columns = sorted(actual_columns - expected_columns, key=str)
            if missing_columns or extra_columns:
                raise ValueError(
                    f"Flattened {table} row {row_number} does not match its schema; "
                    f"missing columns: {missing_columns}; "
                    f"extra columns: {extra_columns}"
                )
        try:
            frames[table] = pl.DataFrame(rows_by_table[table], schema=schema)
        except pl.exceptions.PolarsError as error:
            raise ValueError(
                f"Flattened {table} values do not match its Polars schema: {error}"
            ) from error
    return frames


def add_gene_metadata(rows_by_table: dict[str, list[dict[str, Any]]]) -> None:
    gene_metadata = {row["gene_id"]: row for row in rows_by_table["gene"]}
    for table in ("snv", "clinvar", "sv"):
        for row_number, row in enumerate(rows_by_table[table], start=1):
            gene = gene_metadata.get(row["gene_id"])
            if gene is None:
                raise ValueError(
                    f"Cannot add gene metadata to {table} row {row_number}: "
                    f"no Gene response for gene_id={row['gene_id']!r}"
                )
            row["gene_symbol"] = gene["gene_symbol"]
            if table == "snv":
                row["canonical_transcript_id"] = gene["canonical_transcript_id"]


def _flatten_gene(record: dict[str, Any]) -> list[dict[str, Any]]:
    gene = record["response"]["data"]["gene"]
    constraint = gene["gnomad_constraint"]
    variables = record["variables"]

    return [
        {
            "gene_id": gene["gene_id"],
            "gene_symbol": gene["symbol"],
            "reference_genome": variables["referenceGenome"],
            "symbol": gene["symbol"],
            "canonical_transcript_id": gene["canonical_transcript_id"],
            "flags": gene["flags"],
            "gnomad_constraint__exp_mis": (
                constraint["exp_mis"] if constraint is not None else None
            ),
            "gnomad_constraint__exp_syn": (
                constraint["exp_syn"] if constraint is not None else None
            ),
            "gnomad_constraint__obs_mis": (
                constraint["obs_mis"] if constraint is not None else None
            ),
            "gnomad_constraint__obs_syn": (
                constraint["obs_syn"] if constraint is not None else None
            ),
            "gnomad_constraint__flags": (
                constraint["flags"] if constraint is not None else None
            ),
        }
    ]


def _flatten_snvs(record: dict[str, Any]) -> list[dict[str, Any]]:
    gene = record["response"]["data"]["gene"]
    variables = record["variables"]
    variants = gene["variants"]
    clinvar_variant_ids = {
        variant["variant_id"] for variant in gene["clinvar_variants"]
    }
    flattened_rows = []
    missing_joint_count = 0
    for variant in variants:
        joint = variant["joint"]
        joint_ac = joint["ac"] if joint is not None else None
        joint_an = joint["an"] if joint is not None else None
        variant_id = variant["variant_id"]
        row = {
            "gene_id": record["gene_id"],
            "dataset_id": variables["datasetId"],
            "reference_genome": variables["referenceGenome"],
            "variant_id": variant_id,
            "consequence": variant["consequence"],
            "rsids": variant["rsids"],
            "transcript_id": variant["transcript_id"],
            "ref": variant["ref"],
            "alt": variant["alt"],
            "exome__filters": None,
            "genome__filters": None,
            "joint__ac": joint_ac,
            "joint__an": joint_an,
            "af_joint": (
                joint_ac / joint_an
                if joint_ac is not None and joint_an is not None and joint_an > 0
                else None
            ),
            "exonic": variant["consequence"] != "intron_variant",
            "in_clinvar": variant_id in clinvar_variant_ids,
        }
        exome = variant["exome"]
        genome = variant["genome"]
        if exome is not None:
            row["exome__filters"] = exome["filters"]
        if genome is not None:
            row["genome__filters"] = genome["filters"]
        if row["joint__ac"] is None or row["joint__an"] is None:
            missing_joint_count += 1
        flattened_rows.append(row)

    if missing_joint_count:
        logger.debug(
            "VariantsInGene response for gene_id=%s has %d of %d variants "
            "without joint allele counts",
            record["gene_id"],
            missing_joint_count,
            len(flattened_rows),
        )

    return flattened_rows


def _flatten_clinvar(record: dict[str, Any]) -> list[dict[str, Any]]:
    data = record["response"]["data"]
    variables = record["variables"]
    clinvar_release_date = data["meta"]["clinvar_release_date"]

    return [
        {
            "gene_id": record["gene_id"],
            "dataset_id": variables["datasetId"],
            "reference_genome": variables["referenceGenome"],
            "variant_id": variant["variant_id"],
            "clinvar_reference_genome": variant["reference_genome"],
            "chrom": variant["chrom"],
            "pos": variant["pos"],
            "ref": variant["ref"],
            "alt": variant["alt"],
            "clinical_significance": variant["clinical_significance"],
            "clinvar_variation_id": variant["clinvar_variation_id"],
            "gold_stars": variant["gold_stars"],
            "in_gnomad": variant["in_gnomad"],
            "major_consequence": variant["major_consequence"],
            "review_status": variant["review_status"],
            "transcript_id": variant["transcript_id"],
            "clinvar_release_date": clinvar_release_date,
        }
        for variant in data["gene"]["clinvar_variants"]
    ]


def _flatten_svs(record: dict[str, Any]) -> list[dict[str, Any]]:
    flattened_dicts = []
    variables = record["variables"]
    for sv in record["response"]["data"]["gene"]["structural_variants"]:
        flattened_dicts.append(
            {
                "gene_id": record["gene_id"],
                "dataset_id": variables["datasetId"],
                "reference_genome": variables["referenceGenome"],
                "variant_id": sv["variant_id"],
                "filters": sv["filters"],
            }
        )

    return flattened_dicts
