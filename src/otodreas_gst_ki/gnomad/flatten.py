"""Polars schemas and hand-authored gnomAD response flattening. Flattening logic should be written by hand to accommodate effective SQL and reasoning about data."""

from typing import Any

import polars as pl

TABLE_SCHEMAS: dict[str, pl.Schema] = {
    "gene": pl.Schema(
        {
            "gene_id": pl.String(),
            "gene_symbol": pl.String(),
            "reference_genome": pl.String(),
            "symbol": pl.String(),
            "canonical_transcript_id": pl.String(),
            "gnomad_constraint__exp_mis": pl.Float64(),
            "gnomad_constraint__exp_syn": pl.Float64(),
            "gnomad_constraint__obs_mis": pl.Int64(),
            "gnomad_constraint__obs_syn": pl.Int64(),
        }
    ),
    "snv": pl.Schema(
        {
            "gene_id": pl.String(),
            "dataset_id": pl.String(),
            "reference_genome": pl.String(),
            "clinvar_variants__variant_id": pl.String(),
            "clinvar_variants__reference_genome": pl.String(),
            "clinvar_variants__chrom": pl.String(),
            "clinvar_variants__pos": pl.UInt64(),
            "clinvar_variants__ref": pl.String(),
            "clinvar_variants__alt": pl.String(),
            "clinvar_variants__clinical_significance": pl.String(),
            "clinvar_variants__clinvar_variation_id": pl.String(),
            "clinvar_variants__gold_stars": pl.UInt8(),
            "clinvar_variants__in_gnomad": pl.Boolean(),
            "clinvar_variants__major_consequence": pl.String(),
            "clinvar_variants__review_status": pl.String(),
            "clinvar__transcript_id": pl.String(),
            "clinvar_release_date": pl.String(),
            "variant_id": pl.String(),
            "consequence": pl.String(),
            "rsids": pl.List(pl.String()),
            "transcript_id": pl.String(),
            "ref": pl.String(),
            "alt": pl.String(),
            "exome__filters": pl.List(pl.String()),
            "genome__filters": pl.List(pl.String()),
        }
    ),
    "sv": pl.Schema(
        {
            "gene_id": pl.String(),
            "dataset_id": pl.String(),
            "reference_genome": pl.String(),
            "variant_id": pl.String(),
            "filters": pl.List(pl.String()),
        }
    ),
}


def flatten_record(record: dict[str, Any]) -> tuple[str, list[dict[str, Any]]]:
    operation = record.get("operation")
    if operation == "Gene":
        return "gene", _flatten_gene(record)
    if operation == "VariantsInGene":
        return "snv", _flatten_snvs(record)
    if operation == "StructuralVariantsInGene":
        return "sv", _flatten_svs(record)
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


def _flatten_gene(record: dict[str, Any]) -> list[dict[str, Any]]:
    gene = record["response"]["data"]["gene"]
    constraint = gene["gnomad_constraint"]
    variables = record["variables"]

    return [
        {
            "gene_id": gene["gene_id"],
            "gene_symbol": variables["geneSymbol"],
            "reference_genome": variables["referenceGenome"],
            "symbol": gene["symbol"],
            "canonical_transcript_id": gene["canonical_transcript_id"],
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
        }
    ]


def _flatten_snvs(record: dict[str, Any]) -> list[dict[str, Any]]:
    data = record["response"]["data"]
    gene = data["gene"]
    variables = record["variables"]
    clinvar_release_date = data["meta"]["clinvar_release_date"]
    clinvar_variants = gene["clinvar_variants"]
    variants = gene["variants"]
    clinvar_by_variant_id: dict[str, list[dict[str, Any]]] = {}
    for clinvar_variant in clinvar_variants:
        clinvar_by_variant_id.setdefault(clinvar_variant["variant_id"], []).append(
            clinvar_variant
        )

    variant_ids = {variant["variant_id"] for variant in variants}
    flattened_rows = []
    for variant in variants:
        clinvar_matches = clinvar_by_variant_id.get(variant["variant_id"], [])
        if not clinvar_matches:
            flattened_rows.append(
                _flatten_snv_pair(clinvar_release_date, None, variant)
            )
            continue
        for clinvar_variant in clinvar_matches:
            flattened_rows.append(
                _flatten_snv_pair(clinvar_release_date, clinvar_variant, variant)
            )

    for clinvar_variant in clinvar_variants:
        if clinvar_variant["variant_id"] not in variant_ids:
            flattened_rows.append(
                _flatten_snv_pair(clinvar_release_date, clinvar_variant, None)
            )

    for row in flattened_rows:
        row.update(
            {
                "gene_id": record["gene_id"],
                "dataset_id": variables["datasetId"],
                "reference_genome": variables["referenceGenome"],
            }
        )

    return flattened_rows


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


def _flatten_snv_pair(
    clinvar_release_date: str,
    clinvar_variant: dict[str, Any] | None,
    variant: dict[str, Any] | None,
) -> dict[str, Any]:
    flattened_row: dict[str, Any] = {
        "clinvar_variants__variant_id": None,
        "clinvar_variants__reference_genome": None,
        "clinvar_variants__chrom": None,
        "clinvar_variants__pos": None,
        "clinvar_variants__ref": None,
        "clinvar_variants__alt": None,
        "clinvar_variants__clinical_significance": None,
        "clinvar_variants__clinvar_variation_id": None,
        "clinvar_variants__gold_stars": None,
        "clinvar_variants__in_gnomad": None,
        "clinvar_variants__major_consequence": None,
        "clinvar_variants__review_status": None,
        "clinvar__transcript_id": None,
        "clinvar_release_date": clinvar_release_date,
        "variant_id": None,
        "consequence": None,
        "rsids": None,
        "transcript_id": None,
        "ref": None,
        "alt": None,
        "exome__filters": None,
        "genome__filters": None,
    }

    if clinvar_variant is not None:
        flattened_row.update(
            {
                "clinvar_variants__variant_id": clinvar_variant["variant_id"],
                "clinvar_variants__reference_genome": clinvar_variant[
                    "reference_genome"
                ],
                "clinvar_variants__chrom": clinvar_variant["chrom"],
                "clinvar_variants__pos": clinvar_variant["pos"],
                "clinvar_variants__ref": clinvar_variant["ref"],
                "clinvar_variants__alt": clinvar_variant["alt"],
                "clinvar_variants__clinical_significance": clinvar_variant[
                    "clinical_significance"
                ],
                "clinvar_variants__clinvar_variation_id": clinvar_variant[
                    "clinvar_variation_id"
                ],
                "clinvar_variants__gold_stars": clinvar_variant["gold_stars"],
                "clinvar_variants__in_gnomad": clinvar_variant["in_gnomad"],
                "clinvar_variants__major_consequence": clinvar_variant[
                    "major_consequence"
                ],
                "clinvar_variants__review_status": clinvar_variant["review_status"],
                "clinvar__transcript_id": clinvar_variant["transcript_id"],
            }
        )

    if variant is not None:
        flattened_row.update(
            {
                "variant_id": variant["variant_id"],
                "consequence": variant["consequence"],
                "rsids": variant["rsids"],
                "transcript_id": variant["transcript_id"],
                "ref": variant["ref"],
                "alt": variant["alt"],
            }
        )
        exome = variant["exome"]
        genome = variant["genome"]
        if exome is not None:
            flattened_row["exome__filters"] = exome["filters"]
        if genome is not None:
            flattened_row["genome__filters"] = genome["filters"]

    return flattened_row
