"""Polars schemas and hand-authored gnomAD response flattening. Flattening logic should be written by hand to accommodate effective SQL and reasoning about data."""

from typing import Any

import polars as pl

TABLE_SCHEMAS: dict[str, pl.Schema] = {
    "gene": pl.Schema(
        {
            # TODO: Add flattened gene columns and their Polars types.
        }
    ),
    "snv": pl.Schema(
        {
            # TODO: Add flattened SNV columns and their Polars types.
        }
    ),
    "sv": pl.Schema(
        {
            # TODO: Add flattened SV columns and their Polars types.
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


# TODO: be sure to throw clear errors if flatten doesnt work with the raw response
def _flatten_gene(record: dict[str, Any]) -> list[dict[str, Any]]:
    # TODO: Return one flattened row for this gene response.
    raise NotImplementedError("Implement gene response flattening")


def _flatten_snvs(record: dict[str, Any]) -> list[dict[str, Any]]:
    # TODO: Return one flattened row per SNV in this response.
    raise NotImplementedError("Implement SNV response flattening")


def _flatten_svs(record: dict[str, Any]) -> list[dict[str, Any]]:
    # TODO: Return one flattened row per SV in this response.
    raise NotImplementedError("Implement SV response flattening")
