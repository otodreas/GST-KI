"""Load gnomAD JSONL responses into operation-specific DuckDB tables."""

import json
import logging
from pathlib import Path
from typing import Any

import duckdb
import polars as pl

from otodreas_gst_ki.gnomad import flatten

logger = logging.getLogger(__name__)

RESPONSE_FILENAME = "responses.jsonl"


def load_gnomad_responses(
    input_path: str | Path,
    connection: duckdb.DuckDBPyConnection,
) -> None:
    source = _response_file(input_path)
    rows_by_table = _load_jsonl(source)
    frames = flatten.create_dataframes(rows_by_table)
    _write_frames(connection, frames)

    logger.info(
        "Loaded gnomAD responses from %s into in-memory DuckDB: "
        "genes=%d, snvs=%d, clinvar_variants=%d, svs=%d",
        source,
        len(rows_by_table["gene"]),
        len(rows_by_table["snv"]),
        len(rows_by_table["clinvar"]),
        len(rows_by_table["sv"]),
    )


def _load_jsonl(source: Path) -> dict[str, list[dict[str, Any]]]:
    rows_by_table: dict[str, list[dict[str, Any]]] = {
        table: [] for table in flatten.TABLE_SCHEMAS
    }

    with source.open(encoding="utf-8") as response_file:
        for line_number, line in enumerate(response_file, start=1):
            record = _parse_record(line, source, line_number)
            if not isinstance(record, dict):
                raise TypeError(
                    f"Expected a JSON object in {source} at line {line_number}"
                )
            try:
                flattened_tables = flatten.flatten_record(record)
            except ValueError as error:
                raise ValueError(
                    f"{error} in {source} at line {line_number}"
                ) from error
            for table, rows in flattened_tables.items():
                if table not in rows_by_table:
                    raise ValueError(
                        f"Unknown output table {table!r} at line {line_number}"
                    )
                rows_by_table[table].extend(rows)
    return rows_by_table


def _write_frames(
    connection: duckdb.DuckDBPyConnection,
    frames: dict[str, pl.DataFrame],
) -> None:
    for table, frame in frames.items():
        frame_name = f"{table}_frame"
        connection.register(frame_name, frame)
        try:
            connection.execute(
                f"CREATE OR REPLACE TABLE {table} AS SELECT * FROM {frame_name}"
            )
        finally:
            connection.unregister(frame_name)


def _response_file(input_path: str | Path) -> Path:
    path = Path(input_path)
    if path.is_dir():
        path /= RESPONSE_FILENAME
    if path.suffix.lower() != ".jsonl":
        raise ValueError(f"Expected a '.jsonl' response file: {path}")
    if not path.is_file():
        raise FileNotFoundError(f"gnomAD response file not found: {path}")
    return path


def _parse_record(line: str, source: Path, line_number: int) -> Any:
    try:
        return json.loads(line)
    except json.JSONDecodeError as error:
        raise ValueError(f"Invalid JSON in {source} at line {line_number}") from error
