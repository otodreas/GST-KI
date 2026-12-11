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
    database_path: str | Path,
) -> Path:
    source = _response_file(input_path)
    destination = Path(database_path)
    if destination.suffix.lower() != ".duckdb":
        raise ValueError(
            f"DuckDB database path must have a '.duckdb' suffix: {destination}"
        )

    rows_by_table = _load_jsonl(source)
    frames = flatten.create_dataframes(rows_by_table)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with duckdb.connect(str(destination)) as connection:
        _write_frames(connection, frames)

    logger.info(
        "Loaded gnomAD responses from %s into %s: genes=%d, snvs=%d, svs=%d",
        source,
        destination,
        len(rows_by_table["gene"]),
        len(rows_by_table["snv"]),
        len(rows_by_table["sv"]),
    )
    return destination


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
                table, rows = flatten.flatten_record(record)
            except ValueError as error:
                raise ValueError(
                    f"{error} in {source} at line {line_number}"
                ) from error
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
