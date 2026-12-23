"""Extract flattened gnomAD tables from JSONL into dated Parquet files."""

import json
import logging
from datetime import datetime
from pathlib import Path
from typing import Any
from uuid import uuid4

from otodreas_gst_ki.gnomad import flatten

logger = logging.getLogger(__name__)

RESPONSE_FILENAME = "responses.jsonl"


def extract_gnomad_responses(
    input_path: str | Path,
    output_dir: str | Path,
) -> Path:
    source = _response_file(input_path)
    rows_by_table = _load_jsonl(source)
    flatten.add_gene_metadata(rows_by_table)
    frames = flatten.create_dataframes(rows_by_table)

    output_parent = Path(output_dir)
    output_parent.mkdir(parents=True, exist_ok=True)
    conversion_name = datetime.now().strftime("%Y_%m_%d_%H_%M_%S_%f")
    conversion_path = output_parent / conversion_name
    conversion_path.mkdir()

    for table, frame in frames.items():
        frame.write_parquet(conversion_path / f"{table}.parquet")

    manifest = {
        "source_jsonl": str(source.resolve()),
        "tables": {table: frame.height for table, frame in frames.items()},
    }
    (conversion_path / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n",
        encoding="utf-8",
    )
    _update_latest(output_parent, conversion_path)

    logger.info(
        "Extracted gnomAD Parquet files from %s into %s: "
        "genes=%d, snvs=%d, clinvar_variants=%d, svs=%d",
        source,
        conversion_path,
        frames["gene"].height,
        frames["snv"].height,
        frames["clinvar"].height,
        frames["sv"].height,
    )
    return conversion_path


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


def _update_latest(output_parent: Path, conversion_path: Path) -> None:
    latest_path = output_parent / "latest"
    if latest_path.exists() and not latest_path.is_symlink():
        raise FileExistsError(
            f"Cannot update latest symlink because {latest_path} already exists"
        )

    temporary_latest_path = output_parent / f".latest-{uuid4().hex}"
    try:
        temporary_latest_path.symlink_to(
            conversion_path.name,
            target_is_directory=True,
        )
        temporary_latest_path.replace(latest_path)
    finally:
        temporary_latest_path.unlink(missing_ok=True)
