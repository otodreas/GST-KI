"""Shared filesystem utilities for the GST-KI package."""

import logging
from datetime import datetime
from pathlib import Path
from uuid import uuid4

logger = logging.getLogger(__name__)

TIMESTAMP_FORMAT = "%Y_%m_%d_%H_%M_%S_%f"


def _ensure_latest_symlink_available(output_parent: Path) -> None:
    latest_path = output_parent / "latest"
    if latest_path.exists() and not latest_path.is_symlink():
        raise FileExistsError(
            f"Cannot update latest symlink because {latest_path} already exists"
        )


def create_timestamped_directory(output_parent: Path, timestamp: datetime) -> Path:
    output_path = output_parent / timestamp.strftime(TIMESTAMP_FORMAT)
    output_path.mkdir()
    return output_path


def update_latest_symlink(output_parent: Path, target_path: Path) -> Path:
    _ensure_latest_symlink_available(output_parent)
    latest_path = output_parent / "latest"
    temporary_latest_path = output_parent / f".latest-{uuid4().hex}"
    try:
        temporary_latest_path.symlink_to(
            target_path.name,
            target_is_directory=True,
        )
        temporary_latest_path.replace(latest_path)
    finally:
        temporary_latest_path.unlink(missing_ok=True)

    logger.info("Updated latest output symlink: %s -> %s", latest_path, target_path)
    return latest_path
