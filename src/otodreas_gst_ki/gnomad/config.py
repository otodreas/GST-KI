"""Typed configuration for fetching data from the gnomAD API."""

import logging
import os
from pathlib import Path

import json5
from pydantic import BaseModel, ConfigDict, Field
from pydantic_core import ValidationError

from .._logging import enable_logging

logger = logging.getLogger(__name__)


class ConfigError(ValueError):
    """Raised when a gnomAD config file is invalid."""


class GnomadGeneConfig(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, str_strip_whitespace=True)

    gene_symbol: str | None = Field(default=None, min_length=1)
    gnomad_dataset: str = Field(min_length=1)
    gnomad_sv_dataset: str | None = Field(default=None, min_length=1)
    reference_genome: str = Field(min_length=1)
    short_tandem_repeat_dataset: str = Field(min_length=1)
    include_short_tandem_repeats: bool


class GnomadConfig(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)

    genes: dict[str, GnomadGeneConfig] = Field(min_length=1)
    config_file_path: Path


def load_gnomad_config(fp: Path | str) -> GnomadConfig:
    """
    Load and validate a JSON or JSONC gnomAD config file.

    Parameters
    ----------
    fp : Path, str
        Path to the config file. Relative paths are resolved from the current
        working directory.

    Returns
    -------
    GnomadConfig
        The validated configuration, including the resolved source path.

    Raises
    ------
    FileNotFoundError
        If the config file does not exist.
    ValueError
        If the file extension is not JSON or JSONC.
    ConfigError
        If the file contains invalid JSON5 or fails model validation.
    """
    fp = Path(fp)

    if log_file := os.environ.get("OTODREAS_GST_KI_LOG_FILE"):
        enable_logging(log_file=log_file)

    if not fp.is_file():
        raise FileNotFoundError(f"Config file not found at {fp!r}")

    if fp.suffix.lower() not in {".json", ".jsonc"}:
        raise ValueError(f"Config file must be 'json' or 'jsonc', not {fp.suffix!r}")

    fp = fp.resolve()
    logger.info("Loading gnomAD config from %s", fp)

    try:
        with fp.open(encoding="utf-8") as config_file:
            config_text = json5.load(config_file, allow_duplicate_keys=False)
    except ValueError as e:
        raise ConfigError(f"Invalid JSON5 in {fp}: {e}") from e

    try:
        config = GnomadConfig(genes=config_text, config_file_path=fp)
        logger.info(
            "Loaded gnomAD config with %d genes, "
            "%d with gene symbols and %d requesting an SV dataset",
            len(config.genes),
            sum(gene.gene_symbol is not None for gene in config.genes.values()),
            sum(gene.gnomad_sv_dataset is not None for gene in config.genes.values()),
        )
    except ValidationError as e:
        raise ConfigError(f"Invalid gnomAD config in {fp}: {e}") from e

    return config
