"""Typed configuration for fetching data from the gnomAD API."""

from importlib.resources import files

import json5
from pydantic import BaseModel


class GnomadGeneConfig(BaseModel):
    gene_symbol: str
    gnomad_dataset: str
    gnomad_sv_dataset: str
    reference_genome: str


class GnomadConfig(BaseModel):
    genes: dict[str, GnomadGeneConfig]


def load_gnomad_config() -> GnomadConfig:
    """Load and validate the packaged gnomAD gene configuration."""
    config_data = json5.loads(
        files(__package__).joinpath("data/fetch_config.jsonc").read_text()
    )
    return GnomadConfig(genes=config_data)


GNOMAD_CONFIG = load_gnomad_config()
