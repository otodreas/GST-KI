from pathlib import Path

import pytest

from otodreas_gst_ki.gnomad.config import ConfigError, GnomadConfig, load_gnomad_config

FIXTURE_DIR = Path(__file__).parents[2] / "data" / "gnomad"


def test_loads_typed_gene_config():
    config = load_gnomad_config(FIXTURE_DIR / "fetch_gnomad_test.jsonc")
    assert isinstance(config, GnomadConfig)
    assert config.genes["ENSG00000184673"].gene_symbol == "GSTT1"
    assert config.genes["ENSG00000184674"].gnomad_dataset == "gnomad_r2_1"
    assert config.genes["ENSG00000184674"].gnomad_sv_dataset == "gnomad_sv_r2_1"
    assert config.genes["ENSG00000184674"].reference_genome == "GRCh37"
    assert config.genes["ENSG00000184674"].short_tandem_repeat_dataset == "gnomad_r3"
    assert not config.genes["ENSG00000184674"].include_short_tandem_repeats


def test_bad_config():
    with pytest.raises(ConfigError):
        load_gnomad_config(FIXTURE_DIR / "fetch_gnomad_test_bad.jsonc")
