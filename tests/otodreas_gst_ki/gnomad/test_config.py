from otodreas_gst_ki.gnomad.config import GNOMAD_CONFIG, GnomadConfig


def test_loads_typed_gene_config():
    assert isinstance(GNOMAD_CONFIG, GnomadConfig)
    assert GNOMAD_CONFIG.genes["GSTT1"].gnomad_dataset == "gnomad_r2_1"
    assert GNOMAD_CONFIG.genes["GSTT1"].gnomad_sv_dataset == "gnomad_sv_r2_1"
    assert GNOMAD_CONFIG.genes["GSTT1"].reference_genome == "GRCh37"
    assert GNOMAD_CONFIG.genes["GSTO1"].gnomad_dataset == "gnomad_r4"
