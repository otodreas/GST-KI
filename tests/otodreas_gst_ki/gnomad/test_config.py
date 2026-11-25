from otodreas_gst_ki.gnomad.config import GNOMAD_CONFIG, GnomadConfig


def test_loads_typed_gene_config():
    assert isinstance(GNOMAD_CONFIG, GnomadConfig)
    assert GNOMAD_CONFIG.genes["ENSG00000184674"].gene_symbol == "GSTT1"
    assert GNOMAD_CONFIG.genes["ENSG00000184674"].gnomad_dataset == "gnomad_r2_1"
    assert GNOMAD_CONFIG.genes["ENSG00000184674"].gnomad_sv_dataset == "gnomad_sv_r2_1"
    assert GNOMAD_CONFIG.genes["ENSG00000184674"].reference_genome == "GRCh37"
    assert GNOMAD_CONFIG.genes["ENSG00000148834"].gnomad_dataset == "gnomad_r4"
