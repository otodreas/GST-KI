import otodreas_gst_ki.gnomad.fetch2 as f2

client = f2.init_client()
result = f2.query_gnomad(
    client,
    variables={
        "geneId": "ENSG00000134201",
        "referenceGenome": "GRCh38",
        "datasetId": "gnomad_r4",
        "structuralVariantDatasetId": "gnomad_sv_r4",
    },
)
