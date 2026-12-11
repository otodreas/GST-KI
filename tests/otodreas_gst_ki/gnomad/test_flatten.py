import polars as pl

from otodreas_gst_ki.gnomad import flatten


def test_flatten_record_routes_each_operation(monkeypatch):
    monkeypatch.setattr(flatten, "_flatten_gene", lambda record: [{"gene": record}])
    monkeypatch.setattr(flatten, "_flatten_snvs", lambda record: [{"snv": record}])
    monkeypatch.setattr(flatten, "_flatten_svs", lambda record: [{"sv": record}])

    assert flatten.flatten_record({"operation": "Gene"}) == (
        "gene",
        [{"gene": {"operation": "Gene"}}],
    )
    assert flatten.flatten_record({"operation": "VariantsInGene"}) == (
        "snv",
        [{"snv": {"operation": "VariantsInGene"}}],
    )
    assert flatten.flatten_record({"operation": "StructuralVariantsInGene"}) == (
        "sv",
        [{"sv": {"operation": "StructuralVariantsInGene"}}],
    )


def test_create_dataframes_applies_schemas_to_empty_and_populated_tables(
    monkeypatch,
):
    schemas = {
        "gene": pl.Schema({"gene_id": pl.String}),
        "snv": pl.Schema({"variant_id": pl.String}),
        "sv": pl.Schema({"variant_id": pl.String}),
    }
    monkeypatch.setattr(flatten, "TABLE_SCHEMAS", schemas)

    frames = flatten.create_dataframes(
        {
            "gene": [{"gene_id": "G1"}],
            "snv": [],
            "sv": [],
        }
    )

    assert frames["gene"].schema == schemas["gene"]
    assert frames["gene"].get_column("gene_id").to_list() == ["G1"]
    assert frames["snv"].schema == schemas["snv"]
    assert frames["snv"].is_empty()
    assert frames["sv"].schema == schemas["sv"]
    assert frames["sv"].is_empty()
