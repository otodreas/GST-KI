from pathlib import Path

import polars as pl
import pytest
from graphql import get_operation_ast, print_ast, validate

from otodreas_gst_ki.gnomad import config, fetch


def _config_for_genes(
    genes: dict[str, config.GnomadGeneConfig],
) -> config.GnomadConfig:
    return config.GnomadConfig(
        genes=genes,
        config_file_path=Path(__file__),
    )


def _two_gene_config() -> config.GnomadConfig:
    return _config_for_genes(
        {
            "ENSG00000184674": config.GnomadGeneConfig(
                gene_symbol="GSTT1",
                gnomad_dataset="gnomad_r2_1",
                gnomad_sv_dataset="gnomad_sv_r2_1",
                reference_genome="GRCh37",
            ),
            "ENSG00000134184": config.GnomadGeneConfig(
                gene_symbol="GSTM1",
                gnomad_dataset="gnomad_r4",
                gnomad_sv_dataset="gnomad_sv_r4",
                reference_genome="GRCh38",
            ),
        }
    )


def test_queries_are_loaded_from_graphql_resource():
    operations = {
        "Gene": fetch.GENE_QUERY,
        "SNV": fetch.VARIANT_QUERY,
        "SV": fetch.STRUCTURAL_VARIANT_QUERY,
    }

    for operation_name, query in operations.items():
        operation = get_operation_ast(fetch._QUERY_DOCUMENT.document, operation_name)
        assert operation is not None
        assert print_ast(query.document) == print_ast(operation)
    assert validate(fetch._GRAPHQL_SCHEMA, fetch._QUERY_DOCUMENT.document) == []


class FakeSession:
    def __init__(self):
        self.calls = []

    def __enter__(self):
        return self

    def __exit__(self, *_):
        return False

    def execute(self, query):
        variable_values = query.variable_values.copy()
        self.calls.append((query, variable_values))
        gene_id = variable_values["geneId"]
        is_gstt1 = gene_id == "ENSG00000184674"
        if query is fetch.GENE_QUERY:
            return {
                "gene": {
                    "gene_id": gene_id,
                    "symbol": "GSTT1" if is_gstt1 else "GSTM1",
                    "canonical_transcript_id": f"TRANSCRIPT{gene_id[-1]}",
                    "flags": [],
                    "gnomad_constraint": {
                        "exp_syn": 12.5,
                        "obs_syn": 9,
                        "exp_mis": 22.5,
                        "obs_mis": 18,
                    },
                }
            }
        if query is fetch.VARIANT_QUERY:
            filters = [] if is_gstt1 else ["AC0"]
            return {
                "gene": {
                    "variants": [
                        {
                            "variant_id": f"1-10-A-G-{gene_id[-1]}",
                            "pos": 10,
                            "rsids": ["rs1"],
                            "transcript_id": f"TRANSCRIPT{gene_id[-1]}",
                            "consequence": "missense_variant",
                            "hgvsc": "c.1A>G",
                            "hgvsp": "p.Lys1Arg",
                            "lof": None,
                            "flags": [],
                            "exome": {
                                "ac": 2,
                                "an": 100,
                                "af": 0.02,
                                "filters": filters,
                            },
                            "genome": None,
                            "joint": {"ac": 2, "an": 100, "filters": filters},
                        }
                    ]
                }
            }
        return {
            "gene": {
                "structural_variants": [
                    {
                        "variant_id": f"DEL_1_{gene_id[-1]}",
                        "consequence": "lof",
                        "filters": [] if is_gstt1 else ["UNRESOLVED"],
                    }
                ]
            }
        }


class FakeClient:
    def __init__(self, session):
        self.session = session

    def __enter__(self):
        return self.session

    def __exit__(self, *_):
        return False


def test_fetch_genes_fetches_configured_genes_and_aggregates_three_tables(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))

    tables = fetch.fetch_genes(
        _two_gene_config(),
        request_delay=0,
    )

    assert tables.genes.shape == (2, 8)
    assert tables.variants.shape == (2, 23)
    assert tables.structural_variants.shape == (2, 5)
    assert tables.genes.schema["obs_mis"] == pl.Int64
    assert tables.variants.get_column("af_exome").to_list() == [0.02, 0.02]
    assert tables.variants.get_column("af_genome").to_list() == [None, None]
    assert tables.variants.get_column("filters_exome").to_list() == [[], ["AC0"]]
    assert tables.variants.get_column("filters_genome").to_list() == [None, None]
    assert tables.structural_variants.get_column("gene_id").to_list() == [
        "ENSG00000184674",
        "ENSG00000134184",
    ]
    assert tables.genes.get_column("gene_symbol").to_list() == ["GSTT1", "GSTM1"]
    assert tables.structural_variants.get_column("filters").to_list() == [
        [],
        ["UNRESOLVED"],
    ]
    assert len(session.calls) == 6
    assert session.calls[0][1]["referenceGenome"] == "GRCh37"
    assert session.calls[1][1]["datasetId"] == "gnomad_r2_1"
    assert session.calls[1][1]["referenceGenome"] == "GRCh37"
    assert session.calls[2][1]["structuralVariantDatasetId"] == "gnomad_sv_r2_1"
    assert session.calls[3][1]["referenceGenome"] == "GRCh38"
    assert session.calls[4][1]["datasetId"] == "gnomad_r4"
    assert session.calls[5][1]["structuralVariantDatasetId"] == "gnomad_sv_r4"


def test_fetch_genes_returns_typed_empty_tables_without_creating_client(monkeypatch):
    def fail_if_called(*_):
        pytest.fail("No client should be created for an empty config")

    monkeypatch.setattr(fetch, "make_client", fail_if_called)

    tables = fetch.fetch_genes(_two_gene_config(), gene_ids=(), request_delay=0)

    assert tables.genes.is_empty()
    assert tables.variants.is_empty()
    assert tables.structural_variants.is_empty()
    assert tables.genes.schema == fetch._GENE_SCHEMA
    assert tables.variants.schema == fetch._VARIANT_SCHEMA
    assert tables.structural_variants.schema == fetch._STRUCTURAL_VARIANT_SCHEMA


def test_fetch_genes_uses_api_symbol_when_config_symbol_is_omitted(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_config = config.GnomadGeneConfig(
        gnomad_dataset="gnomad_r2_1",
        reference_genome="GRCh37",
    )

    tables = fetch.fetch_genes(
        _config_for_genes({"ENSG00000184674": gene_config}),
        request_delay=0,
    )

    assert tables.genes.get_column("gene_symbol").to_list() == ["GSTT1"]
    assert tables.variants.get_column("gene_symbol").to_list() == ["GSTT1"]
    assert tables.structural_variants.is_empty()
    assert len(session.calls) == 2


def test_fetch_genes_rejects_configured_symbol_mismatch(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))
    gene_config = config.GnomadGeneConfig(
        gene_symbol="NOT_GSTT1",
        gnomad_dataset="gnomad_r2_1",
        gnomad_sv_dataset="gnomad_sv_r2_1",
        reference_genome="GRCh37",
    )

    with pytest.raises(ValueError, match="does not match gnomAD symbol"):
        fetch.fetch_genes(
            _config_for_genes({"ENSG00000184674": gene_config}),
            request_delay=0,
        )


def test_fetch_genes_rejects_missing_gene(monkeypatch):
    class MissingGeneSession(FakeSession):
        def execute(self, query):
            if query is fetch.GENE_QUERY:
                return {"gene": None}
            return super().execute(query)

    session = MissingGeneSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))

    with pytest.raises(ValueError, match="no gene"):
        fetch.fetch_genes(
            _two_gene_config(),
            gene_ids=("ENSG00000184674",),
            request_delay=0,
        )
