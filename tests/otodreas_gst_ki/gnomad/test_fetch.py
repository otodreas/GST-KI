import polars as pl
import pytest
from graphql import get_operation_ast, print_ast
from pydantic import ValidationError

from otodreas_gst_ki.gnomad import config, fetch


def test_queries_are_loaded_from_graphql_resource():
    operations = {
        "Gene": fetch.GENE_QUERY,
        "VariantsInGene": fetch.VARIANT_QUERY,
        "StructuralVariantsInGene": fetch.STRUCTURAL_VARIANT_QUERY,
    }

    for operation_name, query in operations.items():
        operation = get_operation_ast(fetch._QUERY_DOCUMENT.document, operation_name)
        assert operation is not None
        assert print_ast(query.document) == print_ast(operation)


def test_row_types_validate_fetched_fields_strictly():
    variant_row = {
        "gene_id": "ENSG00000184674",
        "gene_symbol": "GSTT1",
        "variant_id": "1-10-A-G",
        "pos": "10",
        "rsids": [],
        "transcript_id": "ENST00000248935",
        "consequence": "missense_variant",
        "hgvsc": "c.1A>G",
        "hgvsp": "p.Lys1Arg",
        "lof": None,
        "flags": [],
        "ac_exome": 1,
        "an_exome": 100,
        "af_exome": 0.01,
        "pass_exome": True,
        "ac_genome": 0,
        "an_genome": 0,
        "af_genome": None,
        "pass_genome": False,
        "ac_joint": 1,
        "an_joint": 100,
        "af_joint": 0.01,
        "pass_joint": True,
        "pass": True,
    }
    with pytest.raises(ValidationError):
        fetch._validate_row(fetch.VariantRow, variant_row)

    with pytest.raises(ValidationError):
        fetch._validate_row(
            fetch.StructuralVariantRow,
            {
                "gene_id": "ENSG00000184674",
                "gene_symbol": "GSTT1",
                "variant_id": "DEL_1",
                "consequence": "lof",
                "filters": [],
                "pass": True,
                "unexpected": "field",
            },
        )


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
                    "symbol": "API_SYMBOL",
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


def test_fetch_genes_resolves_ids_and_aggregates_three_tables(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))

    tables = fetch.fetch_genes(
        config.GNOMAD_CONFIG,
        gene_symbols=["GSTT1", "GSTM1"],
        request_delay=0,
    )

    assert tables.genes.shape == (2, 8)
    assert tables.variants.shape == (2, 24)
    assert tables.structural_variants.shape == (2, 6)
    assert tables.genes.schema["obs_mis"] == pl.Int64
    assert tables.variants.get_column("af_exome").to_list() == [0.02, 0.02]
    assert tables.variants.get_column("pass_genome").to_list() == [False, False]
    assert tables.variants.get_column("af_genome").to_list() == [None, None]
    assert tables.variants.get_column("pass").to_list() == [True, False]
    assert tables.structural_variants.get_column("gene_id").to_list() == [
        "ENSG00000184674",
        "ENSG00000134184",
    ]
    assert tables.genes.get_column("symbol").to_list() == ["GSTT1", "GSTM1"]
    assert tables.structural_variants.get_column("pass").to_list() == [True, False]
    assert len(session.calls) == 6
    assert session.calls[0][1]["referenceGenome"] == "GRCh37"
    assert session.calls[1][1]["datasetId"] == "gnomad_r2_1"
    assert session.calls[1][1]["referenceGenome"] == "GRCh37"
    assert session.calls[2][1]["datasetId"] == "gnomad_sv_r2_1"
    assert session.calls[3][1]["referenceGenome"] == "GRCh38"
    assert session.calls[4][1]["datasetId"] == "gnomad_r4"
    assert session.calls[5][1]["datasetId"] == "gnomad_sv_r4"


def test_fetch_genes_returns_typed_empty_tables_without_creating_client(monkeypatch):
    def fail_if_called(*_):
        pytest.fail("No client should be created for an empty gene list")

    monkeypatch.setattr(fetch, "make_client", fail_if_called)

    tables = fetch.fetch_genes(config.GnomadConfig(genes={}), request_delay=0)

    assert tables.genes.is_empty()
    assert tables.variants.is_empty()
    assert tables.structural_variants.is_empty()
    assert tables.genes.schema == fetch._polars_schema(fetch.GeneRow)
    assert tables.variants.schema == fetch._polars_schema(fetch.VariantRow)
    assert tables.structural_variants.schema == fetch._polars_schema(
        fetch.StructuralVariantRow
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
            config.GNOMAD_CONFIG,
            gene_symbols=["GSTT1"],
            request_delay=0,
        )


def test_fetch_genes_rejects_unconfigured_gene(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(fetch, "make_client", lambda api_url: FakeClient(session))

    with pytest.raises(ValueError, match="No Ensembl gene ID"):
        fetch.fetch_genes(
            config.GNOMAD_CONFIG, gene_symbols=["UNKNOWN"], request_delay=0
        )
