import json
from importlib.resources import files

import duckdb
import polars as pl
import pytest

from otodreas_gst_ki.gnomad import db, load


def _write_bundle(tmp_path, responses):
    tmp_path.mkdir(parents=True)
    query = (
        "query Gene($geneId: String!, $referenceGenome: ReferenceGenomeId!) { "
        "gene(gene_id: $geneId, reference_genome: $referenceGenome) { gene_id "
        "symbol gnomad_constraint { exp_mis obs_mis } } }\n"
        "query SNV($geneId: String!, $datasetId: DatasetId!, "
        "$referenceGenome: ReferenceGenomeId!) { gene(gene_id: $geneId, "
        "reference_genome: $referenceGenome) { variants(dataset: $datasetId) { "
        "variant_id pos consequence exome { ac filters } rsids } } }\n"
        "query SV($geneId: String!, $datasetId: StructuralVariantDatasetId!, "
        "$referenceGenome: ReferenceGenomeId!) { gene(gene_id: $geneId, "
        "reference_genome: $referenceGenome) { structural_variants(dataset: "
        "$datasetId) { variant_id consequence filters } } }\n"
    )
    (tmp_path / "queries.graphql").write_text(query, encoding="utf-8")
    schema_path = tmp_path / "schema.graphql"
    schema_path.write_bytes(
        files("otodreas_gst_ki.gnomad")
        .joinpath("gnomad_api/schema.graphql")
        .read_bytes()
    )
    for gene_id, operation, response in responses:
        filename = f"{gene_id}_{operation}.json"
        (tmp_path / filename).write_text(
            json.dumps(response),
            encoding="utf-8",
        )
    return tmp_path


def _response(gene):
    return {"gene": gene}


def test_load_gnomad_responses_flattens_and_writes_provenance(tmp_path):
    gene_id = "ENSG00000065621"
    input_dir = _write_bundle(
        tmp_path / "responses",
        [
            (
                gene_id,
                "Gene",
                _response(
                    {
                        "gene_id": gene_id,
                        "symbol": "GSTO2",
                        "gnomad_constraint": {"exp_mis": 297.8, "obs_mis": 298},
                    }
                ),
            ),
            (
                gene_id,
                "SNV",
                _response(
                    {
                        "variants": [
                            {
                                "variant_id": "10-1-A-G",
                                "pos": 1,
                                "consequence": "missense_variant",
                                "exome": {"ac": 1, "filters": []},
                                "rsids": ["rs123"],
                            },
                            {
                                "variant_id": "10-2-C-T",
                                "pos": 2,
                                "consequence": None,
                                "exome": None,
                                "rsids": [],
                            },
                        ]
                    }
                ),
            ),
            (
                gene_id,
                "SV",
                _response(
                    {
                        "structural_variants": [
                            {
                                "variant_id": "DEL_chr10_1",
                                "consequence": "lof",
                                "filters": ["UNRESOLVED"],
                            }
                        ]
                    }
                ),
            ),
        ],
    )
    database_path = tmp_path / "output" / "gnomad.duckdb"

    tables = load.load_gnomad_responses(input_dir)
    assert tables.genes.height == 1
    assert tables.variants.height == 2
    assert tables.structural_variants.height == 1
    assert tables.metadata.height == 1
    result = db.write_gnomad_database(database_path, tables)

    assert result == database_path
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute("SHOW TABLES").fetchall() == [
            ("genes",),
            ("metadata",),
            ("structural_variants",),
            ("variants",),
        ]
        gene = connection.execute(
            "SELECT gene_id, gene_symbol, gnomad_constraint__exp_mis FROM genes"
        ).fetchone()
        assert gene == (gene_id, "GSTO2", 297.8)
        variants = connection.execute(
            "SELECT gene_id, gene_symbol, exome__ac, rsids, consequence, "
            "af_joint, exonic "
            "FROM variants ORDER BY pos"
        ).fetchall()
        assert variants == [
            (gene_id, "GSTO2", 1, ["rs123"], "missense_variant", None, True),
            (gene_id, "GSTO2", None, [], None, None, True),
        ]
        structural_variant = connection.execute(
            "SELECT gene_id, gene_symbol, filters FROM structural_variants"
        ).fetchone()
        assert structural_variant == (gene_id, "GSTO2", ["UNRESOLVED"])
        metadata = connection.execute(
            "SELECT gene_row_count, variant_row_count, "
            "structural_variant_row_count, query_sha256, graphql_schema_sha256, "
            "input_files_json, input_files_sha256_json FROM metadata"
        ).fetchone()
        assert metadata[:3] == (1, 2, 1)
        assert len(metadata[3]) == 64
        assert len(metadata[4]) == 64
        input_files = json.loads(metadata[5])
        input_hashes = json.loads(metadata[6])
        assert {
            "queries.graphql",
            "schema.graphql",
            "ENSG00000065621_Gene.json",
            "ENSG00000065621_SNV.json",
            "ENSG00000065621_SV.json",
        } == set(input_files)
        assert set(input_files) == set(input_hashes)
        assert connection.execute(
            "SELECT column_name, data_type FROM information_schema.columns "
            "WHERE table_name = 'variants' AND column_name IN ('pos', 'rsids') "
            "ORDER BY column_name"
        ).fetchall() == [("pos", "INTEGER"), ("rsids", "VARCHAR[]")]


def test_add_variant_analysis_columns_derives_frequency_and_exonic_flag():
    variants = load._add_variant_analysis_columns(
        pl.DataFrame(
            {
                "consequence": [
                    "missense_variant",
                    "intron_variant",
                    None,
                    "synonymous_variant",
                ],
                "joint__ac": [1, None, None, 0],
                "joint__an": [10, None, None, 0],
                "exome__ac": [1, 2, None, 0],
                "exome__an": [5, 20, None, 0],
                "genome__ac": [1, 1, None, None],
                "genome__an": [5, 10, None, None],
            }
        )
    )

    assert variants.get_column("af_joint").to_list() == [0.1, 0.1, None, None]
    assert variants.get_column("exonic").to_list() == [True, False, True, True]


def test_load_gnomad_responses_rejects_mismatched_gene_id(tmp_path):
    gene_id = "ENSG00000065621"
    input_dir = _write_bundle(
        tmp_path / "responses",
        [
            (
                gene_id,
                "Gene",
                _response(
                    {
                        "gene_id": "ENSG00000000000",
                        "symbol": "GSTO2",
                        "gnomad_constraint": None,
                    }
                ),
            )
        ],
    )

    with pytest.raises(ValueError, match="does not match its filename"):
        load.load_gnomad_responses(input_dir)


def test_load_gnomad_responses_rejects_graphql_errors(tmp_path):
    gene_id = "ENSG00000065621"
    input_dir = _write_bundle(
        tmp_path / "responses",
        [
            (
                gene_id,
                "Gene",
                {
                    "gene": None,
                    "errors": [{"message": "Unable to resolve gene"}],
                },
            )
        ],
    )

    with pytest.raises(ValueError, match="contains errors"):
        load.load_gnomad_responses(input_dir)


def test_load_gnomad_responses_rejects_legacy_manifest(tmp_path):
    input_dir = _write_bundle(tmp_path / "responses", [])
    (input_dir / "manifest.json").write_text("{}", encoding="utf-8")

    with pytest.raises(ValueError, match="Unrecognized gnomAD response filename"):
        load.load_gnomad_responses(input_dir)


def test_load_gnomad_responses_derives_operation_names_from_query_file(tmp_path):
    gene_id = "ENSG00000065621"
    input_dir = _write_bundle(
        tmp_path / "responses",
        [
            (
                gene_id,
                "GeneData",
                _response(
                    {
                        "gene_id": gene_id,
                        "symbol": "GSTO2",
                        "gnomad_constraint": None,
                    }
                ),
            ),
            (
                gene_id,
                "SmallVariants",
                _response(
                    {
                        "variants": [
                            {
                                "variant_id": "10-1-A-G",
                                "pos": 1,
                                "consequence": None,
                                "exome": None,
                                "rsids": [],
                            }
                        ]
                    }
                ),
            ),
        ],
    )
    query_path = input_dir / "queries.graphql"
    query = query_path.read_text(encoding="utf-8")
    query = query.replace("query Gene(", "query GeneData(")
    query = query.replace("query SNV(", "query SmallVariants(")
    query = query.replace("query SV(", "query StructuralVariants(")
    query_path.write_text(query, encoding="utf-8")
    database_path = tmp_path / "output" / "gnomad.duckdb"
    tables = load.load_gnomad_responses(input_dir)
    db.write_gnomad_database(database_path, tables)

    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute("SELECT count(*) FROM variants").fetchone() == (1,)
