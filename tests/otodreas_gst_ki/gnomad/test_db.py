import json

import duckdb
import polars as pl

from otodreas_gst_ki.gnomad import config as gnomad_config
from otodreas_gst_ki.gnomad import db, fetch


def test_build_gnomad_database_sorts_tables_and_writes_metadata(monkeypatch, tmp_path):
    gene_ids = ("ENSG00000184674", "ENSG00000134184")
    config = gnomad_config.GnomadConfig(
        genes={
            gene_id: gnomad_config.GNOMAD_CONFIG.genes[gene_id] for gene_id in gene_ids
        }
    )
    tables = fetch.GnomadTables(
        genes=pl.DataFrame(
            {
                "gene_id": list(gene_ids),
                "gene_symbol": ["GSTT1", "GSTM1"],
            }
        ),
        variants=pl.DataFrame(
            {
                "gene_id": list(gene_ids),
                "pos": [20, 10],
                "variant_id": ["2-20-A-G", "1-10-A-G"],
            }
        ),
        structural_variants=pl.DataFrame(
            {
                "gene_id": list(gene_ids),
                "variant_id": ["SV2", "SV1"],
            }
        ),
    )

    def fake_fetch_genes(given_config, *, api_url, request_delay):
        assert given_config is config
        assert api_url == "https://example.test/api"
        assert request_delay == 0
        return tables

    monkeypatch.setattr(db.fetch, "fetch_genes", fake_fetch_genes)
    database_path = tmp_path / "nested" / "gnomad.duckdb"

    result = db.build_gnomad_database(
        database_path,
        config,
        api_url="https://example.test/api",
        request_delay=0,
    )

    assert result == database_path
    with duckdb.connect(str(database_path), read_only=True) as connection:
        assert connection.execute("SHOW TABLES").fetchall() == [
            ("genes",),
            ("metadata",),
            ("structural_variants",),
            ("variants",),
        ]
        assert connection.execute(
            "SELECT gene_id FROM genes ORDER BY rowid"
        ).fetchall() == [("ENSG00000134184",), ("ENSG00000184674",)]
        assert connection.execute(
            "SELECT gene_id, pos FROM variants ORDER BY rowid"
        ).fetchall() == [
            ("ENSG00000134184", 10),
            ("ENSG00000184674", 20),
        ]
        assert connection.execute(
            "SELECT gene_id FROM structural_variants ORDER BY rowid"
        ).fetchall() == [("ENSG00000134184",), ("ENSG00000184674",)]
        metadata = connection.execute("SELECT * FROM metadata").fetchone()
        assert metadata is not None
        assert len(connection.execute("SELECT * FROM metadata").fetchall()) == 1
        assert metadata[1] == "https://example.test/api"
        assert json.loads(metadata[2]) == list(gene_ids)
        assert metadata[3:] == (2, 2, 2)
