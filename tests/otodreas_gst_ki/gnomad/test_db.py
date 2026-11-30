import duckdb
import polars as pl
import pytest

from otodreas_gst_ki.gnomad import db, load


def test_write_gnomad_database_sorts_tables_and_writes_metadata(tmp_path):
    gene_ids = ("ENSG00000184674", "ENSG00000134184")
    tables = load.GnomadTables(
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
        metadata=pl.DataFrame({"load_id": ["load-1"]}),
    )
    database_path = tmp_path / "nested" / "gnomad.duckdb"

    result = db.write_gnomad_database(database_path, tables)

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
        assert metadata == ("load-1",)


def test_write_gnomad_database_rejects_non_duckdb_path(tmp_path):
    database_path = tmp_path / "output.sqlite"
    tables = load.GnomadTables(
        genes=pl.DataFrame(schema={"gene_id": pl.String}),
        variants=pl.DataFrame(
            schema={"gene_id": pl.String, "pos": pl.Int32, "variant_id": pl.String}
        ),
        structural_variants=pl.DataFrame(
            schema={"gene_id": pl.String, "variant_id": pl.String}
        ),
        metadata=pl.DataFrame(schema={"load_id": pl.String}),
    )

    with pytest.raises(ValueError, match=r"\.duckdb"):
        db.write_gnomad_database(database_path, tables)

    assert not database_path.exists()
