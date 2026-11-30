import logging
from pathlib import Path

import duckdb

from otodreas_gst_ki.gnomad.load import GnomadTables

logger = logging.getLogger(__name__)


def write_gnomad_database(
    database_path: str | Path,
    tables: GnomadTables,
) -> Path:
    path = Path(database_path)
    if path.suffix.lower() != ".duckdb":
        raise ValueError(f"DuckDB database path must have a '.duckdb' suffix: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)

    with duckdb.connect(str(path)) as connection:
        connection.register("genes_df", tables.genes)
        connection.execute(
            "CREATE OR REPLACE TABLE genes AS SELECT * FROM genes_df ORDER BY gene_id"
        )
        connection.execute("CREATE UNIQUE INDEX genes_gene_id_key ON genes (gene_id)")
        connection.register("variants_df", tables.variants)
        connection.execute(
            "CREATE OR REPLACE TABLE variants AS "
            "SELECT * FROM variants_df ORDER BY gene_id, pos, variant_id"
        )
        connection.register("structural_variants_df", tables.structural_variants)
        connection.execute(
            "CREATE OR REPLACE TABLE structural_variants AS "
            "SELECT * FROM structural_variants_df ORDER BY gene_id, variant_id"
        )
        connection.register("metadata_df", tables.metadata)
        connection.execute(
            "CREATE OR REPLACE TABLE metadata AS SELECT * FROM metadata_df"
        )

    logger.info(
        "Wrote %d genes, %d SNVs, and %d structural variants into %s",
        tables.genes.height,
        tables.variants.height,
        tables.structural_variants.height,
        path,
    )
    return path
