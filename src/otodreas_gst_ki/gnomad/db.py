import json
from datetime import UTC, datetime
from pathlib import Path

import duckdb
import polars as pl

from otodreas_gst_ki.gnomad import fetch
from otodreas_gst_ki.gnomad.config import GNOMAD_CONFIG, GnomadConfig


def build_gnomad_database(
    database_path: str | Path,
    config: GnomadConfig = GNOMAD_CONFIG,
    *,
    api_url: str = fetch.API_URL,
    request_delay: float = fetch.DEFAULT_REQUEST_DELAY,
) -> Path:
    tables = fetch.fetch_genes(config, api_url=api_url, request_delay=request_delay)
    path = Path(database_path)
    path.parent.mkdir(parents=True, exist_ok=True)

    metadata = pl.DataFrame(
        {
            "built_at_utc": [datetime.now(UTC)],
            "api_url": [api_url],
            "configured_gene_ids_json": [json.dumps(list(config.genes))],
            "gene_row_count": [tables.genes.height],
            "variant_row_count": [tables.variants.height],
            "structural_variant_row_count": [tables.structural_variants.height],
        }
    )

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
        connection.register("metadata_df", metadata)
        connection.execute(
            "CREATE OR REPLACE TABLE metadata AS SELECT * FROM metadata_df"
        )

    return path
