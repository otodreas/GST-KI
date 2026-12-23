# %% CLI args tags=["active-py"]
# Ignore if running in Colab
import argparse

parser = argparse.ArgumentParser(
    description=(
        "Run the thesis pipeline. By default it uses the gnomAD data committed to the repo. Slow steps are opt in."
    )
)
parser.add_argument(
    "--fetch",
    action="store_true",
    help="fetch fresh data from the gnomAD API (slow)",
)

args = parser.parse_args()

# %% Logging
import os

from otodreas_gst_ki._logging import enable_logging

os.environ["OTODREAS_GST_KI_LOG_FILE"] = "logs/gst_ki.log"
enable_logging(stream=True)

# %% Load config
from otodreas_gst_ki.gnomad.config import load_gnomad_config

config = load_gnomad_config("config/fetch_gnomad.jsonc")

# %% Calculate expected fetch time
from otodreas_gst_ki.gnomad.fetch import DEFAULT_REQUEST_DELAY as delay
from otodreas_gst_ki.utils import estimate_api_fetch_time

estimated_api_fetch_time = estimate_api_fetch_time(config, delay)

# %% Fetch Jupyter notebook boolean input
FETCH = False


# %% Import data paths
from pathlib import Path

from otodreas_gst_ki.gnomad.fetch import DATA_DIR_NAME as fetch_dir

data_dir = Path() / "data"
fetch_path_cached = data_dir / fetch_dir / "latest"

# %%
from otodreas_gst_ki.gnomad.fetch import fetch_genes

source_path = fetch_path_cached

if FETCH or args.fetch:
    source_path, _ = fetch_genes(config, output_dir=data_dir)

# %% Tabularize data and write to parquet
from otodreas_gst_ki.gnomad.extract import extract_gnomad_responses

parquet_path, _ = extract_gnomad_responses(
    source_path,
    data_dir,
)

# %% Load lazyframes from parquet
import polars as pl

gene_data = pl.scan_parquet(parquet_path / "gene.parquet")
snv_data = pl.scan_parquet(parquet_path / "snv.parquet")
clinvar_data = pl.scan_parquet(parquet_path / "clinvar.parquet")
sv_data = pl.scan_parquet(parquet_path / "sv.parquet")
