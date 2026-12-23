# ---
# jupyter:
#   jupytext:
#     cell_metadata_filter: title,tags,-all
#     formats: ipynb,py:percent
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.8
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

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

FETCH = args.fetch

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

if FETCH:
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


# %%
snv_data = snv_data.sort(["gene_symbol", "variant_id"])
sv_data = sv_data.sort(["gene_symbol", "variant_id"])

snv_data.head(), sv_data.head()


# %%
from otodreas_gst_ki.gnomad import filter as gnomad_filter

plot_variants = gnomad_filter.filter_snv_variants(snv_data.collect())
plot_svs = gnomad_filter.filter_structural_variants(sv_data.collect())

plot_variants.head(), plot_svs.head()

# %%
df_metadata = (
    gene_data.collect()
    .select(
        "gene_id",
        pl.col("gene_symbol").alias("gene"),
        pl.col("gnomad_constraint__exp_mis").alias("exp_mis"),
        pl.col("gnomad_constraint__exp_syn").alias("exp_syn"),
        pl.col("gnomad_constraint__obs_mis").alias("obs_mis"),
        pl.col("gnomad_constraint__obs_syn").alias("obs_syn"),
        pl.col("flags").alias("gene_flags"),
        "gnomad_constraint__flags",
    )
    .sort("gene")
)

gene_warnings = (
    gene_data.collect()
    .filter(
        (pl.col("flags").list.len().fill_null(0) > 0)
        | (pl.col("gnomad_constraint__flags").list.len().fill_null(0) > 0)
    )
    .select(
        pl.col("gene_symbol").alias("gene"),
        pl.col("flags").alias("gene_flags"),
        "gnomad_constraint__flags",
    )
    .sort("gene")
)

gene_warnings


# %%
df_metadata

# %% [markdown]
# ## Variant QC and plotting data
#
# The latest Parquet tables are complete source tables. The flattened SNV table already includes gene symbol, canonical transcript, joint allele frequency, exonic status, and ClinVar membership; the SV and ClinVar tables also include gene symbol. The browser filters are then applied in Polars for the SNV and SV plotting frames.
#

# %% [markdown]
# ## Figures
#
# The plots below follow the source notebook's layout. Unlike its broad CSV-based variant summaries, these SNV figures use the default gnomAD browser-filtered data. The observed-count comparison is documented separately in [`obs_snv_counts.ipynb`](../artefacts/obs_snv_counts/obs_snv_counts.ipynb).

# %%
import polars as pl

from otodreas_gst_ki.plot.fig1 import (
    make_figure,
    panel_exonic_consequence_breakdown,
    panel_exonic_variant_maf,
    panel_missense_synonymous_ratio,
    panel_other_consequence_breakdown,
    panel_variant_annotations_by_gene,
    panel_variant_class_breakdown,
    panel_variant_counts_by_gene,
)

df_1b = (
    plot_variants.group_by(["gene_symbol", pl.col("exonic").alias("Exonic")])
    .len()
    .rename({"len": "Number of variants"})
    .sort(by="gene_symbol")
)

label_map = {
    "missense_variant": "Missense",
    "synonymous_variant": "Synonymous",
    "frameshift_variant": "Frameshift",
    "stop_gained": "Stop gained",
}

df_1c = (
    plot_variants.with_columns(
        pl.col("consequence")
        .replace_strict(label_map, default="Other")
        .alias("consequence")
    )
    .group_by(["gene_symbol", "consequence"])
    .len()
    .rename({"len": "Number of variants", "consequence": "Variant annotation"})
)

# %%
from matplotlib import pyplot as plt

fig_variant_counts, ax_variant_counts = plt.subplots()
panel_variant_counts_by_gene(df_1b, ax_variant_counts)
plt.show()

fig_variant_annotations, ax_variant_annotations = plt.subplots()
panel_variant_annotations_by_gene(df_1c, ax_variant_annotations)
plt.show()

# %% [markdown]
# ### Fig 1D
#
# As in the source notebook, this plot uses exonic variants on canonical transcripts. It uses the default browser-filtered set here and excludes variants whose joint allele frequency is unavailable.

# %%
df_1d = (
    plot_variants.filter(
        pl.col("exonic")
        & (pl.col("transcript_id") == pl.col("canonical_transcript_id"))
        & pl.col("af_joint").is_not_null()
    )
    .select("af_joint")
    .rename({"af_joint": "MAF of exonic variants"})
)


def get_bin_pct(
    bounds: tuple[float, float],
    df: pl.DataFrame = df_1d,
    var: str = "MAF of exonic variants",
) -> float:
    lo, hi = bounds
    n = df.filter((pl.col(var) > lo) & (pl.col(var) <= hi)).height
    return 100 * n / df.height


bins = {
    "Singleton (<= 1e-5)": (0, 1e-5),
    "Very rare (1e-5 - 1e-3)": (1e-5, 1e-3),
    "Rare (1e-3 - 1e-2)": (1e-3, 1e-2),
    "Common (> 1e-2)": (1e-2, 1),
}

print(f"Percent of {len(df_1d)} exonic variants in canonical transcripts whose MAF is:")
for label, b in bins.items():
    print(f"  {label}: {get_bin_pct(b):.1f}%")

# %%
from matplotlib import pyplot as plt

fig_maf, ax_maf = plt.subplots()
panel_exonic_variant_maf(df_1d, ax_maf)
plt.show()

# %% [markdown]
# ### SNV and SV breakdown
#
# This breakdown uses the default browser-filtered SNV/indel and structural-variant frames. SVs are counted once per unique reference-genome and variant-ID pair, avoiding duplicate counts when an SV overlaps multiple genes.

# %%
# x: expected missense/synonymous
# y: observed missense/synonymous

df_metadata = df_metadata.with_columns(
    (pl.col("exp_mis") / pl.col("exp_syn")).alias("exp_missyn"),
    (pl.col("obs_mis") / pl.col("obs_syn")).alias("obs_missyn"),
)

# %%
df_ratio_metadata = df_metadata.filter(
    pl.col("exp_missyn").is_not_null()
    & pl.col("obs_missyn").is_not_null()
    & (pl.col("gene_flags") == [])
)

# %%
from matplotlib import pyplot as plt

fig_variant_class, ax_variant_class = plt.subplots()
panel_variant_class_breakdown(plot_variants, plot_svs, ax_variant_class)
plt.show()

fig_exonic_consequences, ax_exonic_consequences = plt.subplots()
panel_exonic_consequence_breakdown(plot_variants, ax_exonic_consequences)
plt.show()

fig_other_consequences, ax_other_consequences = plt.subplots()
panel_other_consequence_breakdown(plot_variants, ax_other_consequences)
plt.show()

fig_missense_synonymous_ratio, ax_missense_synonymous_ratio = plt.subplots()
panel_missense_synonymous_ratio(df_ratio_metadata, ax_missense_synonymous_ratio)
plt.show()

# %% [markdown]
# ## Key gnomAD takeaways
#
# - There are a similar number of exonic and intronic variants across the variants, unlike UGT
# - Missense variants appear the most frequently across genes, followed by synonymous variants. The same pattern was observed by Gonzalez-Padilla
# - MAF of exonic variants follows a similar distribution as it did for UGT, with similar number of variants in each bin (the same bins as Gonzalez-Padilla used)
# - Observed missense & synonymous SNV counts from the constraint table in the gnomAD browser are nearly reproducible from the variant-level data presented in the browser
# - There is a positive relationship between expected missense/synonymous ratio and observed missense/synonymous ratio for GST genes. The same was true for UGT
#     - There is not any clear clustering of gene families in the expected and observed missense/synonymous ratios as there was for UGT1 vs UGT2 in Gonzalez-Padilla
#
# # Global landscape of GST variants in ClinVar
#
# ## Number of ClinVar variants across GST genes

# %%
import polars as pl
from matplotlib import pyplot as plt

from otodreas_gst_ki.plot.fig1 import panel_clinvar_variants_by_gene

clinvar_plot_counts = (
    clinvar_data.collect()
    .group_by("gene_symbol")
    .agg(
        pl.len().alias("total"),
        pl.col("in_gnomad").sum().alias("in_gnomad"),
    )
)

fig_clinvar, ax_clinvar = plt.subplots(figsize=(12, 6))
panel_clinvar_variants_by_gene(clinvar_plot_counts, ax_clinvar)
plt.tight_layout()
plt.show()

# %%
fig1 = make_figure(
    df_1b,
    df_1c,
    df_1d,
    plot_variants,
    plot_svs,
    df_ratio_metadata,
)

# %%
from pathlib import Path

figure_dir = Path("outputs")
figure_dir.mkdir(parents=True, exist_ok=True)
fig1.savefig(figure_dir / "fig1.pdf")
figure_dir / "fig1.pdf"
fig1

# %% [markdown]
# ## Clinical significance and evidence level across ClinVar variants

# %%
df = clinvar_data.collect().select("clinical_significance", "gold_stars")
clinvar_release = (
    clinvar_data.collect()
    .select("clinvar_release_date")
    .unique()
    .sort("clinvar_release_date")
)

print(
    f"ClinVar release used: {clinvar_release.get_column('clinvar_release_date').to_list()}"
)

top_n = 10

print(
    f"Top {top_n} clinical significance & gold stars combinations across {len(df)} GST ClinVar variants:"
)

print(
    df.group_by(["clinical_significance", "gold_stars"])
    .len()
    .sort(["len", "gold_stars", "clinical_significance"], descending=True)
    .head(top_n)
)


# %% [markdown]
# ## Key ClinVar takeaways
#
# - There are 10–40 ClinVar variants per GST gene in ClinVar. Most of those variants are also documented in gnomAD
#     - There are much fewer variants documented in ClinVar than gnomAD
# - The clinical significance of the majority of those variants is "uncertain significance" with 1 of 4 stars of evidence
#     - The landscape of clinical significance of GST variants is largely uncharted
