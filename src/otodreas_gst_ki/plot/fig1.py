"""Publication panels for figure 1."""

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import polars as pl
import seaborn as sns
from matplotlib.axes import Axes
from matplotlib.figure import Figure

logger = logging.getLogger(__name__)


def panel_variant_counts_by_gene(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("gene_symbol", "Exonic")
    sns.barplot(
        data=ordered.to_pandas(),
        x="gene_symbol",
        y="Number of variants",
        hue="Exonic",
        ax=ax,
    )
    ax.tick_params(axis="x", labelrotation=90)
    ax.legend(
        title="Exonic",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0,
    )
    return ax


def panel_variant_annotations_by_gene(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("gene_symbol", "Variant annotation")
    hue_order = ["Other", "Stop gained", "Frameshift", "Synonymous", "Missense"]
    sns.barplot(
        data=ordered.to_pandas(),
        x="gene_symbol",
        y="Number of variants",
        hue="Variant annotation",
        hue_order=hue_order,
        ax=ax,
    )
    ax.tick_params(axis="x", labelrotation=90)
    ax.legend(
        title="Variant annotation",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0,
    )
    return ax


def panel_exonic_variant_maf(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("MAF of exonic variants")
    sns.histplot(
        data=ordered.to_pandas(),
        x="MAF of exonic variants",
        cumulative=True,
        log_scale=True,
        element="step",
        fill=False,
        stat="percent",
        ax=ax,
    )
    ax.set_ylabel("Percentage of variants")
    return ax


def panel_variant_class_breakdown(
    variants: pl.DataFrame,
    structural_variants: pl.DataFrame,
    ax: Axes,
) -> Axes:
    variant_counts = (
        variants.group_by("exonic")
        .len()
        .select(
            pl.when(pl.col("exonic"))
            .then(pl.lit("Exonic SNVs/indels"))
            .otherwise(pl.lit("Intronic SNVs/indels"))
            .alias("Variant class"),
            pl.col("len").cast(pl.Int64).alias("Number of variants"),
        )
    )
    structural_variant_count = pl.DataFrame(
        {
            "Variant class": ["SVs"],
            "Number of variants": [
                structural_variants.unique(
                    subset=["reference_genome", "variant_id"]
                ).height
            ],
        },
        schema={"Variant class": pl.String, "Number of variants": pl.Int64},
    )
    ordered = pl.concat([variant_counts, structural_variant_count]).sort(
        "Variant class", "Number of variants"
    )
    pie = ax.pie(
        ordered.get_column("Number of variants"),
        labels=ordered.get_column("Variant class").to_list(),
    )
    ax.pie_label(pie, "{absval:d}", distance=0.4)
    ax.set_title("Exonic, intronic, and structural variants")
    return ax


def panel_exonic_consequence_breakdown(variants: pl.DataFrame, ax: Axes) -> Axes:
    top, rest = _consequence_counts(variants)
    labels = top.get_column("VEP Annotation").to_list() + ["Others"]
    sizes = top.get_column("len").to_list() + [rest.get_column("len").sum()]
    pie = ax.pie(
        sizes,
        labels=labels,
        explode=[0] * 5 + [0.15],
    )
    ax.pie_label(pie, "{absval:d}", distance=0.4)
    ax.set_title("VEP Annotation")
    return ax


def panel_other_consequence_breakdown(variants: pl.DataFrame, ax: Axes) -> Axes:
    _, rest = _consequence_counts(variants)
    ordered = rest.sort(["len", "VEP Annotation"], descending=[True, False])
    pie = ax.pie(
        ordered.get_column("len"),
        labels=ordered.get_column("VEP Annotation").to_list(),
    )
    ax.pie_label(pie, "{absval:d}", distance=0.4)
    ax.set_title("Others")
    return ax


def panel_missense_synonymous_ratio(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort("exp_missyn", "obs_missyn", "gene")
    sns.scatterplot(
        data=ordered.to_pandas(),
        x="exp_missyn",
        y="obs_missyn",
        hue="gene",
        ax=ax,
    )
    sns.regplot(
        data=ordered.to_pandas(),
        x="exp_missyn",
        y="obs_missyn",
        scatter=False,
        ax=ax,
    )
    ax.legend(
        title="Gene",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
        borderaxespad=0,
    )
    ax_range = (
        min(
            min(ordered.get_column("exp_missyn")),
            min(ordered.get_column("obs_missyn")),
        )
        - 0.05,
        max(
            max(ordered.get_column("exp_missyn")),
            max(ordered.get_column("obs_missyn")),
        )
        + 0.05,
    )
    ax.set_xbound(ax_range[0], ax_range[1])
    ax.set_ybound(ax_range[0], ax_range[1])
    ax.set_xlabel("Expected missense/synonymous ratio")
    ax.set_ylabel("Observed missense/synonymous ratio")
    ax.set_title(
        "Observed against expected missense and synonymous variant ratio\n"
        "indicates the mutational constraints of all human GST genes\n\n"
        "linear regression model fit with 95%CI shown"
    )
    return ax


def panel_clinvar_variants_by_gene(df: pl.DataFrame, ax: Axes) -> Axes:
    ordered = df.sort(
        ["total", "gene_symbol", "in_gnomad"],
        descending=[True, False, True],
    )
    ax.bar(
        ordered.get_column("gene_symbol").to_list(),
        ordered.get_column("total").to_list(),
        color="lightsteelblue",
        label="All ClinVar variants",
    )
    ax.bar(
        ordered.get_column("gene_symbol").to_list(),
        ordered.get_column("in_gnomad").to_list(),
        color="tab:orange",
        label="Also in gnomAD",
    )
    ax.set_xlabel("Gene")
    ax.set_ylabel("Number of ClinVar variants")
    ax.set_title("ClinVar variants per GST gene")
    ax.legend()
    ax.tick_params(axis="x", labelrotation=45)
    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")
    return ax


def make_figure(
    df_1b: pl.DataFrame,
    df_1c: pl.DataFrame,
    df_1d: pl.DataFrame,
    plot_variants: pl.DataFrame,
    plot_svs: pl.DataFrame,
    df_ratio_metadata: pl.DataFrame,
    out_dir: Path | None = None,
) -> Figure:
    fig = plt.figure(figsize=(20, 30))
    grid = fig.add_gridspec(5, 3)
    ax_variant_counts = fig.add_subplot(grid[0, :])
    ax_variant_annotations = fig.add_subplot(grid[1, :], sharex=ax_variant_counts)
    ax_exonic_variant_maf = fig.add_subplot(grid[2, :])
    ax_variant_class = fig.add_subplot(grid[3, 0])
    ax_exonic_consequences = fig.add_subplot(grid[3, 1])
    ax_other_consequences = fig.add_subplot(grid[3, 2])
    ax_missense_synonymous_ratio = fig.add_subplot(grid[4, :])
    panel_variant_counts_by_gene(df_1b, ax_variant_counts)
    panel_variant_annotations_by_gene(df_1c, ax_variant_annotations)
    panel_exonic_variant_maf(df_1d, ax_exonic_variant_maf)
    panel_variant_class_breakdown(plot_variants, plot_svs, ax_variant_class)
    panel_exonic_consequence_breakdown(plot_variants, ax_exonic_consequences)
    panel_other_consequence_breakdown(plot_variants, ax_other_consequences)
    panel_missense_synonymous_ratio(df_ratio_metadata, ax_missense_synonymous_ratio)
    logger.info("Created figure 1")
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        output_path = out_dir / "fig1.pdf"
        fig.savefig(output_path)
        logger.info("Saved figure 1 to %s", output_path)
    return fig


def _consequence_counts(
    variants: pl.DataFrame,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    n_top = 5
    counts = (
        variants.filter(pl.col("exonic"))
        .group_by("consequence")
        .len()
        .rename({"consequence": "VEP Annotation"})
        .sort(["len", "VEP Annotation"], descending=[True, False])
    )
    return counts.head(n_top), counts.slice(n_top)
