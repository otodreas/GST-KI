import polars as pl


def filter_variants(df: pl.DataFrame) -> pl.DataFrame:
    """Select observed SNVs for a Padilla-inspired missense/synonymous comparison.

    This supports the GST analysis in ``global_gst_variability.ipynb``, inspired
    by the expected-versus-observed missense-to-synonymous comparison in Fig. 1E
    of Gonzalez-Padilla et al. (2024), *Population-scale variability of the human
    UDP-glycosyltransferase gene family*
    (https://doi.org/10.1016/j.jgg.2024.06.018). It is not an exact reproduction:
    the notebook estimates observed counts from gnomAD variant-level records,
    retaining missense or synonymous consequences on the canonical transcript
    with joint allele frequency below 0.1. It does not calculate expected counts,
    and omits the browser depth filter because it is unavailable in the source
    CSVs.

    Parameters
    ----------
    df : pl.DataFrame
        SNV frame joined with gene metadata to provide ``canonical_transcript_id``.
        Must contain ``consequence``, ``transcript_id``, and either ``af_joint`` or
        both ``joint__ac`` and ``joint__an``.

    Returns
    -------
    pl.DataFrame
        Rows meeting the consequence, transcript, and frequency criteria.
    """
    if "af_joint" in df.columns:
        af_joint = pl.col("af_joint")
    else:
        af_joint = (
            pl.when(pl.col("joint__an") > 0)
            .then(pl.col("joint__ac") / pl.col("joint__an"))
            .otherwise(None)
        )

    return df.filter(
        pl.col("consequence").str.contains_any(
            ["missense_variant", "synonymous_variant"]
        ),
        pl.col("transcript_id") == pl.col("canonical_transcript_id"),
        af_joint < 0.1,
    )
