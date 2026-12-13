import polars as pl


def filter_variants(df: pl.DataFrame) -> pl.DataFrame:
    """Reproduce the notebook's gnomAD observed missense and synonymous SNV counts.

    Retain missense or synonymous consequences on the canonical transcript with
    joint allele frequency below 0.1. As noted in the notebook, depth filtering
    cannot be reproduced from the source CSVs and is not applied here.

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
