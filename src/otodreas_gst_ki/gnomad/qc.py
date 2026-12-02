import polars as pl


def filter_variants(df: pl.DataFrame) -> pl.DataFrame:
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


def filter_structural_variants(df: pl.DataFrame) -> pl.DataFrame:
    return df.filter(pl.col("filters").list.len().fill_null(0) == 0)
