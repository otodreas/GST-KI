"""Polars filters for reproducing gnomAD browser variant tables."""

import logging

import polars as pl

logger = logging.getLogger(__name__)


def filter_snv_variants(
    variants: pl.DataFrame,
    *,
    include_filtered_variants: bool = False,
) -> pl.DataFrame:
    """
    Match the gnomAD browser's SNV and indel filters.

    Keep SNVs and indels, excluding MNVs. By default, a variant must have an
    exome or genome record with an empty filter list. Setting
    ``include_filtered_variants`` enables the browser's "Filtered variants"
    checkbox and skips that filter-status check.

    Parameters
    ----------
    variants : pl.DataFrame
        SNV rows with ``ref``, ``alt``, ``exome__filters``, and
        ``genome__filters`` columns.
    include_filtered_variants : bool, default=False
        Whether to include variants that failed quality filtering.

    Returns
    -------
    pl.DataFrame
        The filtered rows, preserving the input columns.

    Notes
    -----
    Missing exome or genome records do not pass on their own; at least one
    record must be present with an empty filter list unless filtered variants
    are included.
    """
    ref_length = pl.col("ref").str.len_chars()
    alt_length = pl.col("alt").str.len_chars()
    is_snv_or_indel = ((ref_length == 1) & (alt_length == 1)) | (
        ref_length != alt_length
    )
    predicates = [is_snv_or_indel]
    if not include_filtered_variants:
        exome_passes = pl.col("exome__filters").list.len() == 0
        genome_passes = pl.col("genome__filters").list.len() == 0
        predicates.append(exome_passes | genome_passes)

    filtered_variants = variants.filter(*predicates)
    logger.info(
        "Filtered SNV variants: input_rows=%d kept_rows=%d removed_rows=%d "
        "include_filtered_variants=%s",
        variants.height,
        filtered_variants.height,
        variants.height - filtered_variants.height,
        include_filtered_variants,
    )
    return filtered_variants


def filter_structural_variants(variants: pl.DataFrame) -> pl.DataFrame:
    """
    Match the gnomAD browser's default structural-variant filter.

    Keep only rows with an explicitly empty filter list.

    Parameters
    ----------
    variants : pl.DataFrame
        Structural-variant rows with a ``filters`` column.

    Returns
    -------
    pl.DataFrame
        Rows whose ``filters`` value is an empty list. Missing filter values
        are excluded.
    """
    filtered_variants = variants.filter(pl.col("filters").list.len() == 0)
    logger.info(
        "Filtered structural variants: input_rows=%d kept_rows=%d removed_rows=%d",
        variants.height,
        filtered_variants.height,
        variants.height - filtered_variants.height,
    )
    return filtered_variants


def filter_variants_in_both_tracks(
    variants: pl.DataFrame,
) -> pl.DataFrame:
    """
    Match the browser's shared-track filter.

    The "Filter to variants present in both gnomAD and ClinVar tracks" checkbox
    keeps SNV rows marked as present in both tracks.

    The input must include either an ``in_clinvar`` or ``in_gnomad`` boolean
    column. gnomAD rows use ``in_clinvar`` from the pipeline's SQL join;
    ClinVar rows use ``in_gnomad``.

    Parameters
    ----------
    variants : pl.DataFrame
        Rows with either the ``in_clinvar`` or ``in_gnomad`` membership column.

    Returns
    -------
    pl.DataFrame
        Rows marked as present in both tracks, preserving the input columns.
    """
    membership_column = next(
        (
            column
            for column in ("in_clinvar", "in_gnomad")
            if column in variants.columns
        ),
        None,
    )
    if membership_column is None:
        raise ValueError("variants must contain an in_clinvar or in_gnomad column")

    filtered_variants = variants.filter(pl.col(membership_column))
    logger.info(
        "Filtered to variants in both tracks: "
        "input_rows=%d kept_rows=%d removed_rows=%d",
        variants.height,
        filtered_variants.height,
        variants.height - filtered_variants.height,
    )
    return filtered_variants
