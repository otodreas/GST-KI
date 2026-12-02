import polars as pl

from otodreas_gst_ki.gnomad import qc


def test_filter_variants_keeps_low_frequency_canonical_missense_or_synonymous_rows():
    data = pl.DataFrame(
        {
            "variant_id": [
                "missense",
                "synonymous",
                "other_consequence",
                "other_transcript",
                "high_frequency",
                "unknown_frequency",
            ],
            "consequence": [
                "missense_variant",
                "synonymous_variant",
                "intron_variant",
                "missense_variant",
                "missense_variant",
                "missense_variant",
            ],
            "transcript_id": ["T1", "T2", "T3", "T4", "T5", "T6"],
            "canonical_transcript_id": ["T1", "T2", "T3", "OTHER", "T5", "T6"],
            "af_joint": [0.05, 0.099, 0.01, 0.01, 0.1, None],
        }
    )

    result = qc.filter_variants(data)

    assert result.get_column("variant_id").to_list() == ["missense", "synonymous"]
    assert data.height == 6


def test_filter_variants_derives_joint_frequency_from_api_allele_counts():
    data = pl.DataFrame(
        {
            "variant_id": [
                "low_frequency",
                "at_threshold",
                "no_allele_number",
                "other_consequence",
            ],
            "consequence": [
                "missense_variant",
                "synonymous_variant",
                "missense_variant",
                "intron_variant",
            ],
            "transcript_id": ["T1", "T2", "T3", "T4"],
            "canonical_transcript_id": ["T1", "T2", "T3", "T4"],
            "joint__ac": [1, 10, 0, 1],
            "joint__an": [100, 100, 0, 100],
        }
    )

    result = qc.filter_variants(data)

    assert result.get_column("variant_id").to_list() == ["low_frequency"]
    assert data.height == 4


def test_filter_structural_variants_keeps_rows_with_no_filters():
    data = pl.DataFrame(
        {
            "variant_id": ["pass", "filtered", "missing_filters"],
            "filters": [[], ["UNRESOLVED"], None],
        }
    )

    result = qc.filter_structural_variants(data)

    assert result.get_column("variant_id").to_list() == ["pass", "missing_filters"]
    assert data.height == 3
