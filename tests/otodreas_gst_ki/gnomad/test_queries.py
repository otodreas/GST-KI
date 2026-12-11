import pytest
from graphql import OperationDefinitionNode, build_schema, parse, validate

from otodreas_gst_ki.gnomad import queries


def _fields(selection_set):
    return {selection.name.value: selection for selection in selection_set.selections}


def test_query_resource_requests_pipeline_fields_and_validates():
    schema = build_schema(queries.SCHEMA_FILE.read_text(encoding="utf-8"))
    document = parse(queries.QUERY_FILE.read_text(encoding="utf-8"))
    operations = {
        definition.name.value: definition
        for definition in document.definitions
        if isinstance(definition, OperationDefinitionNode)
        and definition.name is not None
    }

    assert set(operations) == {
        "Gene",
        "VariantsInGene",
        "StructuralVariantsInGene",
    }
    assert validate(schema, document) == []

    gene = _fields(operations["Gene"].selection_set)["gene"]
    gene_fields = _fields(gene.selection_set)
    assert set(gene_fields) == {
        "gene_id",
        "symbol",
        "canonical_transcript_id",
        "gnomad_constraint",
    }
    assert set(_fields(gene_fields["gnomad_constraint"].selection_set)) == {
        "exp_mis",
        "exp_syn",
        "obs_mis",
        "obs_syn",
    }

    variants = _fields(operations["VariantsInGene"].selection_set)["gene"]
    gene_variant_fields = _fields(variants.selection_set)
    clinvar_fields = _fields(gene_variant_fields["clinvar_variants"].selection_set)
    assert set(clinvar_fields) == {
        "variant_id",
        "reference_genome",
        "chrom",
        "pos",
        "ref",
        "alt",
        "clinical_significance",
        "clinvar_variation_id",
        "gnomad",
        "gold_stars",
        "hgvsc",
        "hgvsp",
        "in_gnomad",
        "major_consequence",
        "review_status",
        "transcript_id",
    }
    clinvar_gnomad_fields = _fields(clinvar_fields["gnomad"].selection_set)
    assert set(clinvar_gnomad_fields) == {"exome", "genome"}
    for sequencing_type in clinvar_gnomad_fields.values():
        assert set(_fields(sequencing_type.selection_set)) == {"ac", "an", "filters"}

    variants_fields = _fields(gene_variant_fields["variants"].selection_set)
    assert set(variants_fields) == {
        "variant_id",
        "consequence",
        "rsids",
        "transcript_id",
        "exome",
        "genome",
        "joint",
    }
    for sequencing_type in ("exome", "genome"):
        assert set(_fields(variants_fields[sequencing_type].selection_set)) == {
            "filters"
        }
    assert set(_fields(variants_fields["joint"].selection_set)) == {"ac", "an"}

    structural_variants = _fields(operations["StructuralVariantsInGene"].selection_set)[
        "gene"
    ]
    assert set(
        _fields(
            _fields(structural_variants.selection_set)[
                "structural_variants"
            ].selection_set
        )
    ) == {"variant_id", "filters"}


def test_invalid_query_does_not_validate_against_schema():
    schema = build_schema(queries.SCHEMA_FILE.read_text(encoding="utf-8"))
    invalid_query = "query Invalid { fieldThatDoesNotExist }"
    errors = validate(schema, parse(invalid_query))

    assert errors
    with pytest.raises(ValueError, match="GraphQL query validation failed"):
        queries.validate_query(invalid_query)
