import hashlib
import json
import logging
import uuid
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path
from typing import Any

import polars as pl
from graphql import (
    FieldNode,
    GraphQLEnumType,
    GraphQLError,
    GraphQLObjectType,
    GraphQLScalarType,
    GraphQLSchema,
    GraphQLString,
    OperationDefinitionNode,
    SelectionSetNode,
    build_schema,
    get_named_type,
    is_list_type,
    is_non_null_type,
    parse,
    validate,
)

logger = logging.getLogger(__name__)

_SCHEMA_FILE = files("otodreas_gst_ki.gnomad").joinpath("gnomad_api/schema.graphql")


@dataclass(frozen=True)
class GnomadTables:
    genes: pl.DataFrame
    variants: pl.DataFrame
    structural_variants: pl.DataFrame
    metadata: pl.DataFrame


@dataclass(frozen=True)
class _Operation:
    category: str
    gene_key: str
    gene_type: GraphQLObjectType
    gene_selection: SelectionSetNode
    row_type: GraphQLObjectType
    row_selection: SelectionSetNode
    columns: dict[str, Any]
    object_paths: frozenset[str]
    collection_key: str | None = None
    gene_id_key: str | None = None
    symbol_key: str | None = None


def _flatten_record(
    record: Mapping[str, Any],
    columns: Mapping[str, Any],
    object_paths: frozenset[str],
    prefix: str = "",
    flattened: dict[str, Any] | None = None,
) -> dict[str, Any]:
    result = flattened if flattened is not None else {}
    for key, value in record.items():
        column = f"{prefix}__{key}" if prefix else key
        if isinstance(value, Mapping):
            _flatten_record(value, columns, object_paths, column, result)
        elif value is None and column in object_paths:
            continue
        elif column in result:
            raise ValueError(f"Flattened column name collision at {column!r}")
        else:
            result[column] = value
    if prefix:
        return result
    unexpected_columns = result.keys() - columns.keys()
    if unexpected_columns:
        raise ValueError(
            f"Response contains unselected fields: {sorted(unexpected_columns)}"
        )
    for column in columns:
        result.setdefault(column, None)
    return result


def _strip_non_null(graphql_type: Any) -> Any:
    while is_non_null_type(graphql_type):
        graphql_type = graphql_type.of_type
    return graphql_type


def _selection_fields(selection_set: SelectionSetNode) -> list[FieldNode]:
    fields = []
    for selection in selection_set.selections:
        if not isinstance(selection, FieldNode):
            raise TypeError("GraphQL fragments are not supported in gnomAD queries")
        fields.append(selection)
    return fields


def _response_key(field: FieldNode) -> str:
    return field.alias.value if field.alias is not None else field.name.value


def _field_type(
    parent_type: GraphQLObjectType,
    field: FieldNode,
) -> Any:
    if field.name.value == "__typename":
        return GraphQLString
    try:
        return parent_type.fields[field.name.value].type
    except KeyError as error:
        raise ValueError(
            f"Field {field.name.value!r} is not defined on {parent_type.name}"
        ) from error


def _polars_type(
    graphql_type: Any,
    selection_set: SelectionSetNode | None,
) -> Any:
    if is_non_null_type(graphql_type):
        return _polars_type(graphql_type.of_type, selection_set)
    if is_list_type(graphql_type):
        return pl.List(_polars_type(graphql_type.of_type, selection_set))

    named_type = get_named_type(graphql_type)
    if isinstance(named_type, GraphQLScalarType):
        scalar_types = {
            "Boolean": pl.Boolean,
            "Float": pl.Float64,
            "ID": pl.String,
            "Int": pl.Int32,
            "String": pl.String,
        }
        try:
            return scalar_types[named_type.name]
        except KeyError as error:
            raise TypeError(
                f"GraphQL scalar {named_type.name!r} has no Polars type mapping"
            ) from error
    if isinstance(named_type, GraphQLEnumType):
        return pl.String
    if isinstance(named_type, GraphQLObjectType):
        if selection_set is None:
            raise ValueError(f"Object field {named_type.name!r} has no selection set")
        struct_fields = []
        for field in _selection_fields(selection_set):
            struct_fields.append(
                pl.Field(
                    _response_key(field),
                    _polars_type(
                        _field_type(named_type, field),
                        field.selection_set,
                    ),
                )
            )
        return pl.Struct(struct_fields)
    raise TypeError(f"Unsupported GraphQL type {named_type!r}")


def _flattened_schema(
    parent_type: GraphQLObjectType,
    selection_set: SelectionSetNode,
    prefix: str = "",
    columns: dict[str, Any] | None = None,
    object_paths: set[str] | None = None,
) -> tuple[dict[str, Any], frozenset[str]]:
    result = columns if columns is not None else {}
    nested_object_paths = object_paths if object_paths is not None else set()
    for field in _selection_fields(selection_set):
        key = _response_key(field)
        column = f"{prefix}__{key}" if prefix else key
        graphql_type = _field_type(parent_type, field)
        base_type = _strip_non_null(graphql_type)
        named_type = get_named_type(graphql_type)
        if isinstance(named_type, GraphQLObjectType) and not is_list_type(base_type):
            if field.selection_set is None:
                raise ValueError(f"Object field {field.name.value!r} needs a selection")
            nested_object_paths.add(column)
            _flattened_schema(
                named_type,
                field.selection_set,
                column,
                result,
                nested_object_paths,
            )
        else:
            if column in result:
                raise ValueError(f"Flattened column name collision at {column!r}")
            result[column] = _polars_type(graphql_type, field.selection_set)
    return result, frozenset(nested_object_paths)


def _load_graphql_schema(
    input_dir: Path,
) -> tuple[GraphQLSchema, bytes, str]:
    schema_path = input_dir / "schema.graphql"
    if schema_path.is_file():
        schema_bytes = schema_path.read_bytes()
        schema_source = "response_bundle"
    else:
        schema_bytes = _SCHEMA_FILE.read_bytes()
        schema_source = "package_fallback"
        logger.warning(
            "No schema.graphql in %s; using the package schema as a legacy fallback",
            input_dir,
        )
    try:
        schema = build_schema(schema_bytes.decode("utf-8"))
    except (UnicodeDecodeError, GraphQLError) as error:
        raise ValueError(f"Invalid GraphQL schema in {schema_path}: {error}") from error
    return schema, schema_bytes, schema_source


def _read_query_operations(
    query_path: Path,
    schema: GraphQLSchema,
) -> dict[str, _Operation]:
    try:
        document = parse(query_path.read_text(encoding="utf-8"))
    except GraphQLError as error:
        raise ValueError(f"Invalid GraphQL in {query_path}: {error}") from error
    validation_errors = validate(schema, document)
    if validation_errors:
        details = "; ".join(str(error) for error in validation_errors)
        raise ValueError(
            f"Queries in {query_path} do not match schema.graphql: {details}"
        )

    if schema.query_type is None:
        raise ValueError("schema.graphql does not define a query type")
    try:
        gene_type = get_named_type(schema.query_type.fields["gene"].type)
    except KeyError as error:
        raise ValueError("schema.graphql does not define Query.gene") from error
    if not isinstance(gene_type, GraphQLObjectType):
        raise TypeError("Query.gene must return an object type")

    operations: dict[str, _Operation] = {}
    categories: set[str] = set()
    for definition in document.definitions:
        if not isinstance(definition, OperationDefinitionNode):
            continue
        if definition.name is None:
            raise ValueError(f"Every operation in {query_path} must have a name")
        operation_name = definition.name.value
        if operation_name in operations:
            raise ValueError(f"Duplicate operation name {operation_name!r}")

        gene_fields = [
            selection
            for selection in definition.selection_set.selections
            if isinstance(selection, FieldNode) and selection.name.value == "gene"
        ]
        if len(gene_fields) != 1 or gene_fields[0].selection_set is None:
            raise ValueError(
                f"Operation {operation_name!r} must select one 'gene' object"
            )
        gene_selection = gene_fields[0].selection_set
        selected_fields = _selection_fields(gene_selection)
        selected_names = {field.name.value for field in selected_fields}
        categories_for_operation = []
        if {"gene_id", "symbol"} <= selected_names:
            categories_for_operation.append("genes")
        if "variants" in selected_names:
            categories_for_operation.append("variants")
        if "structural_variants" in selected_names:
            categories_for_operation.append("structural_variants")
        if len(categories_for_operation) != 1:
            raise ValueError(
                f"Cannot determine the output table for operation {operation_name!r}"
            )
        category = categories_for_operation[0]
        if category in categories:
            raise ValueError(f"Multiple operations select the {category!r} table")
        if category == "genes":
            row_type = gene_type
            row_selection = gene_selection
            collection_key = None
            gene_id_field = next(
                field for field in selected_fields if field.name.value == "gene_id"
            )
            symbol_field = next(
                field for field in selected_fields if field.name.value == "symbol"
            )
            gene_id_key = _response_key(gene_id_field)
            symbol_key = _response_key(symbol_field)
        else:
            collection_name = (
                "variants" if category == "variants" else "structural_variants"
            )
            collection_field = next(
                field
                for field in selected_fields
                if field.name.value == collection_name
            )
            collection_key = _response_key(collection_field)
            if collection_field.selection_set is None:
                raise ValueError(
                    f"Operation {operation_name!r} must select fields from "
                    f"{collection_name}"
                )
            row_type = get_named_type(_field_type(gene_type, collection_field))
            if not isinstance(row_type, GraphQLObjectType):
                raise TypeError(f"Query field {collection_name!r} must return objects")
            row_selection = collection_field.selection_set
            gene_id_key = None
            symbol_key = None
            selected_row_names = {
                field.name.value for field in _selection_fields(row_selection)
            }
            if "variant_id" not in selected_row_names:
                raise ValueError(
                    f"Operation {operation_name!r} must select 'variant_id'"
                )

        columns, object_paths = _flattened_schema(
            row_type,
            row_selection,
        )
        operations[operation_name] = _Operation(
            category=category,
            gene_key=_response_key(gene_fields[0]),
            gene_type=gene_type,
            gene_selection=gene_selection,
            row_type=row_type,
            row_selection=row_selection,
            columns=columns,
            object_paths=object_paths,
            collection_key=collection_key,
            gene_id_key=gene_id_key,
            symbol_key=symbol_key,
        )
        categories.add(category)

    if categories != {"genes", "variants", "structural_variants"}:
        raise ValueError(
            "queries.graphql must define operations for genes, variants, "
            "and structural variants"
        )
    return operations


@dataclass(frozen=True)
class _ResponseRecord:
    path: Path
    line_number: int
    byte_offset: int


def _read_response(source: _ResponseRecord, gene_key: str) -> dict[str, Any]:
    location = f"{source.path}:{source.line_number}"
    with source.path.open("rb") as file:
        file.seek(source.byte_offset)
        try:
            record = json.loads(file.readline())
        except json.JSONDecodeError as error:
            raise ValueError(f"Invalid JSON in {location}: {error}") from error
    if not isinstance(record, dict) or not isinstance(record.get("response"), dict):
        raise TypeError(f"Expected an object response in {location}")
    response = record["response"]
    errors = response.get("errors")
    if errors:
        raise ValueError(f"GraphQL response in {location} contains errors: {errors}")
    data = response.get("data", response)
    gene = data.get(gene_key) if isinstance(data, dict) else None
    if not isinstance(gene, dict):
        raise TypeError(f"Expected an object at {gene_key!r} in {location}")
    return gene


def _validate_selected_fields(
    record: Mapping[str, Any],
    parent_type: GraphQLObjectType,
    selection_set: SelectionSetNode,
    source: Path,
) -> None:
    for field in _selection_fields(selection_set):
        key = _response_key(field)
        field_type = _field_type(parent_type, field)
        if key not in record:
            raise ValueError(f"Selected field {key!r} is missing from {source}")
        value = record[key]
        if value is None:
            if is_non_null_type(field_type):
                raise ValueError(f"Non-null field {key!r} is null in {source}")
            continue

        base_type = _strip_non_null(field_type)
        if is_list_type(base_type):
            if not isinstance(value, list):
                raise TypeError(
                    f"Expected a list for selected field {key!r} in {source}"
                )
            item_type = base_type.of_type
            named_item_type = get_named_type(item_type)
            if isinstance(named_item_type, GraphQLObjectType):
                if field.selection_set is None:
                    raise ValueError(f"Object list {key!r} has no field selection")
                for item in value:
                    if item is None and is_non_null_type(item_type):
                        raise ValueError(
                            f"Non-null list item in {key!r} is null in {source}"
                        )
                    if item is not None:
                        if not isinstance(item, dict):
                            raise TypeError(
                                f"Expected an object in list {key!r} in {source}"
                            )
                        _validate_selected_fields(
                            item,
                            named_item_type,
                            field.selection_set,
                            source,
                        )
        elif isinstance(get_named_type(field_type), GraphQLObjectType):
            if field.selection_set is None or not isinstance(value, dict):
                raise TypeError(
                    f"Expected an object for selected field {key!r} in {source}"
                )
            _validate_selected_fields(
                value,
                get_named_type(field_type),
                field.selection_set,
                source,
            )


def _polars_frame(rows: list[dict[str, Any]], schema: dict[str, Any]) -> pl.DataFrame:
    if rows:
        return pl.from_dicts(rows, schema=schema, infer_schema_length=None, strict=True)
    return pl.DataFrame(schema=schema)


def _add_variant_analysis_columns(variants: pl.DataFrame) -> pl.DataFrame:
    columns = set(variants.columns)
    sequencing_types = ("exome", "genome")
    allele_count_columns = [
        f"{sequencing_type}__ac"
        for sequencing_type in sequencing_types
        if f"{sequencing_type}__ac" in columns and f"{sequencing_type}__an" in columns
    ]
    allele_number_columns = [
        column.replace("__ac", "__an") for column in allele_count_columns
    ]

    if allele_count_columns:
        total_allele_count = pl.sum_horizontal(
            [pl.col(column).fill_null(0) for column in allele_count_columns]
        )
        total_allele_number = pl.sum_horizontal(
            [pl.col(column).fill_null(0) for column in allele_number_columns]
        )
        fallback_frequency = (
            pl.when(total_allele_number > 0)
            .then(total_allele_count / total_allele_number)
            .otherwise(None)
        )
    else:
        fallback_frequency = pl.lit(None, dtype=pl.Float64)

    if {"joint__ac", "joint__an"} <= columns:
        af_joint = (
            pl.when(pl.col("joint__an") > 0)
            .then(pl.col("joint__ac") / pl.col("joint__an"))
            .otherwise(fallback_frequency)
        )
    else:
        af_joint = fallback_frequency

    expressions = [af_joint.alias("af_joint")]
    if "consequence" in columns:
        expressions.append(
            pl.when(pl.col("consequence") == "intron_variant")
            .then(False)
            .otherwise(True)
            .alias("exonic")
        )
    return variants.with_columns(expressions)


def _hash_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _build_metadata(
    input_files: Mapping[str, Path],
    schema_bytes: bytes,
    schema_source: str,
    gene_rows: list[dict[str, Any]],
    variant_rows: list[dict[str, Any]],
    structural_variant_rows: list[dict[str, Any]],
) -> pl.DataFrame:
    input_hashes = {
        filename: _hash_file(path) for filename, path in sorted(input_files.items())
    }
    schema_hash = hashlib.sha256(schema_bytes).hexdigest()
    return pl.DataFrame(
        {
            "load_id": [str(uuid.uuid4())],
            "loaded_at_utc": [datetime.now(UTC)],
            "package_version": [version("otodreas-gst-ki")],
            "query_sha256": [input_hashes["queries.graphql"]],
            "graphql_schema_sha256": [schema_hash],
            "graphql_schema_source": [schema_source],
            "input_files_json": [
                json.dumps(sorted(input_hashes), separators=(",", ":"))
            ],
            "input_files_sha256_json": [
                json.dumps(input_hashes, sort_keys=True, separators=(",", ":"))
            ],
            "gene_ids_json": [
                json.dumps(
                    sorted(row["gene_id"] for row in gene_rows),
                    separators=(",", ":"),
                )
            ],
            "gene_symbols_json": [
                json.dumps(
                    sorted(row["gene_symbol"] for row in gene_rows),
                    separators=(",", ":"),
                )
            ],
            "gene_row_count": [len(gene_rows)],
            "variant_row_count": [len(variant_rows)],
            "structural_variant_row_count": [len(structural_variant_rows)],
        }
    )


def _discover_response_files(
    input_path: Path,
    operations: Mapping[str, _Operation],
) -> dict[tuple[str, str], _ResponseRecord]:
    path = input_path / "responses.jsonl"
    if not path.is_file():
        raise FileNotFoundError(f"Missing responses.jsonl in {input_path}")
    response_files: dict[tuple[str, str], _ResponseRecord] = {}
    with path.open("rb") as file:
        line_number = 0
        while True:
            byte_offset = file.tell()
            line = file.readline()
            if not line:
                break
            line_number += 1
            if not line.strip():
                continue
            location = f"{path}:{line_number}"
            try:
                record = json.loads(line)
            except json.JSONDecodeError as error:
                raise ValueError(f"Invalid JSON in {location}: {error}") from error
            if not isinstance(record, dict):
                raise TypeError(f"Expected a JSON object in {location}")
            gene_id = record.get("gene_id")
            operation = record.get("operation")
            response = record.get("response")
            if not isinstance(gene_id, str) or not gene_id:
                raise ValueError(f"Missing string 'gene_id' in {location}")
            if not isinstance(operation, str) or operation not in operations:
                raise ValueError(f"Unrecognized operation in {location}: {operation!r}")
            if not isinstance(response, dict):
                raise TypeError(f"Expected an object response in {location}")
            response_identity = (gene_id, operation)
            if response_identity in response_files:
                raise ValueError(f"Duplicate response for {response_identity}")
            response_files[response_identity] = _ResponseRecord(
                path=path,
                line_number=line_number,
                byte_offset=byte_offset,
            )
    return response_files


def _load_gene_rows(
    gene_ids: list[str],
    response_files: Mapping[tuple[str, str], _ResponseRecord],
    operation_name: str,
    operation: _Operation,
    gene_id_key: str,
    symbol_key: str,
) -> tuple[list[dict[str, Any]], dict[str, str]]:
    rows: list[dict[str, Any]] = []
    gene_symbols: dict[str, str] = {}
    for gene_id in gene_ids:
        response = response_files[(gene_id, operation_name)]
        gene_path = response.path
        gene = _read_response(response, operation.gene_key)
        _validate_selected_fields(
            gene,
            operation.gene_type,
            operation.gene_selection,
            gene_path,
        )
        response_gene_id = gene.get(gene_id_key)
        if response_gene_id != gene_id:
            raise ValueError(
                f"Gene ID in {gene_path} does not match its JSONL record: "
                f"{response_gene_id!r}"
            )
        symbol = gene.get(symbol_key)
        if not isinstance(symbol, str) or not symbol:
            raise ValueError(f"Missing string 'symbol' in {gene_path}")
        row = _flatten_record(gene, operation.columns, operation.object_paths)
        row["gene_id"] = row.pop(gene_id_key)
        row["gene_symbol"] = row.pop(symbol_key)
        rows.append(row)
        gene_symbols[gene_id] = symbol
    return rows, gene_symbols


def _load_variant_rows(
    gene_ids: list[str],
    gene_symbols: Mapping[str, str],
    response_files: Mapping[tuple[str, str], _ResponseRecord],
    operation_name: str,
    operation: _Operation,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for gene_id in gene_ids:
        response = response_files.get((gene_id, operation_name))
        if response is None:
            if operation.category == "variants":
                raise FileNotFoundError(f"Missing variant response for gene {gene_id}")
            continue
        response_path = response.path
        gene = _read_response(response, operation.gene_key)
        _validate_selected_fields(
            gene,
            operation.gene_type,
            operation.gene_selection,
            response_path,
        )
        if operation.collection_key is None:
            raise ValueError(
                f"Operation {operation_name!r} has no variant collection field"
            )
        for record in gene[operation.collection_key]:
            flattened = _flatten_record(
                record,
                operation.columns,
                operation.object_paths,
            )
            for key, expected in (
                ("gene_id", gene_id),
                ("gene_symbol", gene_symbols[gene_id]),
            ):
                if key in flattened and flattened[key] not in (None, expected):
                    raise ValueError(
                        f"Conflicting {key} {flattened[key]!r} in {response_path}"
                    )
                flattened[key] = expected
            rows.append(flattened)
    return rows


def load_gnomad_responses(
    input_dir: Path | str,
) -> GnomadTables:
    input_path = Path(input_dir)
    if not input_path.is_dir():
        raise NotADirectoryError(f"gnomAD response directory not found: {input_path}")

    query_path = input_path / "queries.graphql"
    if not query_path.is_file():
        raise FileNotFoundError(f"Missing queries.graphql in {input_path}")
    graphql_schema, schema_bytes, schema_source = _load_graphql_schema(input_path)
    operations = _read_query_operations(query_path, graphql_schema)
    response_files = _discover_response_files(input_path, operations)
    input_files = {"queries.graphql": query_path}
    schema_path = input_path / "schema.graphql"
    if schema_path.is_file():
        input_files[schema_path.name] = schema_path
    input_files.update(
        {response.path.name: response.path for response in response_files.values()}
    )

    operation_by_table = {
        operation.category: name for name, operation in operations.items()
    }
    gene_operation = operation_by_table["genes"]
    variant_operation = operation_by_table["variants"]
    structural_variant_operation = operation_by_table["structural_variants"]
    gene_spec = operations[gene_operation]
    variant_spec = operations[variant_operation]
    structural_variant_spec = operations[structural_variant_operation]
    gene_ids = sorted(
        gene_id for gene_id, operation in response_files if operation == gene_operation
    )
    response_gene_ids = {gene_id for gene_id, _ in response_files}
    if response_gene_ids != set(gene_ids):
        raise ValueError(
            "Response files exist without a matching Gene response: "
            f"{sorted(response_gene_ids - set(gene_ids))}"
        )
    if gene_spec.gene_id_key is None or gene_spec.symbol_key is None:
        raise ValueError("Gene query must select gene_id and symbol")
    gene_rows, gene_symbols = _load_gene_rows(
        gene_ids,
        response_files,
        gene_operation,
        gene_spec,
        gene_spec.gene_id_key,
        gene_spec.symbol_key,
    )
    variant_rows = _load_variant_rows(
        gene_ids,
        gene_symbols,
        response_files,
        variant_operation,
        variant_spec,
    )
    structural_variant_rows = _load_variant_rows(
        gene_ids,
        gene_symbols,
        response_files,
        structural_variant_operation,
        structural_variant_spec,
    )

    gene_columns = dict(gene_spec.columns)
    gene_columns["gene_id"] = gene_columns.pop(gene_spec.gene_id_key)
    gene_columns["gene_symbol"] = gene_columns.pop(gene_spec.symbol_key)
    variant_columns = dict(variant_spec.columns)
    variant_columns.setdefault("gene_id", pl.String)
    variant_columns.setdefault("gene_symbol", pl.String)
    structural_variant_columns = dict(structural_variant_spec.columns)
    structural_variant_columns.setdefault("gene_id", pl.String)
    structural_variant_columns.setdefault("gene_symbol", pl.String)

    genes = _polars_frame(gene_rows, gene_columns)
    variants = _add_variant_analysis_columns(
        _polars_frame(variant_rows, variant_columns)
    )
    structural_variants = _polars_frame(
        structural_variant_rows,
        structural_variant_columns,
    )
    metadata = _build_metadata(
        input_files,
        schema_bytes,
        schema_source,
        gene_rows,
        variant_rows,
        structural_variant_rows,
    )

    logger.info(
        "Parsed %d genes, %d SNVs, and %d structural variants from %s",
        len(gene_rows),
        len(variant_rows),
        len(structural_variant_rows),
        input_path,
    )
    return GnomadTables(
        genes=genes,
        variants=variants,
        structural_variants=structural_variants,
        metadata=metadata,
    )
