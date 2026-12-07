import hashlib
import logging
import math
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import dlt
import duckdb
import polars as pl
from dlt.common.pipeline import LoadInfo
from dlt.common.schema.typing import TColumnSchema, TDataType, TSchemaContractDict
from dlt.extract.resource import DltResource
from graphql import (
    FieldNode,
    GraphQLEnumType,
    GraphQLObjectType,
    GraphQLScalarType,
    SelectionSetNode,
    get_named_type,
    is_list_type,
    is_non_null_type,
)

from otodreas_gst_ki.gnomad import load

logger = logging.getLogger(__name__)

_DATASET_NAME = "gnomad_data"
_SCHEMA_CONTRACT: TSchemaContractDict = {
    "tables": "evolve",
    "columns": "freeze",
    "data_type": "freeze",
}
_DUCKDB_TYPES = {
    "bigint": "BIGINT",
    "bool": "BOOLEAN",
    "double": "DOUBLE",
    "json": "JSON",
    "text": "VARCHAR",
}


def _dlt_data_type(polars_type: Any) -> TDataType:
    if polars_type in {pl.Boolean}:
        return "bool"
    if polars_type in {
        pl.Int8,
        pl.Int16,
        pl.Int32,
        pl.Int64,
        pl.UInt8,
        pl.UInt16,
        pl.UInt32,
        pl.UInt64,
    }:
        return "bigint"
    if polars_type in {pl.Float32, pl.Float64}:
        return "double"
    if polars_type == pl.String:
        return "text"
    if polars_type.base_type() in {pl.List, pl.Struct}:
        return "json"
    raise TypeError(f"Cannot map Polars type {polars_type!r} to a dlt data type")


def _column_nullability(
    parent_type: GraphQLObjectType,
    selection_set: SelectionSetNode,
    prefix: str = "",
    parent_nullable: bool = False,
) -> dict[str, bool]:
    nullability: dict[str, bool] = {}
    for selection in selection_set.selections:
        if not isinstance(selection, FieldNode):
            raise TypeError("GraphQL fragments are not supported in gnomAD queries")
        key = load._response_key(selection)
        name = f"{prefix}__{key}" if prefix else key
        graphql_type = load._field_type(parent_type, selection)
        nullable = parent_nullable or not is_non_null_type(graphql_type)
        base_type = graphql_type
        while is_non_null_type(base_type):
            base_type = base_type.of_type
        named_type = get_named_type(graphql_type)
        if isinstance(named_type, GraphQLObjectType) and not is_list_type(base_type):
            if selection.selection_set is None:
                raise ValueError(
                    f"Object field {selection.name.value!r} needs a selection"
                )
            nullability.update(
                _column_nullability(
                    named_type,
                    selection.selection_set,
                    name,
                    nullable,
                )
            )
        else:
            nullability[name] = nullable
    return nullability


def _dlt_columns(
    columns: Mapping[str, Any],
    nullability: Mapping[str, bool],
) -> dict[str, TColumnSchema]:
    return {
        name: {
            "data_type": _dlt_data_type(polars_type),
            "nullable": nullability.get(name, False),
        }
        for name, polars_type in columns.items()
    }


def _validate_graphql_value(
    value: Any,
    graphql_type: Any,
    selection_set: SelectionSetNode | None,
    source: Path,
    field_name: str,
) -> None:
    if is_non_null_type(graphql_type):
        if value is None:
            raise ValueError(f"Non-null field {field_name!r} is null in {source}")
        _validate_graphql_value(
            value,
            graphql_type.of_type,
            selection_set,
            source,
            field_name,
        )
        return
    if value is None:
        return
    if is_list_type(graphql_type):
        if not isinstance(value, list):
            raise TypeError(f"Expected a list for {field_name!r} in {source}")
        for index, item in enumerate(value):
            _validate_graphql_value(
                item,
                graphql_type.of_type,
                selection_set,
                source,
                f"{field_name}[{index}]",
            )
        return

    named_type = get_named_type(graphql_type)
    if isinstance(named_type, GraphQLObjectType):
        if not isinstance(value, dict) or selection_set is None:
            raise TypeError(f"Expected an object for {field_name!r} in {source}")
        _validate_graphql_record(value, named_type, selection_set, source)
    elif isinstance(named_type, GraphQLEnumType):
        if not isinstance(value, str) or value not in named_type.values:
            raise TypeError(
                f"Invalid {named_type.name} value {value!r} for {field_name!r} in {source}"
            )
    elif isinstance(named_type, GraphQLScalarType):
        valid = {
            "Boolean": lambda item: type(item) is bool,
            "Float": lambda item: type(item) in (int, float) and math.isfinite(item),
            "ID": lambda item: isinstance(item, str),
            "Int": lambda item: type(item) is int and -(2**31) <= item < 2**31,
            "String": lambda item: isinstance(item, str),
        }.get(named_type.name)
        if valid is None:
            raise TypeError(f"Unsupported GraphQL scalar {named_type.name!r}")
        if not valid(value):
            raise TypeError(
                f"Invalid {named_type.name} value {value!r} for {field_name!r} in {source}"
            )
    else:
        raise TypeError(f"Unsupported GraphQL type {named_type!r}")


def _validate_graphql_record(
    record: Mapping[str, Any],
    parent_type: GraphQLObjectType,
    selection_set: SelectionSetNode,
    source: Path,
) -> None:
    for selection in selection_set.selections:
        if not isinstance(selection, FieldNode):
            raise TypeError("GraphQL fragments are not supported in gnomAD queries")
        key = load._response_key(selection)
        if key not in record:
            raise ValueError(f"Selected field {key!r} is missing from {source}")
        _validate_graphql_value(
            record[key],
            load._field_type(parent_type, selection),
            selection.selection_set,
            source,
            key,
        )


def _pipeline_name(database_path: Path) -> str:
    path_hash = hashlib.sha256(
        str(database_path.resolve()).encode("utf-8")
    ).hexdigest()[:12]
    readable_stem = re.sub(r"[^a-zA-Z0-9_]+", "_", database_path.stem).strip("_")
    return f"gnomad_dlt_{readable_stem}_{path_hash}"


def _quote_identifier(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'


def _materialize_empty_tables(
    database_path: Path,
    rows: Mapping[str, list[dict[str, Any]]],
    schemas: Mapping[str, Mapping[str, TColumnSchema]],
) -> None:
    with duckdb.connect(str(database_path)) as connection:
        existing_tables = {
            row[0]
            for row in connection.execute(
                "SELECT table_name FROM information_schema.tables "
                "WHERE table_schema = ?",
                [_DATASET_NAME],
            ).fetchall()
        }
        for table_name, table_rows in rows.items():
            if table_rows:
                continue
            qualified_table = (
                f"{_quote_identifier(_DATASET_NAME)}.{_quote_identifier(table_name)}"
            )
            if table_name in existing_tables:
                connection.execute(f"DELETE FROM {qualified_table}")
                continue

            columns = []
            for column_name, column_schema in schemas[table_name].items():
                data_type = column_schema["data_type"]
                if data_type is None or data_type not in _DUCKDB_TYPES:
                    raise TypeError(
                        f"Cannot create empty table column {column_name!r} "
                        f"with dlt type {data_type!r}"
                    )
                nullable = column_schema["nullable"]
                nullability = "NULL" if nullable else "NOT NULL"
                columns.append(
                    f"{_quote_identifier(column_name)} "
                    f"{_DUCKDB_TYPES[data_type]} {nullability}"
                )
            columns.extend(
                [
                    '"_dlt_load_id" VARCHAR NOT NULL',
                    '"_dlt_id" VARCHAR NOT NULL',
                ]
            )
            connection.execute(f"CREATE TABLE {qualified_table} ({', '.join(columns)})")


def _prepare_tables(
    input_path: Path,
) -> tuple[
    dict[str, list[dict[str, Any]]],
    dict[str, dict[str, TColumnSchema]],
    str,
    str,
    str,
    list[str],
]:
    query_path = input_path / "queries.graphql"
    if not query_path.is_file():
        raise FileNotFoundError(f"Missing queries.graphql in {input_path}")

    graphql_schema, schema_bytes, schema_source = load._load_graphql_schema(input_path)
    operations = load._read_query_operations(query_path, graphql_schema)
    response_files = load._discover_response_files(input_path, operations)

    operation_by_table = {
        operation.category: (name, operation) for name, operation in operations.items()
    }
    gene_name, gene_operation = operation_by_table["genes"]
    variant_name, variant_operation = operation_by_table["variants"]
    sv_name, sv_operation = operation_by_table["structural_variants"]
    gene_ids = sorted(
        gene_id
        for gene_id, operation_name in response_files
        if operation_name == gene_name
    )
    response_gene_ids = {gene_id for gene_id, _ in response_files}
    if response_gene_ids != set(gene_ids):
        raise ValueError(
            "Response files exist without a matching Gene response: "
            f"{sorted(response_gene_ids - set(gene_ids))}"
        )

    rows: dict[str, list[dict[str, Any]]] = {
        "genes": [],
        "variants": [],
        "structural_variants": [],
    }
    gene_columns = dict(gene_operation.columns)
    gene_nullability = _column_nullability(
        gene_operation.gene_type,
        gene_operation.gene_selection,
    )
    if gene_operation.gene_id_key is None or gene_operation.symbol_key is None:
        raise ValueError("Gene query must select gene_id and symbol")
    gene_columns["gene_id"] = gene_columns.pop(gene_operation.gene_id_key)
    gene_columns["gene_symbol"] = gene_columns.pop(gene_operation.symbol_key)
    gene_nullability["gene_id"] = gene_nullability.pop(gene_operation.gene_id_key)
    gene_nullability["gene_symbol"] = gene_nullability.pop(gene_operation.symbol_key)

    variant_columns = dict(variant_operation.columns)
    variant_nullability = _column_nullability(
        variant_operation.row_type,
        variant_operation.row_selection,
    )
    sv_columns = dict(sv_operation.columns)
    sv_nullability = _column_nullability(
        sv_operation.row_type,
        sv_operation.row_selection,
    )
    for columns, nullability in (
        (variant_columns, variant_nullability),
        (sv_columns, sv_nullability),
    ):
        columns["gene_id"] = pl.String
        columns["gene_symbol"] = pl.String
        nullability["gene_id"] = False
        nullability["gene_symbol"] = False

    gene_symbols: dict[str, str] = {}
    for gene_id in gene_ids:
        response = response_files[(gene_id, gene_name)]
        gene_path = response.path
        gene = load._read_response(response, gene_operation.gene_key)
        _validate_graphql_record(
            gene,
            gene_operation.gene_type,
            gene_operation.gene_selection,
            gene_path,
        )
        gene_response_id = gene.get(gene_operation.gene_id_key)
        if gene_response_id != gene_id:
            raise ValueError(
                f"Gene ID in {gene_path} does not match its JSONL record: "
                f"{gene_response_id!r}"
            )
        symbol = gene.get(gene_operation.symbol_key)
        if not isinstance(symbol, str) or not symbol:
            raise ValueError(f"Missing string 'symbol' in {gene_path}")
        row = load._flatten_record(
            gene,
            gene_operation.columns,
            gene_operation.object_paths,
        )
        row["gene_id"] = row.pop(gene_operation.gene_id_key)
        row["gene_symbol"] = row.pop(gene_operation.symbol_key)
        rows["genes"].append(row)
        gene_symbols[gene_id] = symbol

    for gene_id in gene_ids:
        for operation_name, operation, table_name in (
            (variant_name, variant_operation, "variants"),
            (sv_name, sv_operation, "structural_variants"),
        ):
            response = response_files.get((gene_id, operation_name))
            if response is None:
                if operation.category == "variants":
                    raise FileNotFoundError(
                        f"Missing variant response for gene {gene_id}"
                    )
                continue
            response_path = response.path
            gene = load._read_response(response, operation.gene_key)
            _validate_graphql_record(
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
                row = load._flatten_record(
                    record,
                    operation.columns,
                    operation.object_paths,
                )
                for key, expected in (
                    ("gene_id", gene_id),
                    ("gene_symbol", gene_symbols[gene_id]),
                ):
                    if key in row and row[key] not in (None, expected):
                        raise ValueError(
                            f"Conflicting {key} {row[key]!r} in {response_path}"
                        )
                    row[key] = expected
                rows[table_name].append(row)

    input_files = {
        query_path.name,
        *(response.path.name for response in response_files.values()),
    }
    if (input_path / "schema.graphql").is_file():
        input_files.add("schema.graphql")

    return (
        rows,
        {
            "genes": _dlt_columns(gene_columns, gene_nullability),
            "variants": _dlt_columns(variant_columns, variant_nullability),
            "structural_variants": _dlt_columns(sv_columns, sv_nullability),
        },
        hashlib.sha256(query_path.read_bytes()).hexdigest(),
        hashlib.sha256(schema_bytes).hexdigest(),
        schema_source,
        sorted(input_files),
    )


def load_gnomad_responses_dlt(
    input_dir: Path | str,
    database_path: Path | str,
    *,
    pipelines_dir: Path | str | None = None,
) -> LoadInfo:
    output_path = Path(database_path)
    if output_path.suffix.lower() != ".duckdb":
        raise ValueError(
            f"DuckDB database path must have a '.duckdb' suffix: {output_path}"
        )

    input_path = Path(input_dir)
    if not input_path.is_dir():
        raise NotADirectoryError(f"gnomAD response directory not found: {input_path}")
    rows, schemas, query_hash, schema_hash, schema_source, input_files = (
        _prepare_tables(input_path)
    )
    metadata_rows = [
        {
            "source_directory": str(input_path.resolve()),
            "input_files": input_files,
            "query_sha256": query_hash,
            "graphql_schema_sha256": schema_hash,
            "graphql_schema_source": schema_source,
        }
    ]

    resources: list[DltResource] = [
        dlt.resource(
            rows[table_name],
            name=table_name,
            columns=schemas[table_name],
            schema_contract=_SCHEMA_CONTRACT,
            write_disposition="replace",
        )
        for table_name in ("genes", "variants", "structural_variants")
    ]
    resources.append(
        dlt.resource(
            metadata_rows,
            name="metadata",
            columns={
                "source_directory": {"data_type": "text", "nullable": False},
                "input_files": {"data_type": "json", "nullable": False},
                "query_sha256": {"data_type": "text", "nullable": False},
                "graphql_schema_sha256": {"data_type": "text", "nullable": False},
                "graphql_schema_source": {"data_type": "text", "nullable": False},
            },
            schema_contract=_SCHEMA_CONTRACT,
            write_disposition="replace",
        )
    )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    pipeline_name = _pipeline_name(output_path)
    destination = dlt.destinations.duckdb(str(output_path))
    if pipelines_dir is None:
        pipeline = dlt.pipeline(
            pipeline_name=pipeline_name,
            destination=destination,
            dataset_name=_DATASET_NAME,
        )
    else:
        pipeline = dlt.pipeline(
            pipeline_name=pipeline_name,
            destination=destination,
            dataset_name=_DATASET_NAME,
            pipelines_dir=str(pipelines_dir),
        )

    @dlt.source(schema=dlt.Schema("gnomad", normalizers={"names": "direct"}))
    def gnomad_source() -> list[DltResource]:
        return resources

    load_info = pipeline.run(gnomad_source())
    _materialize_empty_tables(output_path, rows, schemas)
    logger.info(
        "Loaded %d genes, %d SNVs, and %d structural variants from %s into %s via dlt",
        len(rows["genes"]),
        len(rows["variants"]),
        len(rows["structural_variants"]),
        input_path,
        output_path,
    )
    return load_info
