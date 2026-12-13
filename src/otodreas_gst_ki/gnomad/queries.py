from dataclasses import dataclass
from importlib.resources import files
from pathlib import Path

from graphql import (
    DocumentNode,
    OperationDefinitionNode,
    build_schema,
    parse,
    print_ast,
    validate,
)

QUERY_FILE = files(__package__).joinpath("gnomad_api/queries.graphql")
SCHEMA_FILE = Path(__file__).resolve().parents[3] / "schema/gnomad/schema.graphql"
QUERY_SOURCE = QUERY_FILE.read_text(encoding="utf-8")
SCHEMA_SOURCE = SCHEMA_FILE.read_text(encoding="utf-8")
GRAPHQL_SCHEMA = build_schema(SCHEMA_SOURCE)


@dataclass(frozen=True)
class QueryOperation:
    name: str
    text: str
    variable_names: frozenset[str]


def validate_query(query_text: str) -> DocumentNode:
    document = parse(query_text)
    errors = validate(GRAPHQL_SCHEMA, document)
    if errors:
        messages = "; ".join(error.message for error in errors)
        raise ValueError(f"GraphQL query validation failed: {messages}")
    return document


def get_query_operations() -> tuple[QueryOperation, ...]:
    document = validate_query(QUERY_SOURCE)
    operations = []
    for definition in document.definitions:
        if not isinstance(definition, OperationDefinitionNode):
            continue
        if definition.name is None:
            raise ValueError("Every GraphQL query operation must have a name")
        variable_names = frozenset(
            variable.variable.name.value
            for variable in definition.variable_definitions or ()
        )
        operations.append(
            QueryOperation(
                name=definition.name.value,
                text=print_ast(definition),
                variable_names=variable_names,
            )
        )
    return tuple(operations)
