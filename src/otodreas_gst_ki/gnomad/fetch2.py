import logging
import time
from importlib.resources import files

from gql import Client, GraphQLRequest, gql
from gql.transport.aiohttp import AIOHTTPTransport
from graphql import get_operation_ast, print_ast

logger = logging.getLogger(__name__)

queries = gql(files(__package__).joinpath("queries/q.graphql").read_text())

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0


def init_client(api_url: str = API_URL) -> Client:
    client = Client(transport=AIOHTTPTransport(api_url))
    logger.info(f"GraphQL Client initialized for {API_URL}")
    return client


def _query_for(operation_name: str):
    operation = get_operation_ast(queries.document, operation_name)
    if operation is None:
        raise ValueError(f"GraphQL operation {operation_name!r} not found")
    return gql(print_ast(operation))


def query_gnomad(
    client: Client,
    variables: dict[str, str],
    queries: GraphQLRequest = queries,
    request_delay: float | None = DEFAULT_REQUEST_DELAY,
) -> None:
    if request_delay:
        time.sleep(request_delay)

    for operation in ("Gene", "SNV", "SV"):
        query = _query_for(operation)
        query.variable_values = variables
        result = client.execute(query)
        print(result)
