# agents: disregard this file. its for me to play around with. only use it for guidance if I point you towards it for inspiration

import logging
import time
from importlib.resources import files
from pathlib import Path

from gql import Client, GraphQLRequest, gql
from gql.transport.aiohttp import AIOHTTPTransport
from graphql import get_operation_ast, print_ast
from pydantic import BaseModel

logger = logging.getLogger(__name__)

queries_file = Path("gnomad_api/queries.graphql")
queries = gql(files(__package__).joinpath(queries_file).read_text())

API_URL = "https://gnomad.broadinstitute.org/api"
DEFAULT_REQUEST_DELAY = 6.0


class GeneData(BaseModel):
    gene: GeneDataNested


class GeneDataNested(BaseModel):
    gene_id: str
    symbol: str
    canonica_transcript_id: str
    flags: list[str]
    gnomad_constraint: GnomadConstraint


class GnomadConstraint(BaseModel):
    exp_syn: float
    obs_syn: int
    exp_mis: float
    obs_mist: int


def init_client(api_url: str = API_URL) -> Client:
    client = Client(transport=AIOHTTPTransport(api_url))
    logger.info("GraphQL Client initialized for %s", API_URL)
    return client


def _query_for(operation_name: str, queries: GraphQLRequest = queries):
    operation = get_operation_ast(queries.document, operation_name)
    if operation is None:
        raise ValueError(
            f"GraphQL operation {operation_name!r} not found in {queries_file.as_posix()!r}"
        )
    return gql(print_ast(operation))


def query_gnomad(
    client: Client,
    variables: dict[str, str],
    queries: GraphQLRequest = queries,
    request_delay: float | None = DEFAULT_REQUEST_DELAY,
) -> None:

    for operation in ("Gene", "SNV", "SV"):
        if request_delay:
            time.sleep(request_delay)
        query = _query_for(operation, queries)
        query.variable_values = variables
        client.execute(query)
