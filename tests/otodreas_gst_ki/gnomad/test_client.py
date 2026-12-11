import pytest
import requests

from otodreas_gst_ki.gnomad import client


class FakeResponse:
    def __init__(self, error=None, status_code=200):
        self.error = error
        self.status_code = status_code

    def raise_for_status(self):
        if self.error is not None:
            raise self.error


class FakeSession:
    def __init__(self, response):
        self.response = response
        self.calls = []
        self.closed = False

    def post(self, url, *, data, headers, timeout, allow_redirects):
        self.calls.append((url, data, headers, timeout, allow_redirects))
        return self.response

    def close(self):
        self.closed = True


def test_http_client_posts_text_over_https(monkeypatch):
    response = FakeResponse()
    session = FakeSession(response)
    monkeypatch.setattr(client.requests, "Session", lambda: session)
    text = '{"query":"query Gene { gene { gene_id } }"}'

    with client.HttpClient(timeout=17) as http_client:
        result = http_client.post("https://example.test/graphql", text)

    assert result is response
    assert session.calls == [
        (
            "https://example.test/graphql",
            text,
            {"Content-Type": "application/json"},
            17,
            False,
        )
    ]
    assert session.closed


def test_http_client_rejects_non_https_url_before_posting(monkeypatch):
    session = FakeSession(FakeResponse())
    monkeypatch.setattr(client.requests, "Session", lambda: session)

    with client.HttpClient() as http_client, pytest.raises(ValueError, match="HTTPS"):
        http_client.post("http://example.test/graphql", "{}")

    assert not session.calls


def test_http_client_raises_http_status_errors(monkeypatch):
    error = requests.HTTPError("server error")
    session = FakeSession(FakeResponse(error))
    monkeypatch.setattr(client.requests, "Session", lambda: session)

    with client.HttpClient() as http_client, pytest.raises(requests.HTTPError):
        http_client.post("https://example.test/graphql", "{}")


def test_http_client_does_not_follow_redirects(monkeypatch):
    session = FakeSession(FakeResponse(status_code=307))
    monkeypatch.setattr(client.requests, "Session", lambda: session)

    with (
        client.HttpClient() as http_client,
        pytest.raises(requests.HTTPError, match="Refusing to follow"),
    ):
        http_client.post("https://example.test/graphql", "{}")

    assert session.calls[0][-1] is False
