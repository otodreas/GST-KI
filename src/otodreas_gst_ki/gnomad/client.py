from types import TracebackType
from typing import Self
from urllib.parse import urlsplit

import requests


class HttpClient:
    def __init__(self, timeout: int = 60) -> None:
        self._session = requests.Session()
        self._timeout = timeout

    def __enter__(self) -> Self:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_value: BaseException | None,
        traceback: TracebackType | None,
    ) -> None:
        self._session.close()

    def post(self, url: str, text: str) -> requests.Response:
        parsed_url = urlsplit(url)
        if parsed_url.scheme.lower() != "https" or not parsed_url.netloc:
            raise ValueError(f"Only valid HTTPS endpoint URLs are supported: {url!r}")

        response = self._session.post(
            url,
            data=text,
            headers={"Content-Type": "application/json"},
            timeout=self._timeout,
            allow_redirects=False,
        )
        if 300 <= response.status_code < 400:
            raise requests.HTTPError(
                "Refusing to follow an HTTP redirect from an HTTPS endpoint",
                response=response,
            )
        response.raise_for_status()
        return response
