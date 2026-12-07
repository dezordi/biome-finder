"""The shared HTTP client: retries."""

import urllib.request

import pytest

from biome_finder.clients import http


class Body:
    """A response whose body read fails `failures` times (as ENA does on a slow query), then works."""

    def __init__(self, calls: list[int], failures: int, error: Exception):
        self.calls, self.failures, self.error, self.status = calls, failures, error, 200

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def read(self) -> bytes:
        self.calls.append(1)
        if len(self.calls) <= self.failures:
            raise self.error
        return b"ok"


@pytest.fixture
def client(monkeypatch, tmp_path):
    monkeypatch.setattr(http, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(http.time, "sleep", lambda s: None)

    def install(failures: int, error: Exception) -> list[int]:
        calls: list[int] = []
        monkeypatch.setattr(urllib.request, "urlopen", lambda req, timeout: Body(calls, failures, error))
        return calls

    return install


@pytest.mark.parametrize("error", [TimeoutError("The read operation timed out"), ConnectionResetError()])
def test_get_retries_when_reading_the_body_fails(client, error):
    calls = client(2, error)
    assert http.get("https://example.org/a").data == "ok"
    assert len(calls) == 3


def test_get_raises_after_the_last_attempt(client):
    calls = client(9, TimeoutError())
    with pytest.raises(TimeoutError):
        http.get("https://example.org/b", retries=3)
    assert len(calls) == 3
