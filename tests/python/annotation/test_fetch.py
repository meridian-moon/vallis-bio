"""fetch_uniprot_entry downloads UniProtKB REST entries and caches them on disk.

Every test replaces ``urllib.request.urlopen`` with a fake, and the autouse
``no_sockets`` fixture makes any socket creation fail, so no test reaches the
network.
"""

import email.message
import gzip
import socket
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import pytest

from vallis.bio.annotation import fetch

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "uniprot"

# The smallest JSON that UniProtEntry.FromJson accepts, so a fake response passes
# the check fetch_uniprot_entry makes before it caches or returns a body.
ENTRY = '{"primaryAccession": "P00720", "sequence": {"value": "MKA"}}'


class FakeResponse:
    """A stand-in for the object ``urlopen`` returns."""

    def __init__(self, body: bytes) -> None:
        self.body = body
        self.read_sizes: list[int | None] = []

    def read(self, amt: int | None = None) -> bytes:
        self.read_sizes.append(amt)
        return self.body if amt is None else self.body[:amt]

    def __enter__(self) -> "FakeResponse":
        return self

    def __exit__(self, *exc_info: object) -> None:
        return None


class FakeUrlopen:
    """Record each request and answer it with a fixed body or exception."""

    def __init__(self, body: bytes = b"", error: BaseException | None = None) -> None:
        self.body = body
        self.error = error
        self.requests: list[urllib.request.Request] = []
        self.timeouts: list[float] = []
        self.responses: list[FakeResponse] = []

    def __call__(self, request: urllib.request.Request, timeout: float) -> FakeResponse:
        self.requests.append(request)
        self.timeouts.append(timeout)
        if self.error is not None:
            raise self.error
        response = FakeResponse(self.body)
        self.responses.append(response)
        return response


@pytest.fixture(autouse=True)
def no_sockets(monkeypatch: pytest.MonkeyPatch) -> None:
    def refuse(*args: Any, **kwargs: Any) -> None:
        raise AssertionError("a test tried to open a socket")

    monkeypatch.setattr(socket, "socket", refuse)


def _install(monkeypatch: pytest.MonkeyPatch, fake: FakeUrlopen) -> FakeUrlopen:
    monkeypatch.setattr(fetch.urllib.request, "urlopen", fake)
    return fake


def test_invalid_accession_is_rejected_before_any_request(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    called: list[int] = []
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda *a, **k: called.append(1))

    with pytest.raises(ValueError):
        fetch.fetch_uniprot_entry("not an accession")
    assert called == []


@pytest.mark.parametrize("accession", ["P00720\n", "../P00720", "P00720/x", "p00720", ""])
def test_accession_must_match_in_full(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, accession: str
) -> None:
    fake = _install(monkeypatch, FakeUrlopen(b"{}"))

    with pytest.raises(ValueError):
        fetch.fetch_uniprot_entry(accession, cache_dir=tmp_path)
    assert fake.requests == []
    assert list(tmp_path.iterdir()) == []


def test_fetch_requests_the_rest_url_and_returns_text(monkeypatch: pytest.MonkeyPatch) -> None:
    body = '{"primaryAccession": "P00533-2", "sequence": {"value": "MKA"}, "note": "Lysozyme é"}'
    fake = _install(monkeypatch, FakeUrlopen(body.encode()))

    text = fetch.fetch_uniprot_entry("P00533-2", timeout=12.5)

    request = fake.requests[0]
    assert request.full_url == "https://rest.uniprot.org/uniprotkb/P00533-2.json"
    assert request.get_header("Accept") == "application/json"
    assert request.get_header("User-agent") == f"vallis-bio/{fetch.__version__}"
    assert fake.timeouts == [12.5]
    assert text == body


def test_response_read_is_bounded(monkeypatch: pytest.MonkeyPatch) -> None:
    fake = _install(monkeypatch, FakeUrlopen(ENTRY.encode()))

    fetch.fetch_uniprot_entry("P00720")

    assert fetch.MAX_RESPONSE_BYTES == 67108864
    assert fake.responses[0].read_sizes == [67108864 + 1]


def test_oversized_response_becomes_fetch_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(fetch, "MAX_RESPONSE_BYTES", 8)
    _install(monkeypatch, FakeUrlopen(b"0123456789"))

    with pytest.raises(fetch.UniProtFetchError) as caught:
        fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path)

    assert caught.value.accession == "P00720"
    assert caught.value.status is None
    assert caught.value.reason == "response exceeds 8 bytes"
    assert list(tmp_path.iterdir()) == []


def test_response_of_exactly_the_limit_is_accepted(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(fetch, "MAX_RESPONSE_BYTES", len(ENTRY))
    _install(monkeypatch, FakeUrlopen(ENTRY.encode()))

    assert fetch.fetch_uniprot_entry("P00720") == ENTRY


def test_invalid_utf8_becomes_fetch_error(monkeypatch: pytest.MonkeyPatch) -> None:
    _install(monkeypatch, FakeUrlopen(b'{"name": "\xff"}'))

    with pytest.raises(fetch.UniProtFetchError) as caught:
        fetch.fetch_uniprot_entry("P00720")

    assert caught.value.status is None
    assert "UTF-8" in caught.value.reason


def test_http_error_carries_status(monkeypatch: pytest.MonkeyPatch) -> None:
    url = "https://rest.uniprot.org/uniprotkb/P00720.json"
    error = urllib.error.HTTPError(url, 404, "Not Found", email.message.Message(), None)
    _install(monkeypatch, FakeUrlopen(error=error))

    with pytest.raises(fetch.UniProtFetchError) as caught:
        fetch.fetch_uniprot_entry("P00720")

    assert caught.value.status == 404
    assert caught.value.accession == "P00720"
    assert caught.value.reason == "Not Found"
    assert isinstance(caught.value, RuntimeError)
    assert str(caught.value) == "P00720: HTTP 404: Not Found"


def test_url_error_becomes_fetch_error(monkeypatch: pytest.MonkeyPatch) -> None:
    _install(monkeypatch, FakeUrlopen(error=urllib.error.URLError("name resolution failed")))

    with pytest.raises(fetch.UniProtFetchError) as caught:
        fetch.fetch_uniprot_entry("P00720")

    assert caught.value.status is None
    assert caught.value.reason == "name resolution failed"
    assert str(caught.value) == "P00720: name resolution failed"


def test_timeout_becomes_fetch_error(monkeypatch: pytest.MonkeyPatch) -> None:
    _install(monkeypatch, FakeUrlopen(error=TimeoutError("timed out")))

    with pytest.raises(fetch.UniProtFetchError) as caught:
        fetch.fetch_uniprot_entry("P00720")

    assert caught.value.status is None
    assert caught.value.reason == "timed out"


def test_cache_is_written_and_reused(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    fake = _install(monkeypatch, FakeUrlopen(ENTRY.encode()))

    first = fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path)
    second = fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path)

    assert first == second == ENTRY
    assert len(fake.requests) == 1
    assert (tmp_path / "P00720.json").read_text(encoding="utf-8") == first
    assert sorted(p.name for p in tmp_path.iterdir()) == ["P00720.json"]


def test_cache_dir_is_created_when_missing(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    _install(monkeypatch, FakeUrlopen(ENTRY.encode()))
    cache_dir = tmp_path / "nested" / "cache"

    fetch.fetch_uniprot_entry("P00720", cache_dir=str(cache_dir))

    assert (cache_dir / "P00720.json").read_text(encoding="utf-8") == ENTRY


def test_failed_cache_write_removes_its_temporary_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    _install(monkeypatch, FakeUrlopen(ENTRY.encode()))

    def fail_replace(src: object, dst: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(fetch.os, "replace", fail_replace)

    with pytest.raises(OSError, match="disk full"):
        fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path)
    assert list(tmp_path.iterdir()) == []


def test_refresh_bypasses_the_cache(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # A cached file is returned as it is; only downloaded bodies are checked.
    (tmp_path / "P00720.json").write_text("old", encoding="utf-8")
    fake = _install(monkeypatch, FakeUrlopen(ENTRY.encode()))

    assert fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path) == "old"
    assert fake.requests == []

    assert fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path, refresh=True) == ENTRY
    assert len(fake.requests) == 1
    assert (tmp_path / "P00720.json").read_text(encoding="utf-8") == ENTRY


@pytest.mark.parametrize(
    ("body", "message"),
    [
        (b"<html><body>Access blocked by proxy</body></html>", "parse error"),
        (b'{"foo": 1}', "$.primaryAccession: missing"),
    ],
)
def test_response_that_is_not_an_entry_is_rejected_and_not_cached(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, body: bytes, message: str
) -> None:
    # A TLS-inspecting proxy can answer with a block or login page under status 200.
    fake = _install(monkeypatch, FakeUrlopen(body))

    for refresh in (False, True):
        with pytest.raises(fetch.UniProtFetchError) as caught:
            fetch.fetch_uniprot_entry("P00720", cache_dir=tmp_path, refresh=refresh)

        assert caught.value.accession == "P00720"
        assert caught.value.status is None
        assert caught.value.reason.startswith("response is not a UniProtKB entry: ")
        assert message in caught.value.reason
        assert list(tmp_path.iterdir()) == []
    # Nothing was cached, so the second call asked the server again.
    assert len(fake.requests) == 2

    with pytest.raises(fetch.UniProtFetchError):
        fetch.fetch_uniprot_entry("P00720")


def test_merged_entry_is_accepted(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    # UniProt answers a secondary accession with the entry it was merged into.
    merged = '{"primaryAccession": "P00533", "sequence": {"value": "MKA"}}'
    _install(monkeypatch, FakeUrlopen(merged.encode()))

    assert fetch.fetch_uniprot_entry("O00688", cache_dir=tmp_path) == merged
    assert (tmp_path / "O00688.json").read_text(encoding="utf-8") == merged


def test_load_parses_into_an_entry(monkeypatch: pytest.MonkeyPatch) -> None:
    with gzip.open(DATA_DIR / "P00720.json.gz", "rb") as handle:
        body = handle.read()
    _install(monkeypatch, FakeUrlopen(body))

    entry = fetch.load_uniprot_entry("P00720")

    assert entry.GetAccession() == "P00720"


def test_helpers_are_exported_from_the_package() -> None:
    from vallis.bio import annotation

    assert annotation.fetch_uniprot_entry is fetch.fetch_uniprot_entry
    assert annotation.load_uniprot_entry is fetch.load_uniprot_entry
    assert annotation.UniProtFetchError is fetch.UniProtFetchError
    assert annotation.ACCESSION_PATTERN is fetch.ACCESSION_PATTERN
