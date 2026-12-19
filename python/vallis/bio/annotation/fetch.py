"""Download UniProtKB entries from the UniProt REST API, with an optional on-disk cache.

This is the only network code in vallis-bio. The text it returns is the JSON
that :meth:`UniProtEntry.FromJson` parses; the C++ side does all parsing.
"""

import contextlib
import http.client
import os
import re
import tempfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

from vallis.bio import __version__
from vallis.bio._annotation import UniProtEntry

__all__ = [
    "ACCESSION_PATTERN",
    "MAX_RESPONSE_BYTES",
    "UniProtFetchError",
    "fetch_uniprot_entry",
    "load_uniprot_entry",
]

# UniProtKB accession format, with an optional isoform suffix such as "-2".
# Callers must use fullmatch: "$" also matches before a trailing newline.
ACCESSION_PATTERN = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-[0-9]+)?$"
)

# Matches UNIPROT_MAX_ENTRY_BYTES on the C++ side: a larger response could not
# be parsed anyway, and the bound keeps an untrusted server from exhausting memory.
MAX_RESPONSE_BYTES = 67108864

_URL_TEMPLATE = "https://rest.uniprot.org/uniprotkb/{accession}.json"


class UniProtFetchError(RuntimeError):
    """A UniProtKB entry could not be downloaded.

    :param accession: The accession that was requested.
    :param status: The HTTP status code, or ``None`` when the failure was not an
        HTTP error response (a connection failure, timeout, or a body that is
        invalid or not a UniProtKB entry).
    :param reason: A description of the failure.
    """

    def __init__(self, accession: str, status: int | None, reason: str) -> None:
        self.accession = accession
        self.status = status
        self.reason = reason
        if status is None:
            super().__init__(f"{accession}: {reason}")
        else:
            super().__init__(f"{accession}: HTTP {status}: {reason}")


def _download(accession: str, timeout: float) -> str:
    """Download and decode one entry, reporting every failure as UniProtFetchError."""
    request = urllib.request.Request(
        _URL_TEMPLATE.format(accession=accession),
        headers={"Accept": "application/json", "User-Agent": f"vallis-bio/{__version__}"},
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            # One byte past the limit is enough to tell an oversized body apart.
            body = response.read(MAX_RESPONSE_BYTES + 1)
    except urllib.error.HTTPError as error:
        raise UniProtFetchError(accession, error.code, str(error.reason)) from error
    except urllib.error.URLError as error:
        raise UniProtFetchError(accession, None, str(error.reason)) from error
    except (OSError, http.client.HTTPException) as error:
        # TimeoutError is an OSError; HTTPException covers a truncated or malformed
        # response, which http.client does not report as an OSError.
        raise UniProtFetchError(accession, None, str(error) or type(error).__name__) from error
    if len(body) > MAX_RESPONSE_BYTES:
        raise UniProtFetchError(accession, None, f"response exceeds {MAX_RESPONSE_BYTES} bytes")
    try:
        text = body.decode("utf-8")
    except UnicodeDecodeError as error:
        raise UniProtFetchError(accession, None, f"response is not valid UTF-8: {error}") from error
    # A TLS-inspecting proxy can answer with an HTML block or login page under
    # status 200; cached, it would be served on every later call. The parser is
    # the authoritative check. The accession is not compared: UniProt answers a
    # merged accession with the entry it was merged into.
    try:
        UniProtEntry.FromJson(text)
    except ValueError as error:
        raise UniProtFetchError(
            accession, None, f"response is not a UniProtKB entry: {error}"
        ) from error
    return text


def _write_atomically(path: Path, text: str) -> None:
    """Write ``text`` to ``path`` so that readers never see a partial file.

    The temporary file lives in the destination directory so that ``os.replace``
    is a rename within one file system. It is removed if anything fails.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        # newline="" keeps the text byte-for-byte, with no newline translation.
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        os.replace(temporary, path)
    except BaseException:
        with contextlib.suppress(OSError):
            os.unlink(temporary)
        raise


def fetch_uniprot_entry(
    accession: str,
    cache_dir: str | os.PathLike[str] | None = None,
    refresh: bool = False,
    timeout: float = 30.0,
) -> str:
    """Return the UniProtKB REST JSON text of one entry.

    The entry is requested from ``https://rest.uniprot.org/uniprotkb/<accession>.json``.
    With a ``cache_dir``, the text is read from ``<cache_dir>/<accession>.json``
    when that file exists and ``refresh`` is false; otherwise it is downloaded
    and written there atomically, creating ``cache_dir`` if needed. Responses
    larger than :data:`MAX_RESPONSE_BYTES` are rejected. A downloaded body is
    returned or cached only when :meth:`UniProtEntry.FromJson` parses it, so an
    error page served with status 200 (by a TLS-inspecting proxy, say) never
    reaches the cache; its ``primaryAccession`` may differ from ``accession``,
    as UniProt answers a merged accession with the entry it was merged into.
    A cached file is returned as it is.

    Cache read and write failures are local file-system problems, not download
    failures, so they propagate unchanged rather than as :class:`UniProtFetchError`.

    :param accession: A UniProtKB accession, optionally with an isoform suffix
        (``P00533`` or ``P00533-2``).
    :param cache_dir: Directory of cached entries, or ``None`` for no cache.
    :param refresh: Download the entry even when a cached copy exists.
    :param timeout: Socket timeout in seconds for the request.
    :returns: The entry's JSON text.
    :raises ValueError: When ``accession`` does not match :data:`ACCESSION_PATTERN`;
        raised before any request or file access.
    :raises UniProtFetchError: When the request fails, the server answers with an
        HTTP error, or the response is too large, not valid UTF-8, or not a
        UniProtKB entry; nothing is cached then.
    :raises OSError: When the cache file cannot be read (other than not existing)
        or written.
    :raises UnicodeDecodeError: When a cached file is not valid UTF-8.

    Example::

        text = fetch_uniprot_entry("P00720", cache_dir="uniprot-cache")
    """
    if not isinstance(accession, str) or ACCESSION_PATTERN.fullmatch(accession) is None:
        raise ValueError(f"not a UniProtKB accession: {accession!r}")

    cache_path = None if cache_dir is None else Path(cache_dir) / f"{accession}.json"
    if cache_path is not None and not refresh:
        with contextlib.suppress(FileNotFoundError):
            return cache_path.read_text(encoding="utf-8")

    text = _download(accession, timeout)
    if cache_path is not None:
        _write_atomically(cache_path, text)
    return text


def load_uniprot_entry(accession: str, **kwargs: Any) -> UniProtEntry:
    """Fetch one UniProtKB entry and parse it.

    :param accession: A UniProtKB accession, optionally with an isoform suffix.
    :param kwargs: Passed to :func:`fetch_uniprot_entry` (``cache_dir``,
        ``refresh``, ``timeout``).
    :returns: The parsed entry.
    :raises ValueError: When the accession is invalid or the JSON is not a
        UniProtKB entry.
    :raises UniProtFetchError: When the download fails.
    """
    return UniProtEntry.FromJson(fetch_uniprot_entry(accession, **kwargs))
