"""UniProtEntry parses UniProtKB REST JSON from Python."""

import gc
import gzip
from pathlib import Path

import pytest

DATA_DIR = Path(__file__).resolve().parents[2] / "data" / "uniprot"


def _read_fixture(accession: str) -> str:
    with gzip.open(DATA_DIR / f"{accession}.json.gz", "rt", encoding="utf-8") as handle:
        return handle.read()


def test_from_json_reads_the_accession() -> None:
    from vallis.bio.annotation import UniProtEntry

    entry = UniProtEntry.FromJson(_read_fixture("P00720"))

    assert entry.GetAccession() == "P00720"
    assert entry.GetTaxonId() == 10665


def test_from_json_error_is_a_value_error_naming_the_path() -> None:
    from vallis.bio.annotation import UniProtEntry

    with pytest.raises(ValueError, match=r"^\$\.primaryAccession: missing"):
        UniProtEntry.FromJson("{}")


def test_features_outlive_their_entry() -> None:
    from vallis.bio.annotation import UniProtEntry

    entry = UniProtEntry.FromJson(_read_fixture("P00720"))
    features = entry.GetFeatures()
    chain = features[0]
    evidences = next(f for f in features if len(f.evidences) > 0).evidences
    del entry, features
    gc.collect()

    assert chain.type == "Chain"
    assert chain.begin == 1
    assert chain.end == 164
    assert evidences[0].code.startswith("ECO:")


def test_from_file_reads_gzip_and_enforces_a_size_limit() -> None:
    from vallis.bio.annotation import UniProtEntry

    path = str(DATA_DIR / "P00720.json.gz")

    assert UniProtEntry.FromFile(path).GetAccession() == "P00720"
    with pytest.raises(RuntimeError, match=r": entry exceeds 1024 bytes$"):
        UniProtEntry.FromFile(path, 1024)
