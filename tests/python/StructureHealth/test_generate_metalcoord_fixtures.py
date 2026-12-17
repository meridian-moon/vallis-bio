"""Tests for scripts/generate_metalcoord_fixtures.py and the committed MetalCoord reference."""

from __future__ import annotations

import csv
import hashlib
import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "scripts" / "generate_metalcoord_fixtures.py"
DATA = ROOT / "tests" / "data"
TSV = DATA / "metalcoord_reference.tsv"
FIXTURES = (
    "1A6M.pdb",
    "1AAY.pdb",
    "1CLL.pdb",
    "1IRO.pdb",
    "1PLC.pdb",
    "2FDN.pdb",
    "3KS3.pdb",
    "5P21.pdb",
)
DEFAULT_CCP4_PYTHON = Path.home() / "Applications" / "ccp4-9" / "bin" / "ccp4-python"


def sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def header_lines(path: Path) -> list[str]:
    """Return the leading ``#`` comment lines of the TSV."""
    lines = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("#"):
            break
        lines.append(line)
    return lines


def read_rows(path: Path) -> list[dict[str, str]]:
    """Return the TSV data rows keyed by the header row."""
    lines = path.read_text(encoding="utf-8").splitlines()
    body = [line for line in lines if not line.startswith("#")]
    return list(csv.DictReader(body, delimiter="\t", quoting=csv.QUOTE_NONE))


def only(rows: list[dict[str, str]], **criteria: str) -> dict[str, str]:
    """Return the single row whose columns equal ``criteria``."""
    matches = [row for row in rows if all(row[key] == value for key, value in criteria.items())]
    assert len(matches) == 1, f"{len(matches)} rows match {criteria}"
    return matches[0]


def test_header_records_version_command_and_digests() -> None:
    lines = header_lines(TSV)
    assert "# MetalCoord version: 0.2.7" in lines
    assert any(
        line.startswith("# Command: metalCoord --no-progress stats") and "-d 0.5 -t 0.3" in line
        for line in lines
    )
    for fixture in FIXTURES:
        assert f"# SHA-256 {fixture}: {sha256(DATA / fixture)}" in lines


def test_every_fixture_has_a_site() -> None:
    rows = read_rows(TSV)
    assert {row["fixture"] for row in rows} == set(FIXTURES)


def test_1a6m_heme_site_matches_the_design_run() -> None:
    row = only(read_rows(TSV), fixture="1A6M.pdb", residue_name="HEM")
    assert row["coordination"] == "6"
    assert row["best_class"] == "octahedral"
    assert abs(float(row["procrustes"]) - 0.044) <= 0.001
    assert "A:HIS:93::NE2:" in row["ligands"].split(";")


def test_rows_are_internally_consistent() -> None:
    for row in read_rows(TSV):
        ligands = row["ligands"].split(";")
        assert ligands == sorted(ligands)
        assert len(ligands) == int(row["coordination"])
        cleaned = int(row["coordination"]) < int(row["initial_coordination"])
        assert row["cleaned"] == str(int(cleaned))


def ccp4_python() -> Path:
    """Locate CCP4's Python, which provides MetalCoord, or skip when it is not installed."""
    override = os.environ.get("VALLIS_STRUCTUREHEALTH_CCP4_PYTHON")
    if override:
        candidate = Path(override)
        # An explicit setting that is wrong is a configuration error, not a reason to skip.
        if not candidate.is_file():
            pytest.fail(f"VALLIS_STRUCTUREHEALTH_CCP4_PYTHON names a missing file: {candidate}")
        return candidate
    if DEFAULT_CCP4_PYTHON.is_file():
        return DEFAULT_CCP4_PYTHON
    pytest.skip(
        "ccp4-python not found; set VALLIS_STRUCTUREHEALTH_CCP4_PYTHON to check the committed "
        "MetalCoord reference"
    )


@pytest.mark.slow
def test_regeneration_reproduces_the_committed_tsv(tmp_path: Path) -> None:
    python = ccp4_python()
    output = tmp_path / "metalcoord_reference.tsv"
    result = subprocess.run(
        [str(python), "-I", str(SCRIPT), str(DATA), str(output)],
        capture_output=True,
        text=True,
        check=False,
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == TSV.read_bytes()
