"""Consistency checks between the packaging metadata and the CI workflow."""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKFLOW = ROOT / ".github" / "workflows" / "build-wheels.yml"


def workflow_env(name: str) -> str:
    """Return the value of the ``NAME: "<value>"`` line in the workflow."""
    text = WORKFLOW.read_text(encoding="utf-8")
    match = re.search(rf'^\s*{re.escape(name)}: "([^"]+)"\s*$', text, re.MULTILINE)
    assert match, f"{name} is not set to a quoted value in {WORKFLOW.name}"
    return match.group(1)


def test_vallis_chem_pin_is_one_version() -> None:
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    pins = [r for r in cfg["build-system"]["requires"] if r.startswith("vallis-chem")]
    assert len(pins) == 1 and pins[0].startswith("vallis-chem==")
    version = pins[0].removeprefix("vallis-chem==")
    assert cfg["project"]["dependencies"] == [f"vallis-chem=={version}"]
    assert workflow_env("VALLIS_CHEM_VERSION") == version


def test_openeye_index_is_the_only_index_for_openeye_installs() -> None:
    text = WORKFLOW.read_text(encoding="utf-8")
    assert "--extra-index-url" not in text
    assert text.count("--index-url https://pypi.anaconda.org/openeye/simple") == 7
