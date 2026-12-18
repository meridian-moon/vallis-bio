"""Compare ``structure_doctor check`` with the JSON oehealth 0.4.0 recorded for the same input.

The baseline lives in vallis-chem's ``docs/migration/golden``. The checkout is
``VALLIS_CHEM_CHECKOUT``, defaulting to the sibling directory ``vallis-chem``; the
tests skip when it is absent. It was recorded with the current directory at the oehealth
repository root and the input named ``tests/data/<file>``, so the CLI runs
from vallis-bio's root with the same relative path and the ``source`` fields
match.

The baseline came from a Release build of oehealth. Floating-point metrics
differ in the last bits between optimized and unoptimized builds (oehealth's
own Debug build gives the same ligand_planarity ``max_distance`` as a Debug
vallis-chem, two units in the last place from the baseline) and between
compilers and platforms (the Linux and Windows CI wheels give up to 136 units
on the complex), so floats are compared to within a fixed number of units in
the last place; everything else is exact.

The ``metal_coordination`` and ``metal_ligand_residues`` nodes are removed from
each report before the comparison: oehealth 0.4.0 never produced them, and the
baseline must stay oehealth's output (decision record
``2026-12-17-golden-tests-drop-checks-oehealth-never-had.md``).
:data:`DEFAULT_LEAVES` still lists them, so the full leaf order stays pinned.
"""

import csv
import json
import math
import os
from pathlib import Path

import pytest
from click.testing import CliRunner

import vallis.chem
from vallis.bio.StructureHealth.cli import main

REPO_ROOT = Path(__file__).resolve().parents[3]
CHEM_CHECKOUT = Path(os.environ.get("VALLIS_CHEM_CHECKOUT", REPO_ROOT.parent / "vallis-chem"))
GOLDEN_DIR = CHEM_CHECKOUT / "docs" / "migration" / "golden"

# Without the vallis-chem checkout there is nothing to compare against; a skip
# beats a collection error for a user who has only vallis-bio.
pytestmark = pytest.mark.skipif(
    not GOLDEN_DIR.is_dir(),
    reason=f"no vallis-chem checkout at {CHEM_CHECKOUT}; set VALLIS_CHEM_CHECKOUT",
)

# Leaf assessments of structure_doctor's default root, depth first: oehealth's,
# plus the checks in NEW_CHECKS.
DEFAULT_LEAVES = [
    "bond_lengths",
    "bond_angles",
    "clashes",
    "valence",
    "ramachandran",
    "missing_atoms",
    "atom_integrity",
    "chain_breaks",
    "peptide_omega",
    "ca_chirality",
    "cbeta_deviation",
    "buried_unsatisfied_hbonds",
    "metal_coordination",
    "metal_ligand_residues",
    "ligand_bond_lengths",
    "ligand_planarity",
]

# Checks added to the default suites after oehealth 0.4.0; their nodes are
# removed from a report before it is compared with the baseline.
NEW_CHECKS = frozenset({"metal_coordination", "metal_ligand_residues"})

# Largest difference, in units in the last place, accepted between a float in a
# report and the baseline's. Builds differ by up to 136 units; 256
# leaves room for other compilers while still demanding about 13 matching
# significant digits.
MAX_ULPS = 256

# Near-zero values such as cis-proline omega torsions drift by harmless absolute
# amounts that are many ulps of a tiny number.
ABS_FLOOR = 1e-12


@pytest.fixture
def at_repo_root(monkeypatch):
    """Run the CLI from the repository root, as the baseline was recorded."""
    monkeypatch.chdir(REPO_ROOT)


def golden_exit_code(name):
    """Return the exit status recorded for a golden report in ``exit-codes.tsv``."""
    with open(GOLDEN_DIR / "exit-codes.tsv", newline="", encoding="utf-8") as stream:
        rows = {
            row["name"]: int(row["exit_code"]) for row in csv.DictReader(stream, delimiter="\t")
        }
    return rows[name]


# Keys oehealth wrote that vallis-chem renamed, and the schema version that
# changed with them (the plan's correction of 2026-12-16 to decision 2). The
# baseline keeps oehealth's names and version because it records oehealth's
# own output and must not change.
RENAMED_KEYS = {
    "oehealth_version": "health_version",
    "oehealth_severity": "health_severity",
    "oehealth_codes": "health_codes",
}
GOLDEN_SCHEMA_VERSION = 2
SCHEMA_VERSION = 3


def renamed_keys(node):
    """Return ``node`` in vallis-chem's layout, at any depth.

    Every key in :data:`RENAMED_KEYS` is renamed and every ``schema_version``
    becomes :data:`SCHEMA_VERSION`; each one must be
    :data:`GOLDEN_SCHEMA_VERSION`, so a regenerated baseline is noticed.
    """
    if isinstance(node, dict):
        renamed = {}
        for key, value in node.items():
            if key == "schema_version":
                assert value == GOLDEN_SCHEMA_VERSION, f"baseline schema_version is {value!r}"
                value = SCHEMA_VERSION
            renamed[RENAMED_KEYS.get(key, key)] = renamed_keys(value)
        return renamed
    if isinstance(node, list):
        return [renamed_keys(item) for item in node]
    return node


def normalized_golden(name):
    """Return a golden report as structure_doctor would write it.

    oehealth named the root suite ``oehealth``, wrote its own version and used
    ``oehealth_``-prefixed keys under schema version 2; the keys are renamed
    as vallis-chem names them, the schema version becomes 3, the root becomes
    ``structure_doctor`` and every ``health_version`` value becomes
    vallis-chem's version, which both the report writer and the library's
    ``to_json`` take from vallis-chem. Nothing else changes.
    """
    golden = json.loads((GOLDEN_DIR / f"{name}.json").read_text(encoding="utf-8"))
    assert golden["schema_version"] == GOLDEN_SCHEMA_VERSION
    document = renamed_keys(golden)
    document["health_version"] = vallis.chem.__version__
    for record in document["molecules"]:
        root = record["result"]
        assert root["assessment"] == "oehealth"
        root["assessment"] = "structure_doctor"
        root["health_version"] = vallis.chem.__version__
    return document


def differences(actual, expected, path="$"):
    """Return where two parsed reports differ, floats to within a tolerance.

    A float matches when it is within :data:`MAX_ULPS` units in the last place of
    the baseline's or within :data:`ABS_FLOOR` of it, whichever is larger.

    Types are compared exactly, so an integer where the baseline has a float
    (or a bool where it has an integer) is a difference.
    """
    if isinstance(expected, float) and isinstance(actual, float):
        if abs(actual - expected) <= max(MAX_ULPS * math.ulp(expected), ABS_FLOOR):
            return []
        return [f"{path}: {actual!r} != {expected!r}"]
    if isinstance(expected, dict) and isinstance(actual, dict):
        if actual.keys() != expected.keys():
            return [f"{path}: keys {sorted(actual)} != {sorted(expected)}"]
        return [
            d for key in expected for d in differences(actual[key], expected[key], f"{path}.{key}")
        ]
    if isinstance(expected, list) and isinstance(actual, list):
        if len(actual) != len(expected):
            return [f"{path}: length {len(actual)} != {len(expected)}"]
        return [
            d
            for i, (a, e) in enumerate(zip(actual, expected, strict=True))
            for d in differences(a, e, f"{path}[{i}]")
        ]
    if type(actual) is type(expected) and actual == expected:
        return []
    return [f"{path}: {actual!r} != {expected!r}"]


def test_float_tolerance_has_an_absolute_floor():
    assert differences(1e-13, 0.0) == []
    assert differences(1e-9, 0.0) != []
    assert differences(1.0 + 100 * math.ulp(1.0), 1.0) == []


def check_json(path):
    """Run ``check --format json`` on ``path`` and return the parsed report.

    The exit status is checked first, so a failing run shows its own error
    output rather than a JSON parse error.
    """
    name = {
        "tests/data/1IEP.pdb": "default-1IEP",
        "tests/data/1crn.pdb": "default-1crn",
        "tests/data/STI_ideal.sdf": "default-STI",
    }[path]
    result = CliRunner().invoke(main, ["check", "--format", "json", path])
    assert result.exit_code == golden_exit_code(name), (result.stderr, result.exception)
    return json.loads(result.stdout), name


def without_new_checks(node: dict) -> dict:
    """Return a copy of a result node without the children named in :data:`NEW_CHECKS`.

    :param node: A parsed assessment result with a ``children`` list.
    :returns: The copy, with those children removed at any depth.
    """
    copy = dict(node)
    copy["children"] = [
        without_new_checks(child)
        for child in node["children"]
        if child["assessment"] not in NEW_CHECKS
    ]
    return copy


def assert_matches_golden(path):
    document, name = check_json(path)
    for record in document["molecules"]:
        record["result"] = without_new_checks(record["result"])
    found = differences(document, normalized_golden(name))
    assert not found, "\n".join(found[:50])


def leaves(node):
    """Return the names of the assessments under ``node`` that have no children, depth first."""
    if not node["children"]:
        return [node["assessment"]]
    return [name for child in node["children"] for name in leaves(child)]


def test_default_on_complex_matches_baseline(at_repo_root):
    assert_matches_golden("tests/data/1IEP.pdb")


def test_default_on_protein_matches_baseline(at_repo_root):
    assert_matches_golden("tests/data/1crn.pdb")


def test_default_on_small_molecule_matches_baseline(at_repo_root):
    assert_matches_golden("tests/data/STI_ideal.sdf")


def test_default_leaves(at_repo_root):
    document, _ = check_json("tests/data/1crn.pdb")
    assert leaves(document["molecules"][0]["result"]) == DEFAULT_LEAVES
