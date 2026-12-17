"""Generate the MetalCoord reference results for the metal coordination tests.

MetalCoord 0.2.7 (distributed with CCP4 9) runs once per fixture and metal
residue name, with ``-l`` selecting every residue of that name. For each metal
site it reports, the output records MetalCoord's ligand atoms and coordination
number, the coordination number MetalCoord found before it removed the
farthest ligand (``clean_the_farthest``) to fit a class, and the best class
with its Procrustes distance.

The ligand atoms and coordination number are the site's, shared by every class
entry MetalCoord lists for it. The best class is the entry with the smallest
Procrustes distance (ties keep MetalCoord's order), leaving out the sandwich
classes, which the C++ checks do not fit, and MetalCoord's no-class fallback
entry (class "" and Procrustes -1).

The output is ``tests/data/metalcoord_reference.tsv``. Ligand atoms are
``chain:residue_name:residue_number:insert_code:atom_name:alt_loc`` keys,
joined with ``;`` in sorted order. An empty ``best_class``, with ``procrustes``
-1, means MetalCoord listed no non-sandwich class with a fit; tests compare only
the ligand atoms and coordination numbers of such rows.

Run it with CCP4's Python, which provides MetalCoord and gemmi::

    ~/Applications/ccp4-9/bin/ccp4-python -I scripts/generate_metalcoord_fixtures.py \\
        tests/data tests/data/metalcoord_reference.tsv
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import logging
import re
import sys
import tempfile
from pathlib import Path

# gemmi, numpy and MetalCoord come from CCP4's Python and are imported where
# they are used, so the tests can load the selection logic without them.

METALCOORD_VERSION = "0.2.7"
DISTANCE_THRESHOLD = "0.5"
PROCRUSTES_THRESHOLD = "0.3"
COMMAND = (
    "metalCoord --no-progress stats -l <residue> -p <fixture> -o <json> "
    f"-d {DISTANCE_THRESHOLD} -t {PROCRUSTES_THRESHOLD}"
)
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
COLUMNS = (
    "fixture",
    "chain",
    "residue_name",
    "residue_number",
    "insert_code",
    "alt_loc",
    "metal_atom",
    "ligands",
    "coordination",
    "initial_coordination",
    "best_class",
    "procrustes",
    "cleaned",
)

# find_classes_from_structures logs each site's candidate count before it tries
# clean_the_farthest; the JSON report holds only the count after it.
STRUCTURE_MESSAGE = re.compile(
    r"^Structure for (?P<metal>\S+) - (?P<chain>\S*) - (?P<residue>\S+) - (?P<number>-?\d+) "
    r"found\. Coordination number: (?P<count>\d+)\."
)

SiteKey = tuple[str, str, str, int]


class GeneratorError(Exception):
    """Raised when MetalCoord's results cannot be recorded faithfully."""


class MessageCapture(logging.Handler):
    """Collect the messages of MetalCoord's logger."""

    def __init__(self) -> None:
        super().__init__()
        self.messages: list[str] = []

    def emit(self, record: logging.LogRecord) -> None:
        self.messages.append(record.getMessage())


def sha256(path: Path) -> str:
    """Return the hex SHA-256 digest of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blank(value: str) -> str:
    """Map gemmi's and MetalCoord's spellings of a blank code to an empty string."""
    value = value.replace("\x00", "").strip()
    return "" if value == "." else value


def metal_atoms(path: Path) -> set[tuple[str, str, int, str, str]]:
    """Return (chain, residue name, number, insert code, atom name) of each metal atom.

    Like MetalCoord, only the first model is read.
    """
    import gemmi  # type: ignore[import-not-found]

    structure = gemmi.read_structure(str(path))
    return {
        (chain.name, residue.name, residue.seqid.num, blank(residue.seqid.icode), atom.name)
        for chain in structure[0]
        for residue in chain
        for atom in residue
        if atom.element.is_metal
    }


def run_metalcoord(residue: str, pdb: Path, output: Path) -> tuple[list[dict], list[str]]:
    """Run MetalCoord's stats command in-process and return its report and log messages."""
    import numpy as np  # type: ignore[import-not-found]
    from metalCoord.run import main_func  # type: ignore[import-not-found]

    logger = logging.getLogger("MetalCoord")
    capture = MessageCapture()
    logger.handlers = [capture]
    saved_argv = sys.argv
    sys.argv = [
        "metalCoord", "--no-progress", "stats", "-l", residue, "-p", str(pdb), "-o", str(output),
        "-d", DISTANCE_THRESHOLD, "-t", PROCRUSTES_THRESHOLD,
    ]  # fmt: skip
    # MetalCoord samples at most 2000 COD files per class with numpy's global
    # generator; a fixed seed makes the sample, and so the output, repeatable.
    np.random.seed(0)
    try:
        # main_func adds a handler that echoes every message to stdout.
        with contextlib.redirect_stdout(io.StringIO()):
            main_func()
    finally:
        logger.handlers = []
        sys.argv = saved_argv
    # main_func reports failures in a status file instead of raising.
    status = json.loads(Path(f"{output}.status.json").read_text(encoding="utf-8"))
    if status.get("status") != "Success":
        raise GeneratorError(
            f"MetalCoord failed on {residue} in {pdb.name}: {status.get('Reason', status)}"
        )
    report = json.loads(output.read_text(encoding="utf-8"))
    return report, capture.messages


def initial_counts(messages: list[str]) -> dict[SiteKey, int]:
    """Return the logged pre-cleaning coordination number of each site."""
    counts: dict[SiteKey, int] = {}
    for message in messages:
        match = STRUCTURE_MESSAGE.match(message)
        if match is None:
            continue
        key = (match["metal"], match["chain"], match["residue"], int(match["number"]))
        count = int(match["count"])
        # The message names no insert code or alt_loc, so two such sites would be indistinguishable.
        if counts.get(key, count) != count:
            raise GeneratorError(f"MetalCoord logged conflicting counts for {key}")
        counts[key] = count
    return counts


def atom_key(atom: dict) -> str:
    """Return the ``chain:residue_name:residue_number:insert_code:atom_name:alt_loc`` key."""
    if atom["symmetry"] != 0:
        raise GeneratorError(f"ligand atom from a symmetry copy has no key: {atom}")
    fields = (
        atom["chain"], atom["residue"], str(atom["sequence"]), blank(atom["icode"]),
        atom["name"], blank(atom["altloc"]),
    )  # fmt: skip
    return ":".join(fields)


def site_ligands(fixture: str, site: dict) -> tuple[list[str], int]:
    """Return the sorted ligand atom keys and coordination number of a site.

    :raises GeneratorError: When the site has no class entry, or its entries
        disagree on the ligand atoms or coordination number.
    """
    if not site["ligands"]:
        raise GeneratorError(f"{fixture}: MetalCoord reported no ligands for {site}")
    found = {
        (tuple(sorted(atom_key(bond["ligand"]) for bond in entry["base"] + entry["pdb"])),
         entry["coordination"])
        for entry in site["ligands"]
    }  # fmt: skip
    if len(found) != 1:
        raise GeneratorError(f"{fixture}: class entries disagree on the ligands of {site}")
    (ligands, coordination) = found.pop()
    return list(ligands), coordination


def select_class(site: dict) -> tuple[str, float]:
    """Return the best class and Procrustes distance of a site, or ``("", -1.0)``.

    Sandwich classes and entries with a negative distance (MetalCoord's
    no-class fallback) do not qualify.
    """
    candidates = [
        entry
        for entry in site["ligands"]
        if not entry["class"].startswith("sandwich") and entry["procrustes"] >= 0
    ]
    if not candidates:
        return "", -1.0
    # min keeps the first of equal distances, so ties go to MetalCoord's own order.
    best = min(candidates, key=lambda entry: entry["procrustes"])
    return best["class"], best["procrustes"]


def site_row(fixture: str, site: dict, counts: dict[SiteKey, int]) -> tuple[str, ...]:
    """Return the TSV row of one reported metal site."""
    ligands, coordination = site_ligands(fixture, site)
    best_class, procrustes = select_class(site)
    key = (site["metal"], site["chain"], site["residue"], site["sequence"])
    if key not in counts:
        raise GeneratorError(f"{fixture}: no logged coordination number for {key}")
    initial = counts[key]
    return (
        fixture,
        site["chain"],
        site["residue"],
        str(site["sequence"]),
        blank(site["icode"]),
        blank(site["altloc"]),
        site["metal"],
        ";".join(ligands),
        str(coordination),
        str(initial),
        best_class,
        f"{procrustes:.3f}",
        "1" if coordination < initial else "0",
    )


def fixture_rows(path: Path, scratch: Path) -> list[tuple[str, ...]]:
    """Run MetalCoord on every metal residue name of a fixture and return its rows."""
    expected = metal_atoms(path)
    if not expected:
        raise GeneratorError(f"{path.name} holds no metal atom")
    rows = []
    reported = set()
    for residue in sorted({name for _, name, _, _, _ in expected}):
        output = scratch / f"{path.stem}-{residue}.json"
        report, messages = run_metalcoord(residue, path, output)
        counts = initial_counts(messages)
        for site in report:
            rows.append(site_row(path.name, site, counts))
            reported.add(
                (site["chain"], site["residue"], site["sequence"], blank(site["icode"]),
                 site["metal"])
            )  # fmt: skip
    # Each metal atom must appear, or a site MetalCoord dropped would go unnoticed.
    missing = expected - reported
    if missing:
        raise GeneratorError(f"{path.name}: MetalCoord reported no site for {sorted(missing)}")
    return rows


def sort_key(row: tuple[str, ...]) -> tuple[str, str, int, str, str, str]:
    """Order rows by fixture, chain, residue number, insert code, metal atom and alt_loc."""
    return (row[0], row[1], int(row[3]), row[4], row[6], row[5])


def generate(data: Path, output: Path) -> None:
    """Write the reference TSV for the fixtures in ``data``."""
    import metalCoord  # type: ignore[import-not-found]

    if metalCoord.__version__ != METALCOORD_VERSION:
        raise GeneratorError(
            f"MetalCoord {metalCoord.__version__} is installed; the reference records "
            f"{METALCOORD_VERSION}"
        )
    paths = [data / name for name in FIXTURES]
    for path in paths:
        # MetalCoord downloads a four-character -p argument that is not a file.
        if not path.is_file():
            raise GeneratorError(f"missing fixture: {path}")
    rows: list[tuple[str, ...]] = []
    with tempfile.TemporaryDirectory() as scratch:
        for path in paths:
            rows.extend(fixture_rows(path, Path(scratch)))
    keys = [sort_key(row) for row in rows]
    if len(set(keys)) != len(keys):
        raise GeneratorError("MetalCoord reported a metal site more than once")
    rows.sort(key=sort_key)

    lines = [
        f"# MetalCoord version: {METALCOORD_VERSION}",
        f"# Command: {COMMAND}",
        *(f"# SHA-256 {path.name}: {sha256(path)}" for path in paths),
        "\t".join(COLUMNS),
        *("\t".join(row) for row in rows),
    ]
    with open(output, "w", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(lines) + "\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("data", type=Path, help="directory holding the fixture PDB files")
    parser.add_argument("output", type=Path, help="reference TSV to write")
    args = parser.parse_args(argv)
    try:
        generate(args.data, args.output)
    except GeneratorError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
