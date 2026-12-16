"""Generate the FreeSASA reference files for the buried hydrogen-bond tests.

Two outputs, both under ``tests/data``:

``freesasa_protor_reference.csv``
    Per-atom solvent-accessible areas of the assessed polar atoms of 1crn and
    1A6M. Each structure is filtered first: ATOM records of the 20 standard
    residues only (no HETATM, so no waters, heme or sulfate), no hydrogens, and
    alternate locations blank or A only. FreeSASA then runs on the filtered
    file with its default ProtOr classifier, a 1.4 A probe, and Lee & Richards
    at 100 slices per atom.

``freesasa_protor_radii.csv``
    FreeSASA's ProtOr radius for every atom of the 20 standard residues in
    FreeSASA's built-in ProtOr table, read from ``lib/src/classifier_protor.c``
    of the FreeSASA 2.2.1 source distribution and checked against the
    installed classifier.

Run it in a throwaway virtual environment, with FreeSASA 2.2.1 installed from
its source tarball once the tarball's SHA-256 matches
5630e65d619cf6a062028d7c6297afe8c5b18c677c75f1c32a0938399f4f6850::

    curl -fLO https://files.pythonhosted.org/packages/source/f/freesasa/freesasa-2.2.1.tar.gz
    shasum -a 256 freesasa-2.2.1.tar.gz
    uv venv /tmp/fsvenv && uv pip install -p /tmp/fsvenv/bin/python freesasa-2.2.1.tar.gz
    tar xzf freesasa-2.2.1.tar.gz
    /tmp/fsvenv/bin/python -I scripts/generate_freesasa_reference.py \\
        --protor-source freesasa-2.2.1/lib/src/classifier_protor.c
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import tempfile
from importlib import metadata
from pathlib import Path

import freesasa  # type: ignore[import-not-found]

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data"
STRUCTURES = ("1crn.pdb", "1A6M.pdb")
FREESASA_VERSION = "2.2.1"
N_SLICES = 100
PROBE_RADIUS = 1.4

STANDARD_RESIDUES = (
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
)  # fmt: skip

# The spec's roles table: backbone atoms of every residue, then side chains.
BACKBONE_POLAR = ("N", "O", "OXT")
SIDE_CHAIN_POLAR = {
    "SER": ("OG",),
    "THR": ("OG1",),
    "TYR": ("OH",),
    "ASN": ("OD1", "ND2"),
    "GLN": ("OE1", "NE2"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
    "LYS": ("NZ",),
    "ARG": ("NE", "NH1", "NH2"),
    "TRP": ("NE1",),
    "HIS": ("ND1", "NE2"),
}


def is_assessed(residue: str, atom: str) -> bool:
    """Return whether the spec assesses this atom of a standard residue."""
    if atom == "N" and residue == "PRO":
        return False
    return atom in BACKBONE_POLAR or atom in SIDE_CHAIN_POLAR.get(residue, ())


def filter_structure(source: Path) -> list[str]:
    """Keep standard-residue ATOM records without hydrogens, altloc blank or A."""
    kept = []
    for line in source.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[17:20] not in STANDARD_RESIDUES or line[16] not in (" ", "A"):
            continue
        element = line[76:78].strip()
        name = line[12:16].strip()
        if element in ("H", "D") or (not element and name.startswith(("H", "D"))):
            continue
        kept.append(line)
    kept.append("END")
    return kept


def reference_rows(pdb: str) -> list[list[str]]:
    """Run FreeSASA on one filtered structure and return its assessed-atom rows."""
    lines = filter_structure(DATA / pdb)
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / pdb
        path.write_text("\n".join(lines) + "\n")
        structure = freesasa.Structure(str(path))
        result = freesasa.calc(
            structure,
            freesasa.Parameters(
                {
                    "algorithm": freesasa.LeeRichards,
                    "n-slices": N_SLICES,
                    "probe-radius": PROBE_RADIUS,
                }
            ),
        )
    rows = []
    for i in range(structure.nAtoms()):
        residue = structure.residueName(i).strip()
        atom = structure.atomName(i).strip()
        if not is_assessed(residue, atom):
            continue
        number = structure.residueNumber(i).strip()
        insert = number[-1] if number and not number[-1].isdigit() else ""
        number = number[:-1] if insert else number
        rows.append(
            [
                pdb,
                structure.chainLabel(i).strip(),
                number,
                insert,
                residue,
                atom,
                f"{structure.radius(i):.4f}",
                f"{result.atomArea(i):.4f}",
            ]
        )
    return rows


def protor_rows(source: Path) -> list[list[str]]:
    """Read FreeSASA's ProtOr table for the 20 standard residues."""
    text = source.read_text()
    classifier = freesasa.Classifier()
    rows = []
    for residue in STANDARD_RESIDUES:
        names = re.search(rf"protor_{residue}_atom_name\[\] = \{{([^}}]*)\}}", text)
        radii = re.search(rf"protor_{residue}_atom_radius\[\] = \{{([^}}]*)\}}", text)
        if names is None or radii is None:
            raise SystemExit(f"no ProtOr entry for {residue} in {source}")
        atom_names = [n.strip().strip('"') for n in names.group(1).split(",") if n.strip()]
        atom_radii = [float(r) for r in radii.group(1).split(",") if r.strip()]
        for atom, radius in sorted(zip(atom_names, atom_radii, strict=True)):
            if abs(classifier.radius(residue, atom) - radius) > 1e-9:
                raise SystemExit(f"{residue} {atom}: source and classifier disagree")
            rows.append([residue, atom, f"{radius:.2f}"])
    return rows


def write_csv(
    path: Path, header_lines: list[str], fields: list[str], rows: list[list[str]]
) -> None:
    """Write a CSV whose comment lines record how it was made."""
    with path.open("w", newline="") as handle:
        for line in header_lines:
            handle.write(f"# {line}\n")
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    """Write both reference files."""
    parser = argparse.ArgumentParser(description="Generate the FreeSASA reference files.")
    parser.add_argument(
        "--protor-source",
        type=Path,
        required=True,
        help="lib/src/classifier_protor.c from the FreeSASA 2.2.1 source distribution",
    )
    args = parser.parse_args(argv)
    installed = metadata.version("freesasa")
    if installed != FREESASA_VERSION:
        raise SystemExit(f"FreeSASA {FREESASA_VERSION} is required, found {installed}")

    area_rows = [row for pdb in STRUCTURES for row in reference_rows(pdb)]
    write_csv(
        DATA / "freesasa_protor_reference.csv",
        [
            f"FreeSASA {FREESASA_VERSION}, default ProtOr classifier, Lee & Richards, "
            f"{N_SLICES} slices per atom, probe {PROBE_RADIUS} A.",
            "Input: ATOM records of standard residues, no hydrogens, altloc blank or A.",
            "Made by scripts/generate_freesasa_reference.py.",
        ],
        ["pdb", "chain", "residue_number", "insert_code", "residue", "atom", "radius", "area"],
        area_rows,
    )
    radius_rows = protor_rows(args.protor_source)
    write_csv(
        DATA / "freesasa_protor_radii.csv",
        [
            f"FreeSASA {FREESASA_VERSION} built-in ProtOr radii, 20 standard residues.",
            "Made by scripts/generate_freesasa_reference.py from lib/src/classifier_protor.c.",
        ],
        ["residue", "atom", "radius"],
        radius_rows,
    )
    print(f"{len(area_rows)} area rows, {len(radius_rows)} radius rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
