"""Generate the MetalCoord reference tables for the metal coordination checks.

The inputs are MetalCoord's ``ideal.csv`` (ideal polyhedra) and ``classes.zip``
(member ``classes.csv``, one row per metal-ligand contact in COD structures),
from the data directory of the installed ``metalCoord`` 0.2.7 package. The
output is a C++ source file holding ``constexpr`` tables of:

- the ideal points of every class with coordination 2 to 9 that is not a
  sandwich class, in ``ideal.csv`` order, translated so the metal is at the
  origin;
- the metal-ligand distance modes of each (metal, class, ligand element) and
  each (metal, ligand element) group for the scoped metals and the ligand
  elements N, O, S, Cl, Br, and I, from MetalCoord's own
  ``metalCoord.analysis.cluster.modes``, dropping groups with fewer than 30
  distances;
- the classes and coordination numbers held by at least 5% of each scoped
  metal's COD sites, keeping only classes that have ideal points;
- gemmi's covalent radius of every element.

A COD site is one (``Metal``, ``File``) pair of ``classes.csv``. MetalCoord's
data and gemmi's radii are MPL-2.0, so the output carries an MPL-2.0 notice.

Run it with CCP4's Python, which provides MetalCoord, gemmi, numpy, and pandas::

    ~/Applications/ccp4-9/bin/ccp4-python -I scripts/generate_metal_coordination.py \\
        <metalCoord data dir> src/StructureHealth/data/metalcoord_reference.cpp

The output is already clang-format clean; the tables are kept one row per
line inside ``clang-format off`` regions.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

# gemmi, numpy, pandas and MetalCoord come from CCP4's Python and are imported
# where they are used, so mypy and the project's tests can load this module
# without them. The syntax stays compatible with CCP4's Python 3.9.

METALCOORD_VERSION = "0.2.7"
SCOPED_METALS = ("Na", "K", "Mg", "Ca", "Mn", "Fe", "Co", "Ni", "Cu", "Zn")
LIGAND_ELEMENTS = ("N", "O", "S", "Cl", "Br", "I")
MIN_COORDINATION = 2
MAX_COORDINATION = 9
# MetalCoord's min_sample_size: smaller groups get no distance statistics.
MIN_SAMPLE_SIZE = 30
MIN_FRACTION = 0.05
MAX_ATOMIC_NUMBER = 118
OUTPUT_PATH = "src/StructureHealth/data/metalcoord_reference.cpp"


class GeneratorError(Exception):
    """Raised when MetalCoord's data cannot be converted faithfully."""


@dataclass(frozen=True)
class IdealPoint:
    """One point of an ideal polyhedron; index 0 is the metal."""

    class_name: str
    coordination: int
    index: int
    x: float
    y: float
    z: float


@dataclass(frozen=True)
class Mode:
    """One mode of a distance group; ``class_name`` is "" for the all-class group."""

    metal: str
    class_name: str
    element: str
    mode: int
    mean: float
    std_dev: float
    count: int


@dataclass(frozen=True)
class ClassFraction:
    """The fraction of a metal's sites in one class."""

    metal: str
    class_name: str
    coordination: int
    fraction: float


@dataclass(frozen=True)
class CoordinationFraction:
    """The fraction of a metal's sites with one coordination number."""

    metal: str
    coordination: int
    fraction: float


def is_fitted_class(class_name: str, coordination: int) -> bool:
    """Return whether the C++ checks fit this class: CN 2 to 9 and not a sandwich."""
    return (
        not class_name.startswith("sandwich")
        and MIN_COORDINATION <= coordination <= MAX_COORDINATION
    )


def ideal_points(text: str) -> list[IdealPoint]:
    """Return the points of the fitted classes from the text of ``ideal.csv``."""
    rows: dict[str, list[dict[str, str]]] = {}
    previous = ""
    for row in csv.DictReader(io.StringIO(text)):
        name = row["Class"]
        # A class split across the file would make "file order" ambiguous.
        if name != previous and name in rows:
            raise GeneratorError(f"ideal.csv lists class {name!r} in two places")
        rows.setdefault(name, []).append(row)
        previous = name
    points: list[IdealPoint] = []
    for name, class_rows in rows.items():
        coordination = len(class_rows) - 1
        if not is_fitted_class(name, coordination):
            continue
        # MetalCoord's procrustes fit subtracts the metal's position (point 0) from both point
        # sets before fitting, and not every class has its metal at the origin: ``pyramid``
        # puts it at (0, 0.2887, 0.2887). Translating here gives the C++ fit the same points.
        origin = [float(class_rows[0][axis]) for axis in ("X", "Y", "Z")]
        for index, row in enumerate(class_rows):
            points.append(
                IdealPoint(
                    class_name=name,
                    coordination=coordination,
                    index=index,
                    x=float(row["X"]) - origin[0],
                    y=float(row["Y"]) - origin[1],
                    z=float(row["Z"]) - origin[2],
                )
            )
    return points


def read_contacts(archive: bytes) -> Any:
    """Return the scoped metals' rows of ``classes.csv`` as a pandas DataFrame."""
    import pandas as pd  # type: ignore[import-untyped]

    with zipfile.ZipFile(io.BytesIO(archive)) as bundle, bundle.open("classes.csv") as member:
        # keep_default_na=False, as MetalCoord reads it: element symbols are never missing values.
        frame = pd.read_csv(
            member,
            usecols=["Metal", "Class", "Ligand", "Distance", "Coordination", "File"],
            keep_default_na=False,
        )
    return frame[frame["Metal"].isin(SCOPED_METALS)]


def site_table(contacts: Any) -> Any:
    """Return one row per site (``Metal``, ``File``) with its class and coordination."""
    grouped = contacts.groupby(["Metal", "File"], sort=True)
    counts = grouped.agg(classes=("Class", "nunique"), coordinations=("Coordination", "nunique"))
    mixed = counts[(counts["classes"] > 1) | (counts["coordinations"] > 1)]
    if len(mixed) > 0:
        metal, file = mixed.index[0]
        raise GeneratorError(f"site {metal} {file} has more than one class or coordination")
    return grouped.agg(Class=("Class", "first"), Coordination=("Coordination", "first"))


def class_fractions(sites: Any, ideal_coordinations: dict[str, int]) -> list[ClassFraction]:
    """Return the fitted classes held by at least 5% of each scoped metal's sites.

    :param sites: One row per site, from :func:`site_table`.
    :param ideal_coordinations: The coordination of each class in the ideal points table.
    :returns: The kept classes, by metal and then by decreasing fraction.
    :raises GeneratorError: When a class has more than one coordination, or a coordination that
        differs from its ideal polyhedron's.
    """
    result: list[ClassFraction] = []
    for metal in SCOPED_METALS:
        metal_sites = sites.loc[metal]
        total = len(metal_sites)
        found: list[ClassFraction] = []
        for name, group in metal_sites.groupby("Class", sort=True):
            coordinations = sorted(set(group["Coordination"].tolist()))
            if len(coordinations) != 1:
                raise GeneratorError(f"{metal} class {name!r} has coordinations {coordinations}")
            coordination = int(coordinations[0])
            ideal_coordination = ideal_coordinations.get(name)
            if ideal_coordination is not None and ideal_coordination != coordination:
                raise GeneratorError(
                    f"{metal} class {name!r} has coordination {coordination} in classes.csv "
                    f"but {ideal_coordination} in ideal.csv"
                )
            fraction = len(group) / total
            # The threshold is judged against all of the metal's sites before the classes the
            # C++ checks cannot fit are dropped. A class with no ideal polyhedron (K's
            # trigonal-prism2, for one) can never be fitted, so it cannot be expected either.
            if fraction >= MIN_FRACTION and ideal_coordination is not None:
                found.append(ClassFraction(metal, name, coordination, fraction))
        found.sort(key=lambda item: (-item.fraction, item.class_name))
        result.extend(found)
    return result


def coordination_fractions(sites: Any) -> list[CoordinationFraction]:
    """Return the coordination numbers 2 to 9 held by at least 5% of each metal's sites."""
    result: list[CoordinationFraction] = []
    for metal in SCOPED_METALS:
        metal_sites = sites.loc[metal]
        total = len(metal_sites)
        counts = metal_sites["Coordination"].value_counts()
        for coordination in sorted(int(value) for value in counts.index):
            fraction = int(counts[coordination]) / total
            if fraction >= MIN_FRACTION and MIN_COORDINATION <= coordination <= MAX_COORDINATION:
                result.append(CoordinationFraction(metal, coordination, fraction))
    return result


def distance_modes(contacts: Any) -> list[Mode]:
    """Return the distance modes of every group with at least 30 distances."""
    import numpy as np  # type: ignore[import-not-found]
    from metalCoord.analysis.cluster import modes  # type: ignore[import-not-found]

    result: list[Mode] = []
    for metal in SCOPED_METALS:
        metal_contacts = contacts[
            (contacts["Metal"] == metal) & (contacts["Ligand"].isin(LIGAND_ELEMENTS))
        ]
        groups: list[tuple[str, Any]] = [("", metal_contacts)]
        groups += list(metal_contacts.groupby("Class", sort=True))
        for class_name, class_contacts in groups:
            for element in LIGAND_ELEMENTS:
                # Distances keep their order in classes.csv; the mixture fit is seeded, so the
                # result is reproducible for the same input.
                distances = class_contacts.loc[
                    class_contacts["Ligand"] == element, "Distance"
                ].to_numpy(dtype=np.float64)
                if len(distances) < MIN_SAMPLE_SIZE:
                    continue
                # Row 0 holds the means in increasing order, row 1 their standard deviations.
                means, std_devs = modes(distances)
                for index in range(len(means)):
                    result.append(
                        Mode(
                            metal=metal,
                            class_name=class_name,
                            element=element,
                            mode=index,
                            mean=float(means[index]),
                            std_dev=float(std_devs[index]),
                            count=len(distances),
                        )
                    )
    return result


def gemmi_radii() -> tuple[str, list[tuple[str, float]]]:
    """Return gemmi's version and its covalent radius of every element, by atomic number."""
    import gemmi  # type: ignore[import-not-found]

    radii = [
        (gemmi.Element(number).name, float(gemmi.Element(number).covalent_r))
        for number in range(1, MAX_ATOMIC_NUMBER + 1)
    ]
    return gemmi.__version__, radii


def quote(text: str) -> str:
    """Return a C++ string literal for a class or element name."""
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def number(value: float) -> str:
    """Format a float with fixed precision so the output is byte-stable."""
    return f"{value:.6f}"


def emit_table(type_name: str, array_name: str, entries: list[str]) -> list[str]:
    """Emit one ``constexpr std::array`` definition, one row per line."""
    if not entries:
        raise GeneratorError(f"{array_name} would be empty")
    lines = [
        "// clang-format off",
        f"constexpr std::array<{type_name}, {len(entries)}> {array_name}{{{{",
    ]
    lines.extend(f"    {entry}," for entry in entries)
    lines += ["}};", "// clang-format on", ""]
    return lines


def accessor(row_type: str, function: str, array: str) -> list[str]:
    """Emit the accessor that returns a view of one table."""
    line = f"RowSpan<{row_type}> {function}() {{ return {{{array}.data(), {array}.size()}}; }}"
    if len(line) <= 100:
        return [line, ""]
    # clang-format's ColumnLimit is 100; this is the layout it gives a longer accessor.
    return [
        f"RowSpan<{row_type}> {function}() {{",
        f"    return {{{array}.data(), {array}.size()}};",
        "}",
        "",
    ]


def render(
    gemmi_version: str,
    ideal_sha256: str,
    classes_sha256: str,
    points: list[IdealPoint],
    modes: list[Mode],
    classes: list[ClassFraction],
    coordinations: list[CoordinationFraction],
    radii: list[tuple[str, float]],
) -> str:
    """Render the generated C++ source file."""
    point_rows = [
        f"{{{quote(p.class_name)}, {p.coordination}, {p.index}, "
        f"{number(p.x)}, {number(p.y)}, {number(p.z)}}}"
        for p in points
    ]
    mode_rows = [
        f"{{{quote(m.metal)}, {quote(m.class_name)}, {quote(m.element)}, {m.mode}, "
        f"{number(m.mean)}, {number(m.std_dev)}, {m.count}}}"
        for m in modes
    ]
    class_rows = [
        f"{{{quote(c.metal)}, {quote(c.class_name)}, {c.coordination}, {number(c.fraction)}}}"
        for c in classes
    ]
    coordination_rows = [
        f"{{{quote(c.metal)}, {c.coordination}, {number(c.fraction)}}}" for c in coordinations
    ]
    radius_rows = [f"{{{quote(element)}, {number(radius)}}}" for element, radius in radii]

    lines = [
        "// MetalCoord reference data for the metal coordination checks: ideal polyhedra,",
        "// metal-ligand distance modes, generic expectations, and covalent radii.",
        "//",
        "// Generated by scripts/generate_metal_coordination.py. Do not edit by hand.",
        "//",
        "// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.",
        "// If a copy of the MPL was not distributed with this file, You can obtain one at",
        "// https://mozilla.org/MPL/2.0/.",
        "//",
        f"// MetalCoord version: {METALCOORD_VERSION}",
        f"// gemmi version: {gemmi_version}",
        f"// Source SHA-256 ideal.csv: {ideal_sha256}",
        f"// Source SHA-256 classes.zip: {classes_sha256}",
        "// Reference: Babai, K. et al. (2024). MetalCoord. Acta Cryst. D80.",
        "// Command (one command, run from the repository root):",
        "//   ccp4-python scripts/generate_metal_coordination.py <metalCoord data dir>",
        f"//       {OUTPUT_PATH}",
        "",
        '#include "data/metalcoord_reference.h"',
        "",
        "#include <array>",
        "",
        "namespace Vallis::StructureHealth::data {",
        "namespace {",
        "",
    ]
    lines += emit_table("IdealClassPoint", "IDEAL_CLASS_POINTS", point_rows)
    lines += emit_table("DistanceMode", "DISTANCE_MODES", mode_rows)
    lines += emit_table("GenericClass", "GENERIC_CLASSES", class_rows)
    lines += emit_table("GenericCoordination", "GENERIC_COORDINATIONS", coordination_rows)
    lines += emit_table("CovalentRadius", "COVALENT_RADII", radius_rows)
    lines += ["} // namespace", ""]
    lines += accessor("IdealClassPoint", "ideal_class_points", "IDEAL_CLASS_POINTS")
    lines += accessor("DistanceMode", "distance_modes", "DISTANCE_MODES")
    lines += accessor("GenericClass", "generic_classes", "GENERIC_CLASSES")
    lines += accessor("GenericCoordination", "generic_coordinations", "GENERIC_COORDINATIONS")
    lines += accessor("CovalentRadius", "covalent_radii", "COVALENT_RADII")
    lines += [
        f"const char* metalcoord_version() {{ return {quote(METALCOORD_VERSION)}; }}",
        "",
        "} // namespace Vallis::StructureHealth::data",
        "",
    ]
    return "\n".join(lines)


def generate(data_dir: Path) -> str:
    """Read MetalCoord's data directory and return the generated C++ source.

    Each input is read once as bytes so that the recorded SHA-256 describes exactly the data that
    was parsed.
    """
    import metalCoord  # type: ignore[import-not-found]

    if metalCoord.__version__ != METALCOORD_VERSION:
        raise GeneratorError(
            f"metalCoord {metalCoord.__version__} is installed; the tables are defined for "
            f"{METALCOORD_VERSION}"
        )
    try:
        ideal = (data_dir / "ideal.csv").read_bytes()
        archive = (data_dir / "classes.zip").read_bytes()
    except OSError as error:
        raise GeneratorError(str(error)) from error
    contacts = read_contacts(archive)
    sites = site_table(contacts)
    points = ideal_points(ideal.decode("utf-8"))
    ideal_coordinations = {point.class_name: point.coordination for point in points}
    gemmi_version, radii = gemmi_radii()
    return render(
        gemmi_version=gemmi_version,
        ideal_sha256=hashlib.sha256(ideal).hexdigest(),
        classes_sha256=hashlib.sha256(archive).hexdigest(),
        points=points,
        modes=distance_modes(contacts),
        classes=class_fractions(sites, ideal_coordinations),
        coordinations=coordination_fractions(sites),
        radii=radii,
    )


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(
        description="Generate the MetalCoord reference tables from MetalCoord's data directory."
    )
    parser.add_argument("data_dir", type=Path, help="metalCoord package data directory")
    parser.add_argument("output", type=Path, help="path of the C++ file to write")
    args = parser.parse_args(argv)
    try:
        text = generate(args.data_dir)
    except GeneratorError as error:
        print(f"generate_metal_coordination: {error}", file=sys.stderr)
        return 1
    # Fixed LF endings keep the output byte-identical on Windows.
    with open(args.output, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
