#!/usr/bin/env python3
"""Check a vallis-bio wheel's contents and an installed vallis.bio's linking.

Two subcommands, both stdlib only:

``manifest <wheel>``
    Inspect the archive: required files present, nothing forbidden (OpenEye
    libraries, anything of vallis-chem, vendored ``.libs`` directories, the
    namespace ``__init__``) and the ``structure_doctor`` console script declared.

``linking <package>``
    Inspect the installed package: its extensions import, every binary's search
    path holds the bare loader directory and nothing outside the package, and
    no dependency is unresolved.
"""

from __future__ import annotations

import configparser
import fnmatch
import importlib
import re
import subprocess
import sys
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

PACKAGE = "vallis.bio"
DIST_NAME = "vallis_bio"
ENTRY_POINT = "structure_doctor = vallis.bio.health.cli:main"

_PKG_DIR = "vallis/bio"
_NON_BINARY = [
    "__init__.py", "py.typed",
    "health/__init__.py", "health/cli/__init__.py",
    "health/cli/__main__.py",
    "annotation/__init__.py", "annotation/fetch.py",
    "density/__init__.py",
    "_health.py", "_annotation.py", "_density.py", "_build_info.py",
]  # fmt: skip
_OPENEYE_NAME = re.compile(r"^(lib)?oe[a-z0-9]*([-.][0-9][0-9.]*)?\.(so|dylib|dll)(\.[0-9.]+)?$")
# auditwheel grafts libgomp into the top-level vallis_bio.libs/ because it is not
# on the manylinux whitelist; it is the one vendored library the wheel may carry.
# The archive also holds an entry for the directory itself, hence the empty name.
_GRAFTED_LIBGOMP = re.compile(r"^vallis_bio\.libs/(libgomp-[A-Za-z0-9]+\.so(\.[0-9]+)*)?$")
_EXTENSION_NAME = re.compile(r"^_(\w+)_ext\.")


def library_name(platform_tag: str) -> str:
    """Return the shared library file name the platform tag implies.

    :param platform_tag: Wheel platform tag, for example ``macosx_11_0_arm64``.
    :returns: ``vallis_bio.dll``, ``libvallis_bio.dylib`` or ``libvallis_bio.so``.
    """
    if platform_tag.startswith("win"):
        return "vallis_bio.dll"
    if platform_tag.startswith("macosx"):
        return "libvallis_bio.dylib"
    return "libvallis_bio.so"


def required_paths(platform_tag: str) -> list[str]:
    """Return the archive paths and ``fnmatch`` patterns a wheel must contain.

    :param platform_tag: Wheel platform tag.
    :returns: Exact paths and glob patterns, one per required file.
    """
    paths = [f"{_PKG_DIR}/{name}" for name in _NON_BINARY]
    paths.append(f"{_PKG_DIR}/_health_ext.*")
    paths.append(f"{_PKG_DIR}/_annotation_ext.*")
    paths.append(f"{_PKG_DIR}/_density_ext.*")
    paths.append(f"{_PKG_DIR}/{library_name(platform_tag)}")
    return paths


def forbidden_paths(names: list[str]) -> list[str]:
    """Return the archive names that break a packaging rule.

    :param names: Archive member names.
    :returns: One ``forbidden: <name>`` entry per offending name.
    """
    problems = []
    for name in names:
        parts = name.split("/")
        directories = parts[:-1]
        # Case-insensitive so a capitalised OpenEye/ directory cannot slip through.
        lowered = [d.lower() for d in directories]
        forbidden = (
            name == "vallis/__init__.py"
            or "openeye" in lowered
            or name.startswith("vallis/chem/")
            or "vallis_chem" in parts[-1]
            or (
                any(d.endswith(".libs") or d == ".dylibs" for d in directories)
                and _GRAFTED_LIBGOMP.match(name) is None
            )
            or _OPENEYE_NAME.match(parts[-1]) is not None
        )
        if forbidden:
            problems.append(f"forbidden: {name}")
    return problems


def _platform_tag(wheel: Path) -> str:
    """Return the platform tag a wheel's file name carries.

    :param wheel: Path to the ``.whl`` file.
    :returns: The last dash-separated field, for example ``macosx_11_0_arm64``.
    """
    return wheel.name.removesuffix(".whl").split("-")[-1]


def _declares_entry_point(text: str) -> bool:
    """Return whether an ``entry_points.txt`` text declares :data:`ENTRY_POINT`.

    :raises configparser.Error: When the text cannot be parsed.
    """
    parser = configparser.ConfigParser(delimiters=("=",))
    parser.optionxform = str  # type: ignore[assignment,method-assign]  # keep case
    parser.read_string(text)
    key, value = (part.strip() for part in ENTRY_POINT.split("=", 1))
    return parser.get("console_scripts", key, fallback=None) == value


def check_manifest(wheel: Path) -> list[str]:
    """Check a wheel archive against the packaging rules.

    :param wheel: Path to the ``.whl`` file; its name carries the platform tag.
    :returns: Problems found, empty when the wheel passes. A wheel that cannot
        be opened or read yields that single problem.
    """
    tag = _platform_tag(wheel)
    if not wheel.is_file():
        return [f"wheel: {wheel}: not found"]
    try:
        with zipfile.ZipFile(wheel) as archive:
            names = archive.namelist()
            entry_points = ""
            decode_error = None
            for name in names:
                if name.endswith(".dist-info/entry_points.txt"):
                    try:
                        entry_points = archive.read(name).decode("utf-8")
                    except UnicodeDecodeError as error:
                        # Reported with the other problems, not raised, so one
                        # bad file does not hide a missing or forbidden path.
                        decode_error = error
    except zipfile.BadZipFile:
        return [f"wheel: {wheel}: not a zip file"]
    except OSError as error:
        return [f"wheel: {wheel}: {error.strerror or error}"]
    problems = [
        f"missing: {pattern}"
        for pattern in required_paths(tag)
        if not any(fnmatch.fnmatchcase(name, pattern) for name in names)
    ]
    problems += forbidden_paths(names)
    if decode_error is not None:
        problems.append(f"entry-point: entry_points.txt is not UTF-8: {decode_error}")
        return problems
    try:
        declared = _declares_entry_point(entry_points)
    except configparser.Error as error:
        problems.append(f"entry-point: entry_points.txt is malformed: {error}")
    else:
        if not declared:
            problems.append(f"entry-point: {ENTRY_POINT} not declared")
    return problems


def rpath_problems(entries: list[str], origin: str) -> list[str]:
    """Return the search-path problems of one binary.

    Every entry must start with ``origin``, and ``origin`` itself must be an
    entry: the package's binaries load each other from their own directory.

    :param entries: RPATH or RUNPATH entries.
    :param origin: ``$ORIGIN`` on Linux, ``@loader_path`` on macOS.
    :returns: The offending entries, then ``no bare <origin> entry`` when
        ``origin`` is not one of them.
    """
    problems = [entry for entry in entries if not entry.startswith(origin)]
    if origin not in entries:
        problems.append(f"no bare {origin} entry")
    return problems


def _run(command: list[str]) -> str:
    """Run a tool and return its stdout, raising ``RuntimeError`` when it cannot run."""
    try:
        result = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as error:
        raise RuntimeError(f"{command[0]} unavailable: {error}") from error
    if result.returncode != 0:
        raise RuntimeError(f"{' '.join(command)} failed: {result.stderr.strip()}")
    return result.stdout


def _linux_rpaths(binary: Path) -> list[str]:
    entries = []
    for line in _run(["readelf", "-d", str(binary)]).splitlines():
        if "(RPATH)" in line or "(RUNPATH)" in line:
            match = re.search(r"\[(.*)\]", line)
            if match:
                entries += [e for e in match.group(1).split(":") if e]
    return entries


def _linux_not_found(binary: Path) -> list[str]:
    return [
        line.split("=>")[0].strip()
        for line in _run(["ldd", str(binary)]).splitlines()
        if "not found" in line
    ]


def _macos_rpaths(binary: Path) -> list[str]:
    entries = []
    lines = _run(["otool", "-l", str(binary)]).splitlines()
    for index, line in enumerate(lines):
        if line.strip() == "cmd LC_RPATH":
            for follow in lines[index + 1 : index + 4]:
                match = re.match(r"\s*path (.*) \(offset \d+\)", follow)
                if match:
                    entries.append(match.group(1))
                    break
    return entries


def _macos_absolute(binary: Path) -> list[str]:
    paths = []
    for line in _run(["otool", "-L", str(binary)]).splitlines()[1:]:
        path = line.strip().split(" (")[0]
        if path.startswith("/") and not path.startswith(("/usr/lib/", "/System/")):
            paths.append(path)
    return paths


@dataclass
class LinkingReport:
    """The outcome of :func:`check_linking`.

    :param problems: Problems found, empty when the package passes.
    :param checks: Checks attempted: one per module import, one per binary
        search-path check and one per binary dependency check.
    :param notes: Remarks that are not problems, such as skipped checks.
    """

    problems: list[str] = field(default_factory=list)
    checks: int = 0
    notes: list[str] = field(default_factory=list)


def _is_editable(package_dir: Path) -> bool:
    """Return whether the package is a source checkout's editable install."""
    return (package_dir.parents[1] / "pyproject.toml").is_file()


def check_linking(package: str) -> LinkingReport:
    """Check an installed package's extensions and shared libraries.

    The search-path checks are skipped for an editable install (a source
    checkout, recognised by ``pyproject.toml`` two levels above the package),
    whose binaries legitimately carry absolute build paths; the report says so
    in a note.

    :param package: Dotted package name, for example ``vallis.bio``.
    :returns: The problems found, the number of checks attempted and any notes.
    """
    report = LinkingReport()
    problems = report.problems
    report.checks += 1
    try:
        module = importlib.import_module(package)
    except Exception as error:
        problems.append(f"import: {package}: {error}")
        return report
    package_dir = Path(next(iter(module.__path__)))

    extensions = sorted({
        match.group(1)
        for path in package_dir.glob("_*_ext.*")
        if (match := _EXTENSION_NAME.match(path.name))
    })  # fmt: skip
    for name in extensions:
        module_name = f"{package}._{name}"
        report.checks += 1
        try:
            importlib.import_module(module_name)
        except Exception as error:
            problems.append(f"import: {module_name}: {error}")

    if sys.platform.startswith("win"):
        return report
    linux = sys.platform.startswith("linux")
    macos = sys.platform == "darwin"
    editable = _is_editable(package_dir)
    if editable and (linux or macos):
        report.notes.append("editable install: search-path checks skipped")
    binaries = sorted([*package_dir.glob("*.so"), *package_dir.glob("*.dylib")])
    # A check counts once its tool is invoked, so a tool failure still counts.
    for binary in binaries:
        try:
            if linux:
                if not editable:
                    report.checks += 1
                    problems += [
                        f"bad-rpath: {binary.name}: {entry}"
                        for entry in rpath_problems(_linux_rpaths(binary), "$ORIGIN")
                    ]
                report.checks += 1
                problems += [f"not-found: {binary.name}: {lib}" for lib in _linux_not_found(binary)]
            elif macos and not editable:
                report.checks += 1
                problems += [
                    f"bad-rpath: {binary.name}: {entry}"
                    for entry in rpath_problems(_macos_rpaths(binary), "@loader_path")
                ]
                report.checks += 1
                problems += [f"absolute: {binary.name}: {path}" for path in _macos_absolute(binary)]
        except RuntimeError as error:
            problems.append(f"tool: {binary.name}: {error}")
    return report


def main(argv: list[str] | None = None) -> int:
    """Run the checker from the command line.

    :param argv: Arguments after the program name; defaults to ``sys.argv[1:]``.
    :returns: 0 when every check passes, 1 on problems, 2 on a usage error.
    """
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2 or args[0] not in ("manifest", "linking"):
        print("usage: check_wheel.py manifest <wheel> | linking <package>", file=sys.stderr)
        return 2
    command, target = args
    notes: list[str] = []
    if command == "manifest":
        problems = check_manifest(Path(target))
        total = 0
        if not problems:
            total = len(required_paths(_platform_tag(Path(target)))) + 2
    else:
        report = check_linking(target)
        problems, total, notes = report.problems, report.checks, report.notes
    for note in notes:
        print(f"note: {note}")
    for problem in problems:
        print(problem)
    if problems:
        print(f"failed: {len(problems)} problems")
        return 1
    print(f"ok: {total} checks")
    return 0


if __name__ == "__main__":
    sys.exit(main())
