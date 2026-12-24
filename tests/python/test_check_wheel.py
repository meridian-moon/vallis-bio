"""Tests for scripts/check_wheel.py, run on synthetic wheels."""

from __future__ import annotations

import configparser
import importlib.util
import os
import sys
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("check_wheel", ROOT / "scripts" / "check_wheel.py")
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
# @dataclass resolves string annotations through sys.modules, so the module
# must be registered before it executes.
sys.modules[SPEC.name] = check
SPEC.loader.exec_module(check)

COMPLETE = [
    "vallis/bio/__init__.py", "vallis/bio/py.typed",
    "vallis/bio/health/__init__.py", "vallis/bio/health/cli/__init__.py",
    "vallis/bio/health/cli/__main__.py",
    "vallis/bio/annotation/__init__.py", "vallis/bio/annotation/fetch.py",
    "vallis/bio/density/__init__.py",
    "vallis/bio/_health.py", "vallis/bio/_annotation.py", "vallis/bio/_density.py",
    "vallis/bio/_build_info.py",
    "vallis/bio/_health_ext.abi3.so", "vallis/bio/_annotation_ext.abi3.so",
    "vallis/bio/_density_ext.abi3.so",
    "vallis/bio/libvallis_bio.dylib",
]  # fmt: skip
MAC = "vallis_bio-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
WIN = "vallis_bio-0.1.0-cp311-abi3-win_amd64.whl"
ENTRY_POINTS = "[console_scripts]\nstructure_doctor = vallis.bio.health.cli:main\n"


def make(tmp_path: Path, name: str, files: list[str], entry_points: str = ENTRY_POINTS) -> Path:
    """Write a synthetic wheel holding ``files`` and return its path."""
    wheel = tmp_path / name
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in files:
            archive.writestr(file, "")
        archive.writestr("vallis_bio-0.1.0.dist-info/entry_points.txt", entry_points)
    return wheel


def test_complete_wheel_passes(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE)) == []


def test_missing_library_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith(".dylib")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/bio/libvallis_bio.dylib"
    ]


def test_missing_fetch_module_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith("annotation/fetch.py")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/bio/annotation/fetch.py"
    ]


@pytest.mark.parametrize(
    ("member", "pattern"),
    [
        ("vallis/bio/density/__init__.py", "vallis/bio/density/__init__.py"),
        ("vallis/bio/_density.py", "vallis/bio/_density.py"),
        ("vallis/bio/_density_ext.abi3.so", "vallis/bio/_density_ext.*"),
    ],
)
def test_missing_density_file_is_reported(tmp_path, member, pattern):
    files = [f for f in COMPLETE if f != member]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [f"missing: {pattern}"]


def test_windows_complete_wheel_passes(tmp_path):
    files = [
        f.replace(".abi3.so", ".pyd").replace("libvallis_bio.dylib", "vallis_bio.dll")
        for f in COMPLETE
    ]
    assert check.check_manifest(make(tmp_path, WIN, files)) == []


@pytest.mark.parametrize(
    "extra",
    [
        "vallis/__init__.py", "vallis/chem/libvallis_chem.dylib", "vallis/bio/libvallis_chem.so",
        "vallis/bio/vallis_chem.dll", "vallis/chem/__init__.py",
        "vallis/bio/liboechem-4.3.0.so", "vallis/bio/oechem-4.3.0.dll",
        "vallis/bio/liboechem.so", "vallis/bio/oechem.dll", "vallis/bio/liboesystem.dylib",
        "openeye/libs/x/liboesystem.dylib", "vallis/bio/openeye/libs/libgeneric.dylib",
        "openeye/libs/x/runtime.dll", "vallis_bio.libs/libz-123.so.1",
        "vallis/bio/.dylibs/libfoo.dylib", "vallis/bio/OpenEye/libs/x.dylib",
    ],
)  # fmt: skip
def test_forbidden_files_are_reported(tmp_path, extra):
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == [f"forbidden: {extra}"]


def test_forbidden_paths_allows_grafted_libgomp():
    assert check.forbidden_paths(["vallis_bio.libs/libgomp-a34b3233.so.1.0.0"]) == []
    assert check.forbidden_paths(["vallis_bio.libs/libgomp-a34b3233.so.1"]) == []


def test_forbidden_paths_allows_the_directory_entry_auditwheel_writes():
    names = ["vallis_bio.libs/", "vallis_bio.libs/libgomp-a34b3233.so.1.0.0"]
    assert check.forbidden_paths(names) == []


@pytest.mark.parametrize(
    "name",
    [
        "vallis_bio.libs/libz-123.so.1",
        "vallis/bio/vallis_bio.libs/libgomp-a34b3233.so.1",
        "vallis_bio.libs/libgompx-a34b3233.so.1",
        "vallis/bio/vallis_bio.libs/",
        "other.libs/",
    ],
)
def test_forbidden_paths_rejects_other_vendored_libs(name):
    assert check.forbidden_paths([name]) == [f"forbidden: {name}"]


def test_openeye_rule_matches_whole_directory_components_only(tmp_path):
    extra = "vallis/bio/openeye_notes.py"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == []


def test_missing_entry_point_is_reported(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points="")) == [
        "entry-point: structure_doctor = vallis.bio.health.cli:main not declared"
    ]


def test_missing_cli_module_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith("cli/__main__.py")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/bio/health/cli/__main__.py"
    ]


def test_malformed_entry_points_is_one_problem(tmp_path, capsys):
    text = "[console_scripts]\n[console_scripts]\n"
    with pytest.raises(configparser.Error) as error:
        configparser.ConfigParser().read_string(text)
    problem = f"entry-point: entry_points.txt is malformed: {error.value}"
    wheel = make(tmp_path, MAC, COMPLETE, entry_points=text)
    assert check.check_manifest(wheel) == [problem]
    assert check.main(["manifest", str(wheel)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [*problem.splitlines(), "failed: 1 problems"]
    assert "Traceback" not in captured.err


def test_platform_tag_from_wheel_path():
    assert check._platform_tag(Path(MAC)) == "macosx_11_0_arm64"


def test_missing_wheel_is_one_problem(tmp_path, capsys):
    absent = tmp_path / "absent.whl"
    assert check.main(["manifest", str(absent)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"wheel: {absent}: not found", "failed: 1 problems"]
    assert "Traceback" not in captured.out + captured.err


def test_directory_wheel_is_one_problem(tmp_path, capsys):
    assert check.main(["manifest", str(tmp_path)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"wheel: {tmp_path}: not found", "failed: 1 problems"]
    assert "Traceback" not in captured.out + captured.err


def test_non_zip_wheel_is_one_problem(tmp_path, capsys):
    junk = tmp_path / "junk.whl"
    junk.write_bytes(b"not a zip")
    assert check.main(["manifest", str(junk)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"wheel: {junk}: not a zip file", "failed: 1 problems"]
    assert "Traceback" not in captured.out + captured.err


def test_manifest_reports_unreadable_wheel(tmp_path, monkeypatch, capsys):
    wheel = make(tmp_path, MAC, COMPLETE)

    def refuse(*args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(check.zipfile, "ZipFile", refuse)
    assert check.main(["manifest", str(wheel)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"wheel: {wheel}: Permission denied", "failed: 1 problems"]
    assert "Traceback" not in captured.out + captured.err


def test_manifest_reports_non_utf8_entry_points(tmp_path):
    wheel = tmp_path / MAC
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in COMPLETE[1:]:  # drop vallis/bio/__init__.py
            archive.writestr(file, "")
        archive.writestr("vallis_bio-0.1.0.dist-info/entry_points.txt", b"\xff")
    with pytest.raises(UnicodeDecodeError) as error:
        b"\xff".decode("utf-8")
    assert check.check_manifest(wheel) == [
        "missing: vallis/bio/__init__.py",
        f"entry-point: entry_points.txt is not UTF-8: {error.value}",
    ]


def test_rpath_problems():
    entries = ["$ORIGIN", "$ORIGIN/../../openeye/libs/x", "/home/runner/oe"]
    assert check.rpath_problems(entries, "$ORIGIN") == ["/home/runner/oe"]
    assert check.rpath_problems(["$ORIGIN/../lib"], "$ORIGIN") == ["no bare $ORIGIN entry"]
    assert check.rpath_problems(["$ORIGIN", "/abs"], "$ORIGIN") == ["/abs"]
    assert check.rpath_problems(["/abs"], "@loader_path") == ["/abs", "no bare @loader_path entry"]


def test_main_exit_codes(tmp_path, capsys):
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE))]) == 0
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE[1:]))]) == 1
    assert check.main([]) == 2


def test_linking_on_the_installed_package():
    # Runs against whatever vallis.bio this interpreter imports (editable or wheel).
    report = check.check_linking("vallis.bio")
    assert report.problems == []
    assert report.checks > 1
    if os.environ.get("VALLIS_BIO_CHECK_INSTALLED") == "1":
        assert report.notes == []  # an installed wheel must not take the editable branch


# CI runs this module against an installed wheel, where no note is due.
@pytest.mark.skipif(
    os.environ.get("VALLIS_BIO_CHECK_INSTALLED") == "1",
    reason="needs the editable install of this checkout",
)
@pytest.mark.skipif(sys.platform == "win32", reason="Windows has no search-path checks to skip")
def test_editable_install_prints_a_note(capsys):
    # The checkout is an editable install. On macOS the checks are the four
    # imports (vallis.bio and its three extensions) and nothing else, because the
    # search-path and dependency checks are skipped; Linux adds one dependency
    # check per binary (the three extensions and libvallis_bio), so it totals 8.
    assert check.main(["linking", "vallis.bio"]) == 0
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "note: editable install: search-path checks skipped"
    assert lines[1:] == [f"ok: {4 if sys.platform == 'darwin' else 8} checks"]


def _readelf(entries: list[str]) -> str:
    return (
        " 0x0000000000000001 (NEEDED)  Shared library: [libc.so.6]\n"
        f" 0x000000000000001d (RUNPATH)  Library runpath: [{':'.join(entries)}]\n"
    )


def _ldd(*lines: str) -> str:
    return "".join(f"\t{line}\n" for line in ("libc.so.6 => /lib/libc.so.6 (0x7f00)", *lines))


def _otool_l(entries: list[str]) -> str:
    return "".join(
        f"Load command {index}\n          cmd LC_RPATH\n      cmdsize 32\n"
        f"         path {entry} (offset 12)\n"
        for index, entry in enumerate(entries)
    )


def _otool_big_l(*paths: str) -> str:
    paths = ("@rpath/libvallis_bio.dylib", "/usr/lib/libc++.1.dylib", *paths)
    return "binary:\n" + "".join(f"\t{path} (compatibility version 1.0.0)\n" for path in paths)


# Canned tool output keyed by the command minus its binary argument.
GOOD = {
    "readelf -d": _readelf(["$ORIGIN", "$ORIGIN/../../openeye/libs/x"]),
    "ldd": _ldd(),
    "otool -l": _otool_l(["@loader_path", "@loader_path/../../openeye/libs/x"]),
    "otool -L": _otool_big_l(),
}
# The fake package's binaries: an extension, then a shared library.
PLATFORMS = {
    "linux": ["_Mod_ext.abi3.so", "libfake.so"],
    "darwin": ["_Mod_ext.abi3.so", "libfake.dylib"],
}


@pytest.fixture
def fake_package(tmp_path, monkeypatch):
    """Put an importable package with one extension stub on ``sys.path``."""
    name = "check_wheel_fake_pkg"
    package = tmp_path / "site" / name
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("")
    (package / "_Mod.py").write_text("")
    monkeypatch.syspath_prepend(str(tmp_path / "site"))
    yield name, package
    for module in [m for m in sys.modules if m == name or m.startswith(f"{name}.")]:
        del sys.modules[module]


def _mock_linking(monkeypatch, package, platform, *, editable=False, override=None):
    """Mock the platform, the tools and the editable test for ``package``."""
    for binary in PLATFORMS[platform]:
        (package / binary).write_bytes(b"")
    key, binary, output = override or (None, None, None)

    def run(command: list[str]) -> str:
        tool = " ".join(command[:-1])
        return output if (tool, Path(command[-1]).name) == (key, binary) else GOOD[tool]

    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setattr(check, "_run", run)
    monkeypatch.setattr(check, "_is_editable", lambda package_dir: editable)


@pytest.mark.parametrize(
    ("platform", "override", "expected"),
    [
        ("linux", None, []),
        ("linux", ("readelf -d", "libfake.so", _readelf(["$ORIGIN", "/home/runner/oe"])),
         ["bad-rpath: libfake.so: /home/runner/oe"]),
        ("linux", ("readelf -d", "libfake.so", _readelf(["$ORIGIN/../lib"])),
         ["bad-rpath: libfake.so: no bare $ORIGIN entry"]),
        ("linux", ("ldd", "_Mod_ext.abi3.so", _ldd("liboechem-4.3.0.so => not found")),
         ["not-found: _Mod_ext.abi3.so: liboechem-4.3.0.so"]),
        ("darwin", None, []),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["@loader_path", "/Users/runner/oe"])),
         ["bad-rpath: libfake.dylib: /Users/runner/oe"]),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["@loader_path/../lib"])),
         ["bad-rpath: libfake.dylib: no bare @loader_path entry"]),
        ("darwin", ("otool -L", "libfake.dylib", _otool_big_l("/opt/oe/liboechem.dylib")),
         ["absolute: libfake.dylib: /opt/oe/liboechem.dylib"]),
    ],
)  # fmt: skip
def test_linking_on_a_wheel_install(fake_package, monkeypatch, platform, override, expected):
    name, package = fake_package
    _mock_linking(monkeypatch, package, platform, override=override)
    report = check.check_linking(name)
    assert report.problems == expected
    assert report.notes == []
    # Two imports (the package and its extension), then a search-path check
    # and a dependency check for each of the two binaries.
    assert report.checks == 2 + 2 * 2


@pytest.mark.parametrize(
    ("platform", "override", "checks"),
    [
        ("linux", ("readelf -d", "libfake.so", _readelf(["/home/runner/oe"])), 2 + 2),
        ("darwin", ("otool -l", "libfake.dylib", _otool_l(["/Users/runner/oe"])), 2),
    ],
)
def test_linking_on_an_editable_install(fake_package, monkeypatch, platform, override, checks):
    # The bad search path goes unreported. Linux still resolves dependencies;
    # macOS has nothing left to check past the imports.
    name, package = fake_package
    _mock_linking(monkeypatch, package, platform, editable=True, override=override)
    report = check.check_linking(name)
    assert report.problems == []
    assert report.notes == ["editable install: search-path checks skipped"]
    assert report.checks == checks


def test_failed_package_import_counts_one_check():
    report = check.check_linking("check_wheel_no_such_package")
    assert report.checks == 1
    assert report.problems[0].startswith("import: check_wheel_no_such_package: ")
