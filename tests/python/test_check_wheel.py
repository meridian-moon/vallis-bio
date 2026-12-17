"""Tests for scripts/check_wheel.py, run on synthetic wheels."""

from __future__ import annotations

import configparser
import importlib.util
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("check_wheel", ROOT / "scripts" / "check_wheel.py")
assert SPEC is not None and SPEC.loader is not None
check = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(check)

COMPLETE = [
    "vallis/bio/__init__.py", "vallis/bio/py.typed",
    "vallis/bio/StructureHealth/__init__.py", "vallis/bio/StructureHealth/cli/__init__.py",
    "vallis/bio/StructureHealth/cli/__main__.py",
    "vallis/bio/_StructureHealth.py", "vallis/bio/_build_info.py",
    "vallis/bio/_StructureHealth_ext.abi3.so", "vallis/bio/libvallis_bio.dylib",
]  # fmt: skip
MAC = "vallis_bio-0.1.0-cp311-abi3-macosx_11_0_arm64.whl"
WIN = "vallis_bio-0.1.0-cp311-abi3-win_amd64.whl"
ENTRY_POINTS = "[console_scripts]\nstructure_doctor = vallis.bio.StructureHealth.cli:main\n"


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


def test_openeye_rule_matches_whole_directory_components_only(tmp_path):
    extra = "vallis/bio/openeye_notes.py"
    assert check.check_manifest(make(tmp_path, MAC, [*COMPLETE, extra])) == []


def test_missing_entry_point_is_reported(tmp_path):
    assert check.check_manifest(make(tmp_path, MAC, COMPLETE, entry_points="")) == [
        "entry-point: structure_doctor = vallis.bio.StructureHealth.cli:main not declared"
    ]


def test_missing_cli_module_is_reported(tmp_path):
    files = [f for f in COMPLETE if not f.endswith("cli/__main__.py")]
    assert check.check_manifest(make(tmp_path, MAC, files)) == [
        "missing: vallis/bio/StructureHealth/cli/__main__.py"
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


def test_rpath_problems():
    entries = ["$ORIGIN", "$ORIGIN/../../openeye/libs/x", "/home/runner/oe"]
    assert check.rpath_problems(entries, "$ORIGIN") == ["/home/runner/oe"]


def test_main_exit_codes(tmp_path, capsys):
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE))]) == 0
    assert check.main(["manifest", str(make(tmp_path, MAC, COMPLETE[1:]))]) == 1
    assert check.main([]) == 2


def test_linking_on_the_installed_package():
    # Runs against whatever vallis.bio this interpreter imports (editable or wheel).
    assert check.check_linking("vallis.bio") == []
