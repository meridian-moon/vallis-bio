"""The Windows DLL search-path hook that lets ``_health_ext`` find ``vallis_chem.dll``.

Nothing here tests Windows DLL resolution, which needs a Windows host. It tests the
Python-level contract the resolution depends on: the hook registers the directory of the
``vallis.chem`` package, stays inert elsewhere, and runs before the extension loads.
"""

import ast
import os
import subprocess
import sys
from pathlib import Path

import pytest

import vallis.bio
import vallis.chem

GOLDEN_TEST = Path(__file__).resolve().parent / "health" / "test_cli_golden.py"


@pytest.mark.parametrize("platform", ["darwin", "linux"])
def test_inert_off_windows(monkeypatch, platform):
    """Off Windows the extension resolves vallis-chem through RPATH, not a DLL directory.

    The platform is patched rather than read so the test also passes on a Windows runner.
    """
    registered = []
    monkeypatch.setattr(sys, "platform", platform)
    monkeypatch.setattr(
        os, "add_dll_directory", lambda path: registered.append(path), raising=False
    )
    monkeypatch.setattr(vallis.bio, "_CHEM_DLL_DIRECTORIES", [])

    vallis.bio._add_chem_dll_directory()

    assert registered == []


def test_registers_vallis_chem_directory(monkeypatch):
    """On Windows the directory holding ``vallis_chem.dll`` is registered once."""
    registered = []
    handles: list = []
    monkeypatch.setattr(sys, "platform", "win32")
    monkeypatch.setattr(
        os,
        "add_dll_directory",
        lambda path: (registered.append(path), object())[1],
        raising=False,
    )
    monkeypatch.setattr(vallis.bio, "_CHEM_DLL_DIRECTORIES", handles)

    vallis.bio._add_chem_dll_directory()

    assert registered == [str(Path(vallis.chem.__file__).parent)]
    # The handle has to outlive the call; releasing it unregisters the directory.
    assert len(handles) == 1


def test_registered_before_extension_loads():
    """Registration after the extension loads would be too late: Windows resolves DLLs eagerly.

    Checked against the source because the hook is a no-op on other platforms, so no runtime
    observation can distinguish a correct order from one that never mattered.
    """
    tree = ast.parse(Path(vallis.bio.__file__).read_text(encoding="utf-8"))

    def call_line(name):
        lines = [
            node.lineno
            for node in tree.body
            if isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Call)
            and getattr(node.value.func, "id", None) == name
        ]
        assert lines, f"no top-level {name}() call in {vallis.bio.__file__}"
        return lines[0]

    assert call_line("_add_chem_dll_directory") < call_line("_prepare")


def test_every_extension_is_prepared():
    """Each SWIG module's extension is on the list ``_prepare`` relocates.

    An extension missing from the list skips the OpenEye alias-cache relocation,
    so it fails to import once the installed toolkit's library names drift from
    the build's, while the listed extensions keep working. The modules are read
    from ``swig/`` rather than from built files, so an extension that has not
    been built yet is still checked.
    """
    tree = ast.parse(Path(vallis.bio.__file__).read_text(encoding="utf-8"))
    calls = [
        node.value
        for node in tree.body
        if isinstance(node, ast.Expr)
        and isinstance(node.value, ast.Call)
        and getattr(node.value.func, "id", None) == "_prepare"
    ]
    assert len(calls) == 1, f"expected one top-level _prepare() call in {vallis.bio.__file__}"
    prepared = ast.literal_eval(calls[0].args[2])

    swig_dir = Path(__file__).resolve().parents[2] / "swig"
    expected = sorted(f"_{path.stem}_ext" for path in swig_dir.glob("*.i"))

    assert sorted(prepared) == expected


def test_golden_skips_without_checkout(tmp_path):
    """Without a vallis-chem checkout the golden tests skip and name the missing directory."""
    result = subprocess.run(
        [sys.executable, "-m", "pytest", str(GOLDEN_TEST), "-q", "-rs"],
        env={**os.environ, "VALLIS_CHEM_CHECKOUT": str(tmp_path)},
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stdout + result.stderr
    assert "no vallis-chem checkout at" in result.stdout
    assert " passed" not in result.stdout
