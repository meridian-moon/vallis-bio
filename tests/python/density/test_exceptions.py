"""Assert the typed exception hierarchy survives SWIG regeneration.

Each name has to traverse five layers: a C global, a %init binding on the
extension module, a %pythoncode alias onto the SWIG proxy, the %exception
raise site, and the package re-export. A break in any one of them shows up
here.

vallis.bio.density defines only its own base and StructureError. The grid
exceptions density code raises are vallis.chem.grid's classes, which
vallis-chem's own copy of this file covers; the raise site here is checked to
deliver that exact class.
"""

from __future__ import annotations

import importlib
import subprocess
import sys

import pytest

import vallis.chem.grid
from vallis.bio import density

EXCEPTION_NAMES = ["StructureError"]
ALL_EXCEPTION_NAMES = [*EXCEPTION_NAMES, "Error"]


def test_base_exception_is_exported() -> None:
    assert issubclass(density.Error, Exception)


@pytest.mark.parametrize("name", EXCEPTION_NAMES)
def test_exception_is_exported_and_parented(name: str) -> None:
    cls = getattr(density, name)
    assert issubclass(cls, density.Error)
    assert issubclass(cls, Exception)
    assert cls.__base__ is density.Error


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_is_in_dunder_all(name: str) -> None:
    assert name in density.__all__


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_is_not_a_value_error(name: str) -> None:
    """The point of the task: these no longer collapse into ValueError.

    Pinning this stops anyone reintroducing the old behavior as a
    backwards-compatibility shim, which the project has ruled out.
    """
    assert not issubclass(getattr(density, name), ValueError)


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_all_three_layers_expose_the_same_class(name: str) -> None:
    """The class is created on the extension module and must survive two hops.

    %pythoncode aliases it onto the SWIG proxy and __init__.py re-exports from
    the proxy. Comparing only the package against the proxy is tautological --
    the package imports from the proxy. Pinning the extension too is what
    catches an alias typo such as ``Error = _density_ext.StructureError``.
    """
    from vallis.bio import _density as proxy

    extension_module = importlib.import_module("vallis.bio._density_ext")

    extension = getattr(extension_module, name)
    assert getattr(proxy, name) is extension
    assert getattr(density, name) is extension


@pytest.mark.parametrize("name", ALL_EXCEPTION_NAMES)
def test_exception_module_is_the_public_package(name: str) -> None:
    """The dotted name given to PyErr_NewException is what tracebacks show."""
    assert getattr(density, name).__module__ == "vallis.bio.density"


def test_concrete_exceptions_are_distinct_classes() -> None:
    """Two names bound to one class would silently restore the ambiguity."""
    classes = {getattr(density, name) for name in EXCEPTION_NAMES}
    assert len(classes) == len(EXCEPTION_NAMES)


def _make_grid(oegrid):
    """A 17x17x17 grid at a 0.5 A node interval, centred on the origin.

    Takes the module as an argument because openeye is imported per-test here:
    only the raise-site tests below need it, and the rest of the file must still
    run without it.
    """
    grid = oegrid.OESkewGrid()
    assert grid.SetDim(17, 17, 17)
    assert grid.SetUnitCell(8.5, 8.5, 8.5, 90.0, 90.0, 90.0, 17, 17, 17)
    assert grid.SetMid(0.0, 0.0, 0.0)
    return grid


def test_structure_error_is_raised_with_its_own_type() -> None:
    """A molecule with no scorable atoms is a StructureError, not a GridError.

    The explicit calc_grid isolates this from validation-order changes -- without
    it, the test would fail as GridError if the missing-grid check ran first.
    """
    oechem = pytest.importorskip("openeye.oechem")
    oegrid = pytest.importorskip("openeye.oegrid")

    grid = _make_grid(oegrid)

    with pytest.raises(density.StructureError) as excinfo:
        density.rscc(oechem.OEGraphMol(), grid, 2.0, calc_grid=grid)
    assert type(excinfo.value) is density.StructureError
    assert "No scorable heavy atoms" in str(excinfo.value)


def test_grid_error_is_raised_with_its_own_type() -> None:
    """rscc without a calc_grid raises GridError, not a bare ValueError.

    The class is vallis.chem.grid's own: density code throws the C++ grid
    exception, and _density_ext raises the class it cached from that package.
    """
    oechem = pytest.importorskip("openeye.oechem")
    oegrid = pytest.importorskip("openeye.oegrid")

    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    grid = _make_grid(oegrid)

    with pytest.raises(vallis.chem.grid.GridError) as excinfo:
        density.rscc(mol, grid, 2.0)
    assert type(excinfo.value) is vallis.chem.grid.GridError
    assert "calc_grid is required" in str(excinfo.value)


# Run in a child interpreter: re-importing in this process would leave the
# pytest session holding a stale vallis.bio.density and corrupt every later test.
_REIMPORT_SCRIPT = """
import sys

from openeye import oechem, oegrid

import vallis.bio
from vallis.bio import density

held = density.StructureError
held_base = density.Error

for name in ("vallis.bio.density", "vallis.bio._density", "vallis.bio._density_ext"):
    del sys.modules[name]
    # "from . import _density_ext" in the proxy skips the import while the
    # parent package still holds the attribute, so drop those too.
    delattr(vallis.bio, name.rsplit(".", 1)[1])

from vallis.bio import density as reimported

assert reimported is not density, "vallis.bio.density was not re-imported"
assert reimported.StructureError is held, "StructureError was replaced by the re-import"
assert reimported.Error is held_base, "Error base was replaced"

grid = oegrid.OESkewGrid()
assert grid.SetDim(17, 17, 17)
assert grid.SetUnitCell(8.5, 8.5, 8.5, 90.0, 90.0, 90.0, 17, 17, 17)
assert grid.SetMid(0.0, 0.0, 0.0)

try:
    reimported.rscc(oechem.OEGraphMol(), grid, 2.0, calc_grid=grid)
except held as exc:
    assert type(exc) is held, "raised %r, expected %r" % (type(exc), held)
else:
    raise AssertionError("rscc did not raise")
"""


def test_exception_classes_survive_a_re_import() -> None:
    """A second run of the %init block must reuse the cached classes.

    SWIG emits %init into a Py_mod_exec slot, and the generated PyModuleDef
    sets ``m_size`` to 0, so CPython may run that slot more than once per
    process -- dropping the density keys from ``sys.modules`` and importing
    again is enough to do it. While %init minted a fresh class on
    every run it left already-imported code holding superseded objects, so an
    ``except StructureError`` bound before the re-import stopped catching what
    %exception raised. Identity is checked first, then a live raise, because
    the caught-or-not behavior is the part that actually broke.
    """
    result = subprocess.run(
        [sys.executable, "-c", _REIMPORT_SCRIPT],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, (
        f"re-import child exited {result.returncode}:\n{result.stderr}"
    )
