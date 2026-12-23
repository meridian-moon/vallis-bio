"""Types and exceptions cross from vallis.chem.grid into vallis.bio.density intact.

``_density_ext`` ``%import``s vallis-chem's ``grid.i``, so ``UnitCell`` and
``SymOp`` are the classes ``vallis.chem.grid`` wraps, and its ``%init`` caches
``vallis.chem.grid``'s exception classes so the C++ grid exceptions that
density code throws arrive as those exact classes.
"""

from __future__ import annotations

import subprocess
import sys

import pytest

import vallis.chem.grid
from vallis.bio import density

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")

# Dims and spacing of the grid test_wrapper_hygiene.py scores on.
_DIM = 17
_SPACING = 0.5


def _make_grid():
    grid = oegrid.OESkewGrid()
    assert grid.SetDim(_DIM, _DIM, _DIM)
    edge = _DIM * _SPACING
    assert grid.SetUnitCell(edge, edge, edge, 90.0, 90.0, 90.0, _DIM, _DIM, _DIM)
    assert grid.SetMid(0.0, 0.0, 0.0)
    return grid


@pytest.fixture()
def scoring_inputs():
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, (0.0, 0.0, 0.0))
    obs = _make_grid()
    calc = _make_grid()
    ones = oechem.OEFloatArray(obs.GetSize())
    for i in range(obs.GetSize()):
        ones[i] = 1.0
    assert obs.SetValues(ones, obs.GetSize())
    assert calc.SetValues(ones, calc.GetSize())
    return mol, obs, calc


@pytest.fixture()
def fc_inputs(scoring_inputs):
    mol, obs, _ = scoring_inputs
    return mol, obs, vallis.chem.grid.UnitCell(20.0, 20.0, 20.0, 90.0, 90.0, 90.0)


def test_grid_error_under_rscc_is_the_chem_class(scoring_inputs) -> None:
    mol, obs, _ = scoring_inputs
    with pytest.raises(vallis.chem.grid.GridError) as info:
        density.rscc(mol, obs, 2.0)  # no calc_grid: density code throws grid::GridError
    assert type(info.value) is vallis.chem.grid.GridError
    assert "calc_grid is required" in str(info.value)


# The script imports vallis.chem.grid only after the error is caught, so the
# class the extension raised is the one _density_ext's own %init looked up.
_DENSITY_FIRST_SCRIPT = """
from openeye import oechem, oegrid

import vallis.bio.density as density

mol = oechem.OEGraphMol()
atom = mol.NewAtom(6)
mol.SetCoords(atom, (0.0, 0.0, 0.0))
grid = oegrid.OESkewGrid()
assert grid.SetDim(17, 17, 17)
assert grid.SetUnitCell(8.5, 8.5, 8.5, 90.0, 90.0, 90.0, 17, 17, 17)
assert grid.SetMid(0.0, 0.0, 0.0)

try:
    density.rscc(mol, grid, 2.0)
except Exception as exc:
    caught = exc
else:
    raise AssertionError("rscc without calc_grid did not raise")

import vallis.chem.grid

assert type(caught) is vallis.chem.grid.GridError, (
    "raised %r, expected vallis.chem.grid.GridError" % type(caught)
)
assert "calc_grid is required" in str(caught)
"""


def test_density_imported_first_still_raises_the_chem_class() -> None:
    result = subprocess.run(
        [sys.executable, "-c", _DENSITY_FIRST_SCRIPT],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr


def test_unit_cell_from_grid_is_accepted_by_fc_density(fc_inputs) -> None:
    mol, obs, _ = fc_inputs  # build the cell from vallis.chem.grid, not the fixture's
    edges = vallis.chem.grid.get_unit_cell(obs)
    cell = vallis.chem.grid.UnitCell(edges.a, edges.b, edges.c, 90.0, 90.0, 90.0)
    out = density.fc_density(mol, obs, 2.0, cell, symops=[vallis.chem.grid.SymOp.parse("x,y,z")])
    assert type(out) is oegrid.OESkewGrid


def test_cell_error_under_fc_density_is_the_chem_class(fc_inputs) -> None:
    """The CellError arm needs its own live raise, as the GridError arm has above.

    Without it, transposing the two arms so the wrong cached class reaches
    PyErr_SetString would leave this file green.
    """
    mol, obs, _ = fc_inputs
    monoclinic = vallis.chem.grid.UnitCell(20.0, 20.0, 20.0, 90.0, 100.0, 90.0)
    with pytest.raises(vallis.chem.grid.CellError) as info:
        density.fc_density(mol, obs, 2.0, monoclinic)
    assert type(info.value) is vallis.chem.grid.CellError
    assert "orthorhombic cells only" in str(info.value)


def test_structure_error_is_not_a_grid_error() -> None:
    assert not issubclass(density.StructureError, vallis.chem.grid.Error)
