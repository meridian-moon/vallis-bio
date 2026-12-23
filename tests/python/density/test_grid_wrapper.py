"""Grids returned to Python must be independently owned copies.

The wrapper used to delete OpenEye's allocation and swap in maptitude's
pointer, so the two runtimes freed each other's memory. These tests verify
that the returned grid is a correct, independently owned copy with the right
values and geometry.

Only the density functions are covered here; vallis-chem's copy of this file
covers the grid functions.
"""

from __future__ import annotations

import pytest

from vallis.bio import density
from vallis.chem import grid as chem_grid

oechem = pytest.importorskip("openeye.oechem")
oegrid = pytest.importorskip("openeye.oegrid")


def _fill(grid, value: float):
    """Set every node of *grid* to *value*.

    OESkewGrid has no per-element setter, so the whole array goes across in one
    SetValues call. GetValues hands back a copy, so writing to that would be
    discarded.
    """
    values = oechem.OEFloatArray(grid.GetSize())
    for i in range(grid.GetSize()):
        values[i] = value
    assert grid.SetValues(values, grid.GetSize())
    return grid


def _make_anisotropic_grid(value: float = 1.0):
    """Build a grid with all three axes distinct in both dim and spacing.

    Uses dims (4, 5, 6) and spacing (0.5, 1.0, 2.0), giving edges (2.0, 5.0, 12.0).
    An x/y spacing or dim swap is immediately visible through get_grid_params.
    """
    grid = oegrid.OESkewGrid()
    assert grid.SetDim(4, 5, 6)
    assert grid.SetUnitCell(2.0, 5.0, 12.0, 90.0, 90.0, 90.0, 4, 5, 6)
    assert grid.SetMid(0.0, 0.0, 0.0)
    gp = chem_grid.get_grid_params(grid)
    assert gp.x_dim == 4
    assert gp.y_dim == 5
    assert gp.z_dim == 6
    assert gp.x_spacing == pytest.approx(0.5)
    assert gp.y_spacing == pytest.approx(1.0)
    assert gp.z_spacing == pytest.approx(2.0)
    return _fill(grid, value)


def test_diff_to_calc_preserves_anisotropic_geometry() -> None:
    """diff_to_calc must preserve per-axis dims and spacings in order.

    This test would fail if x and y dims or spacings were transposed by the
    out typemap, because the fixture has all three axes distinct.
    """
    obs = _make_anisotropic_grid(2.0)
    diff = _make_anisotropic_grid(1.0)
    calc = density.diff_to_calc(obs, diff)
    assert calc is not None
    gp = chem_grid.get_grid_params(calc)
    assert gp.x_dim == 4
    assert gp.y_dim == 5
    assert gp.z_dim == 6
    assert gp.x_spacing == pytest.approx(0.5)
    assert gp.y_spacing == pytest.approx(1.0)
    assert gp.z_spacing == pytest.approx(2.0)
    assert calc.GetValues()[0] == pytest.approx(0.0)


def test_wrap_and_pad_grid_padding_branch_preserves_anisotropic_geometry() -> None:
    """wrap_and_pad_grid must size each axis of the padded grid by its own spacing.

    Places an atom far outside the grid extent to force the padding branch.
    Padding grows the grid, so the input dims are not preserved; what must hold
    is that every axis keeps its own spacing and is resized by that spacing
    alone. The test would fail if x and y dims or spacings were transposed by
    the out typemap, because all three axes stay distinct in both.

    The discriminating assertion is 'padded is not grid', which proves the
    padding branch was taken. Without it, the test would pass on the nullptr
    branch (which returns the original grid) and prove nothing about the
    returned-grid path.
    """
    grid = _make_anisotropic_grid(1.0)
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, oechem.OEFloatArray([50.0, 50.0, 50.0]))
    padded = density.wrap_and_pad_grid(grid, mol, 2.0, 5.0, 12.0, padding=3.0)
    assert padded is not grid
    gp = chem_grid.get_grid_params(padded)
    # The lone atom has zero extent, so 3.0 A of padding per face spans 6.0 A on every
    # axis; each axis divides that span by its own interval and adds the closing node.
    assert gp.x_dim == 13
    assert gp.y_dim == 7
    assert gp.z_dim == 4
    assert gp.x_spacing == pytest.approx(0.5)
    assert gp.y_spacing == pytest.approx(1.0)
    assert gp.z_spacing == pytest.approx(2.0)
