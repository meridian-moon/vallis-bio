"""
Integration tests for the vallis.bio.density Python bindings.

These tests verify that the SWIG bindings work correctly and that
OpenEye objects can be passed between Python and C++.
"""

import pytest


def _has_openeye():
    """Check if OpenEye toolkits are available."""
    try:
        from openeye import oechem
        return oechem.OEChemIsLicensed()
    except ImportError:
        return False


def test_import():
    """Verify the package can be imported."""
    import vallis.bio
    from vallis.bio import density
    assert hasattr(density, "__version__")
    assert density.__version__ == vallis.bio.__version__


def test_unit_cell_creation():
    """Test UnitCell construction and basic properties."""
    from vallis.chem.grid import UnitCell

    cell = UnitCell(50.0, 60.0, 70.0, 90.0, 90.0, 90.0)
    assert cell.a == 50.0
    assert cell.b == 60.0
    assert cell.c == 70.0
    assert cell.alpha == 90.0
    assert cell.beta == 90.0
    assert cell.gamma == 90.0


def test_unit_cell_volume():
    """Test orthorhombic unit cell volume."""
    from vallis.chem.grid import UnitCell

    cell = UnitCell(50.0, 60.0, 70.0, 90.0, 90.0, 90.0)
    assert abs(cell.volume() - 210000.0) < 1e-6


def test_unit_cell_coordinate_roundtrip():
    """Test Cartesian <-> fractional coordinate conversion."""
    from vallis.chem.grid import UnitCell

    cell = UnitCell(50.0, 60.0, 70.0, 90.0, 90.0, 90.0)
    frac = cell.cartesian_to_fractional(25.0, 30.0, 35.0)
    cart = cell.fractional_to_cartesian(frac[0], frac[1], frac[2])

    assert abs(cart[0] - 25.0) < 1e-8
    assert abs(cart[1] - 30.0) < 1e-8
    assert abs(cart[2] - 35.0) < 1e-8


def test_symop_parse_identity():
    """Test parsing identity symmetry operator."""
    from vallis.chem.grid import parse_symop

    op = parse_symop("x,y,z")
    result = op.apply(0.25, 0.5, 0.75)
    assert abs(result[0] - 0.25) < 1e-10
    assert abs(result[1] - 0.5) < 1e-10
    assert abs(result[2] - 0.75) < 1e-10


def test_symop_parse_with_translation():
    """Test parsing symmetry operator with fractional translation."""
    from vallis.chem.grid import parse_symop

    op = parse_symop("-x,y+1/2,-z")
    result = op.apply(0.25, 0.3, 0.1)
    assert abs(result[0] - (-0.25)) < 1e-10
    assert abs(result[1] - 0.8) < 1e-10
    assert abs(result[2] - (-0.1)) < 1e-10


def test_parse_symops_multiple():
    """Test parsing multiple symmetry operators."""
    from vallis.chem.grid import parse_symops

    ops = parse_symops("x,y,z\n-x,y+1/2,-z+1/2")
    assert len(ops) == 2


def test_residue_creation():
    """Test Residue construction."""
    from vallis.bio.density import Residue

    r = Residue("ALA", 123, "A", " ")
    assert r.name == "ALA"
    assert r.number == 123
    assert r.chain == "A"


def test_residue_hash():
    """Test that Residue can be used as a dict key."""
    from vallis.bio.density import Residue

    r1 = Residue("ALA", 1, "A")
    r2 = Residue("GLY", 2, "A")
    d = {r1: 0.95, r2: 0.88}
    assert len(d) == 2


def test_qscore_options_defaults():
    """Test QScoreOptions default values."""
    from vallis.bio.density import QScoreOptions

    opts = QScoreOptions()
    assert opts.sigma == 0.6
    assert opts.radial_step == 0.5
    assert opts.max_radius == 2.0
    assert opts.num_points == 8
    assert opts.normalize_map is True
    assert opts.isolate_points is True


def test_mapop_enum():
    """Test MapOp enum values."""
    from vallis.chem.grid import MapOp

    assert MapOp.ADD != MapOp.SUBTRACT
    assert MapOp.MIN != MapOp.MAX


def test_density_score_result_tostring():
    """Test DensityScoreResult to_string method."""
    from vallis.bio.density import DensityScoreResult

    result = DensityScoreResult()
    result.overall = 0.95
    s = str(result)
    assert "0.950" in s
    assert "residues=" in s
    assert "atoms=" in s


def test_scattering_factor_carbon():
    """Test scattering factor lookup for carbon."""
    from vallis.bio.density import get_scattering_factors

    coeffs = get_scattering_factors(6, 0)
    assert coeffs is not None
    f0 = coeffs.evaluate(0.0)
    assert abs(f0 - 6.0) < 0.3


def test_scattering_factor_table_size():
    """Test that the full scattering factor table is loaded."""
    from vallis.bio.density import get_scattering_factor_table

    _table, count = get_scattering_factor_table()
    assert count == 209


def test_scattering_factor_fallback():
    """Test that unknown charge falls back to neutral."""
    from vallis.bio.density import get_scattering_factors

    neutral = get_scattering_factors(6, 0)
    fallback = get_scattering_factors(6, 5)
    assert neutral is not None
    assert fallback is not None
    assert abs(neutral.evaluate(0.1) - fallback.evaluate(0.1)) < 1e-10


@pytest.mark.skipif(
    not _has_openeye(),
    reason="OpenEye toolkits not available"
)
def test_density_scorer_rscc():
    """Test RSCC scoring with a simple molecule and grid."""
    from openeye import oechem, oegrid

    from vallis.bio.density import rscc

    # Create a simple molecule with coordinates
    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)  # Carbon
    coords = oechem.OEFloatArray([0.0, 0.0, 0.0])
    mol.SetCoords(atom, coords)

    def make_grid():
        """A 10x10x10 grid at a 1.0 A node interval, centered on (-5, -5, -5).

        No OESkewGrid constructor Python exposes takes dims, a node interval or
        a midpoint, so those go in through setters. The geometry is the one
        the scalar seven-argument form produced from those same arguments:
        nodes run from (-9.5, -9.5, -9.5) to (-0.5, -0.5, -0.5).
        """
        grid = oegrid.OESkewGrid()
        assert grid.SetDim(10, 10, 10)
        assert grid.SetUnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0, 10, 10, 10)
        assert grid.SetMid(-5.0, -5.0, -5.0)
        return grid

    # Create observed and calculated grids
    obs_grid = make_grid()
    calc_grid = make_grid()

    # Fill both grids with a Gaussian centered at the atom
    import math
    values = oechem.OEFloatArray(obs_grid.GetSize())
    for i in range(obs_grid.GetSize()):
        fx, fy, fz = obs_grid.ElementToSpatialCoord(i)
        r2 = fx**2 + fy**2 + fz**2
        values[i] = math.exp(-r2 / 2.0)
    assert obs_grid.SetValues(values, obs_grid.GetSize())
    assert calc_grid.SetValues(values, calc_grid.GetSize())

    result = rscc(mol, obs_grid, 2.0, calc_grid=calc_grid)
    assert hasattr(result, "overall")


@pytest.mark.skipif(
    not _has_openeye(),
    reason="OpenEye toolkits not available"
)
def test_rscc_rejects_mismatched_calc_grid():
    """A calc grid whose geometry differs from the observed grid is an error."""
    from openeye import oechem, oegrid

    from vallis.bio.density import rscc
    from vallis.chem.grid import GridError

    mol = oechem.OEGraphMol()
    atom = mol.NewAtom(6)
    mol.SetCoords(atom, oechem.OEFloatArray([0.0, 0.0, 0.0]))

    def make_grid(dim):
        grid = oegrid.OESkewGrid()
        assert grid.SetDim(dim, dim, dim)
        assert grid.SetUnitCell(float(dim), float(dim), float(dim), 90.0, 90.0, 90.0, dim, dim, dim)
        assert grid.SetMid(-5.0, -5.0, -5.0)
        return grid

    with pytest.raises(GridError):
        rscc(mol, make_grid(10), 2.0, calc_grid=make_grid(8))
