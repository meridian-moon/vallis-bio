"""Map I/O tests that exercise density code.

The CCP4/MRC reader and writer belong to vallis.chem.grid, whose own suite
covers them. These cases stay with density because they write or score what
density code computes: fc_density output, a wrap_and_pad_grid sub-box, and the
scores on a map read_map loads.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from openeye import oechem

from vallis.bio.density import fc_density, qscore, rscc, rsr, wrap_and_pad_grid
from vallis.chem.grid import (
    GridError,
    UnitCell,
    get_grid_params,
    get_unit_cell,
    parse_symops,
    read_map,
    write_map,
)

_ASSET_DIR = Path(__file__).resolve().parents[2] / "data" / "density"

_EXPECTED_RSCC = 0.9690309706700857
_EXPECTED_RSR = 0.09864796027088141
_EXPECTED_QSCORE = 0.9052790577235651


# pdb, resolution, node count. The resolutions are the ones
# tests/python/test_validation.py already pins in _PDB_RESOLUTIONS:113-117; the
# node counts are what read_map returns for the observed map, which fc_density
# copies onto its output.
_FC_CASES = [
    ("1d26", 2.12, (49, 49, 25)),
    ("3q9g", 2.05, (37, 37, 61)),
    ("340d", 1.60, (61, 61, 37)),
]


@pytest.mark.parametrize(("pdb", "resolution", "dim"), _FC_CASES)
def test_write_map_round_trips_fc_density_output(pdb, resolution, dim, tmp_path):
    """Section 6's fc_density case, on all three crystallographic assets.

    Distinct from the read-fixture round trips above in what produced the
    carrier: fc_density built this grid and computed its payload, where those
    cases write back a grid read_map constructed from a header. The geometry is
    inherited from the observed map, which is what keeps it writable -- it is
    the contrast case for the sub-box refusal below, since fc_density leaves the
    observed map's cell-to-spacing ratio alone and wrap_and_pad_grid does not.
    It is also the shape a caller most wants to write: a model map they just
    computed.
    """
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / f"{pdb}.cif"))
    assert oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    source = read_map(_ASSET_DIR / f"{pdb}_2fofc.ccp4")
    cell = get_unit_cell(source.grid)
    # 90-degree angles, as test_validation.py:395 does for the same three
    # structures. DensityCalculator refuses any other angle outright
    # (src/DensityCalculator.cpp:43), so this is not a rounding convenience.
    fc = fc_density(
        mol, source.grid, resolution,
        UnitCell(cell.a, cell.b, cell.c, 90.0, 90.0, 90.0),
        symops=parse_symops(source.symops) or None,
    )

    out = tmp_path / f"{pdb}_fc.ccp4"
    write_map(out, fc, source.symops)

    back = read_map(out)
    assert (back.grid.GetXDim(), back.grid.GetYDim(),
            back.grid.GetZDim()) == dim
    assert back.grid.GetSpaceGroup() == fc.GetSpaceGroup()
    assert back.symops == source.symops

    before = get_grid_params(fc)
    after = get_grid_params(back.grid)
    assert after.x_spacing == pytest.approx(before.x_spacing, rel=1e-6)
    assert after.y_spacing == pytest.approx(before.y_spacing, rel=1e-6)
    assert after.z_spacing == pytest.approx(before.z_spacing, rel=1e-6)
    assert after.x_origin == pytest.approx(before.x_origin, abs=1e-6)

    original = fc.GetValues()
    written = back.grid.GetValues()
    assert [written[i] for i in range(back.grid.GetSize())] == [
        original[i] for i in range(fc.GetSize())
    ]


def _padded_sub_box(source):
    """The wrap_and_pad_grid box around 1d26's ligand: the one refused shape.

    Lives in Python because the C++ suite has no molecule-from-file loader.
    Its C++ counterpart reaches the same branch with a hand-built grid, which
    reproduces the geometric condition but is not the call section 2.4 measured
    the refusal on -- so this is where that measurement is actually pinned.
    """
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / "1d26.cif"))
    assert oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    cell = get_unit_cell(source.grid)
    padded = wrap_and_pad_grid(source.grid, mol, cell.a, cell.b, cell.c)
    assert padded is not source.grid, (
        "wrap_and_pad_grid returned the grid it was given, so the ligand already "
        "fits and there is no sub-box to refuse"
    )
    return padded


def test_write_map_refuses_a_wrap_and_pad_sub_box(tmp_path):
    source = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")
    out = tmp_path / "sub_box.ccp4"

    with pytest.raises(GridError) as excinfo:
        write_map(out, _padded_sub_box(source))

    assert "dimensions differ" in str(excinfo.value)
    assert not out.exists()


def test_a_refused_write_leaves_the_destination_alone(tmp_path):
    source = read_map(_ASSET_DIR / "1d26_2fofc.ccp4")
    out = tmp_path / "existing.ccp4"
    write_map(out, source.grid, source.symops)
    before = out.read_bytes()

    with pytest.raises(GridError):
        write_map(out, _padded_sub_box(source))

    assert out.read_bytes() == before


def test_read_map_scores_the_same_as_the_retired_loader():
    """RSCC, RSR and Q on one asset must not move when the loader changes.

    First pinned against values computed through the loader being retired, so
    a difference here meant the swap had moved a score rather than a call
    site; the swap moved nothing. RSCC and RSR were re-pinned once, when
    fc_density gained its own radius preparation: on a file-fresh molecule
    they had been 1.9e-4 and 4.5e-4 lower, the solvent mask's 1.7 A fallback
    standing in for every atom's radius, and they now equal what a
    scorer-prepared molecule always gave. Q does not use fc_density and did
    not move.

    The tolerance is the floor the C++ characterisation pins use for a pinned
    value below 1 (grid_summary.h: absolute 1e-6), not a same-build tolerance.
    The values were measured on macOS arm64; the Windows x64 and Linux aarch64
    wheel jobs computed RSCC 6.0e-8 and 3.7e-8 below the earlier pin from the
    same source, the cross-build drift that floor exists for.
    """
    mol = oechem.OEGraphMol()
    ifs = oechem.oemolistream(str(_ASSET_DIR / "340d.cif"))
    assert oechem.OEReadMolecule(ifs, mol)
    ifs.close()

    result = read_map(_ASSET_DIR / "340d_2fofc.ccp4")
    cell = get_unit_cell(result.grid)
    symops = parse_symops(result.symops) if result.symops else None
    grid = wrap_and_pad_grid(result.grid, mol, cell.a, cell.b, cell.c)

    calc = fc_density(
        mol, grid, 1.60,
        UnitCell(cell.a, cell.b, cell.c, 90.0, 90.0, 90.0),
        symops=symops)

    assert rscc(mol, grid, 1.60, calc_grid=calc).overall == (
        pytest.approx(_EXPECTED_RSCC, abs=1e-6))
    assert rsr(mol, grid, 1.60, calc_grid=calc).overall == (
        pytest.approx(_EXPECTED_RSR, abs=1e-6))
    assert qscore(mol, grid, 1.60).overall == (
        pytest.approx(_EXPECTED_QSCORE, abs=1e-6))
