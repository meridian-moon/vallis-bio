#include <gtest/gtest.h>
#include "vallis/bio/density/error.h"
#include "vallis/bio/density/map_ops.h"
#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"

#include <oechem.h>
#include <oegrid.h>
#include <oesystem.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace vallis::bio::density;
using namespace vallis::chem::grid;

// --- Helper: create a small grid with a known pattern ---

/// Build a cubic skew grid: `n` nodes per axis at `spacing`, first node at
/// `node0` on all three axes.
///
/// The skew carrier has no extents-box constructor, so the geometry is set
/// explicitly. SetMid takes the grid centre, which sits (n - 1) * spacing / 2
/// above the first node. SetDim must precede any GetValues() call: the value
/// array does not exist until the dimensions are known.
static OESystem::OESkewGrid MakeCubicGrid(const unsigned int n, const double spacing,
                                          const double node0) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(n, n, n));
    const auto edge = static_cast<float>(n * spacing);
    EXPECT_TRUE(grid.SetUnitCell(edge, edge, edge, 90.0f, 90.0f, 90.0f, n, n, n));
    const auto mid = static_cast<float>(node0 + (n - 1) * spacing / 2.0);
    EXPECT_TRUE(grid.SetMid(mid, mid, mid));
    return grid;
}

static OESystem::OESkewGrid MakeTestGrid() {
    // 10x10x10 grid, spacing 1.0, first node at (0,0,0)
    OESystem::OESkewGrid grid = MakeCubicGrid(10u, 1.0, 0.0);

    // Fill with a pattern: value = x + 10*y + 100*z at grid points
    float* values = grid.GetValues();
    const unsigned int size = grid.GetSize();
    for (unsigned int i = 0; i < size; ++i) {
        float x, y, z;
        grid.ElementToSpatialCoord(i, x, y, z);
        values[i] = x + 10.0f * y + 100.0f * z;
    }
    return grid;
}

// --- WrapAndPadGrid tests ---

static OEChem::OEGraphMol MakeTestMol(double cx, double cy, double cz) {
    // Create a small molecule with a single heavy atom at (cx, cy, cz)
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(6); // Carbon
    std::array<float, 3> coords = {static_cast<float>(cx), static_cast<float>(cy),
                                   static_cast<float>(cz)};
    mol.SetCoords(atom, coords.data());
    return mol;
}

TEST(GridOpsTest, WrapAndPadGridNoShiftNeeded) {
    auto grid = MakeTestGrid();
    // Molecule centroid at (5, 5, 5) — right at grid center, within padding
    auto mol = MakeTestMol(5.0, 5.0, 5.0);

    OESystem::OESkewGrid* result = wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0, 3.0);

    // Atom is well within grid, no padding needed → nullptr
    EXPECT_EQ(result, nullptr);

    // Verify atom was not shifted (centroid already near grid center)
    std::array<float, 3> coords{};
    OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms();
    mol.GetCoords(&(*atom), coords.data());
    EXPECT_NEAR(coords[0], 5.0, 0.5);
    EXPECT_NEAR(coords[1], 5.0, 0.5);
    EXPECT_NEAR(coords[2], 5.0, 0.5);
}

TEST(GridOpsTest, WrapAndPadGridShiftsCoordinates) {
    auto grid = MakeTestGrid();
    // Molecule at (25, 35, 45) — far from grid center, needs shifting
    auto mol = MakeTestMol(25.0, 35.0, 45.0);

    OESystem::OESkewGrid* result = wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0, 3.0);

    // After shifting, atom should be near grid center
    std::array<float, 3> coords{};
    OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms();
    mol.GetCoords(&(*atom), coords.data());

    // Should have been shifted by integer multiples of cell dimensions
    // Grid center is approximately (4.5, 4.5, 4.5)
    // Shift = round((4.5 - 25)/10) * 10 = round(-2.05) * 10 = -20
    // New x = 25 - 20 = 5.0
    EXPECT_NEAR(coords[0], 5.0, 0.5);
    EXPECT_NEAR(coords[1], 5.0, 0.5);
    EXPECT_NEAR(coords[2], 5.0, 0.5);

    // The shifted atom is inside the grid with room for the padding, so no padded
    // grid is built and there is nothing to own.
    EXPECT_EQ(result, nullptr);
    delete result;
}

TEST(GridOpsTest, WrapAndPadGridCreatesPaddedGrid) {
    // Small 5x5x5 grid, spacing 1.0, first node at (0,0,0)
    OESystem::OESkewGrid grid = MakeCubicGrid(5u, 1.0, 0.0);

    // Fill with constant value 42.0
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        values[i] = 42.0f;
    }

    // Molecule at (2, 2, 2) with padding 5.0 will exceed the 5x5x5 grid
    auto mol = MakeTestMol(2.0, 2.0, 2.0);

    OESystem::OESkewGrid* result =
        wrap_and_pad_grid(grid, mol, 5.0, 5.0, 5.0, 5.0); // large padding forces pad

    // Padded grid should have been created
    ASSERT_NE(result, nullptr);

    // The padded grid should be larger than the original 5x5x5 grid
    EXPECT_GT(result->GetXDim(), grid.GetXDim());
    EXPECT_GT(result->GetYDim(), grid.GetYDim());
    EXPECT_GT(result->GetZDim(), grid.GetZDim());

    // The source is uniform, so every padded node -- interior, wrapped, or on the
    // cell face -- must carry the source value. Recomputing the expectation with
    // interpolate_density_periodic would put the function under test on both sides
    // of the comparison, and checking element 0 alone left a third of the fill
    // unexamined.
    const float* padded_values = result->GetValues();
    unsigned int wrong = 0u;
    float first_wrong = 0.0f;
    unsigned int first_wrong_index = 0u;
    for (unsigned int i = 0; i < result->GetSize(); ++i) {
        if (std::fabs(padded_values[i] - 42.0f) > 1e-3f) {
            if (wrong == 0u) {
                first_wrong = padded_values[i];
                first_wrong_index = i;
            }
            ++wrong;
        }
    }
    EXPECT_EQ(wrong, 0u) << wrong << " of " << result->GetSize()
                         << " padded nodes disagree with the uniform source; element "
                         << first_wrong_index << " holds " << first_wrong;

    delete result;
}

/// Build a skew grid with a distinct node interval on each axis, first node at the
/// Cartesian origin, filled with @p fill.
static OESystem::OESkewGrid MakeAnisotropicGrid(const unsigned int nx, const unsigned int ny,
                                                const unsigned int nz, const double sx,
                                                const double sy, const double sz,
                                                const float fill) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(nx, ny, nz));
    EXPECT_TRUE(grid.SetUnitCell(static_cast<float>(nx * sx), static_cast<float>(ny * sy),
                                 static_cast<float>(nz * sz), 90.0f, 90.0f, 90.0f, nx, ny, nz));
    EXPECT_TRUE(grid.SetMid(static_cast<float>((nx - 1) * sx / 2.0),
                            static_cast<float>((ny - 1) * sy / 2.0),
                            static_cast<float>((nz - 1) * sz / 2.0)));
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < grid.GetSize(); ++i) values[i] = fill;
    return grid;
}

TEST(GridOpsTest, WrapAndPadGridSizesEachAxisFromItsOwnNodeInterval) {
    // Per-axis sampling is the reason this carrier exists, and every other padding
    // test uses an isotropic grid, where collapsing all three intervals onto x's is
    // invisible. Distinct intervals give the three axes three different node counts
    // from one common extent.
    OESystem::OESkewGrid grid = MakeAnisotropicGrid(8u, 6u, 5u, 0.5, 1.0, 2.0, 7.0f);
    const GridParams gp = get_grid_params(grid);
    ASSERT_NEAR(gp.x_spacing, 0.5, 1e-5);
    ASSERT_NEAR(gp.y_spacing, 1.0, 1e-5);
    ASSERT_NEAR(gp.z_spacing, 2.0, 1e-5);

    // The atom sits at the grid centre, so no centroid shift runs; padding 2.0 puts
    // it outside the node span on x and forces the padding path.
    auto mol = MakeTestMol(1.75, 2.5, 4.0);
    std::unique_ptr<OESystem::OESkewGrid> result(wrap_and_pad_grid(grid, mol, 4.0, 6.0, 10.0, 2.0));
    ASSERT_NE(result, nullptr) << "expected the padding path, not the nullptr shortcut";

    // A 4.0 A extent on every axis, divided by that axis's own node interval:
    // ceil(4/0.5) + 1 = 9, ceil(4/1) + 1 = 5, ceil(4/2) + 1 = 3.
    EXPECT_EQ(result->GetXDim(), 9u);
    EXPECT_EQ(result->GetYDim(), 5u);
    EXPECT_EQ(result->GetZDim(), 3u);
    EXPECT_NEAR(result->GetXMid(), 1.75, 1e-5);
    EXPECT_NEAR(result->GetYMid(), 2.5, 1e-5);
    EXPECT_NEAR(result->GetZMid(), 4.0, 1e-5);

    const GridParams pad_gp = get_grid_params(*result);
    EXPECT_NEAR(pad_gp.x_spacing, 0.5, 1e-5);
    EXPECT_NEAR(pad_gp.y_spacing, 1.0, 1e-5);
    EXPECT_NEAR(pad_gp.z_spacing, 2.0, 1e-5);
    EXPECT_NEAR(pad_gp.x_origin, -0.25, 1e-5);
    EXPECT_NEAR(pad_gp.y_origin, 0.5, 1e-5);
    EXPECT_NEAR(pad_gp.z_origin, 2.0, 1e-5);

    const float* padded_values = result->GetValues();
    for (unsigned int i = 0; i < result->GetSize(); ++i) {
        EXPECT_NEAR(padded_values[i], 7.0f, 1e-3f) << "element " << i;
    }
}

TEST(GridOpsTest, WrapAndPadGridRejectsAPaddingTooSmallForTheNodeInterval) {
    // A padded axis needs two nodes before any interval can be derived from it. The
    // shortfall is the caller's padding against this grid's node interval, and the
    // message has to say so: deriving geometry from the one-node result blames the
    // source grid instead.
    OESystem::OESkewGrid grid = MakeTestGrid(); // spacing 1.0, node span [0, 9]
    auto mol = MakeTestMol(9.4, 4.5, 4.5);      // outside the span, so padding runs

    try {
        std::unique_ptr<OESystem::OESkewGrid> result(
            wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0, 0.0));
        FAIL() << "expected a zero padding around a single atom to be rejected";
    } catch (const GridError& e) {
        const std::string message = e.what();
        EXPECT_NE(message.find("padding"), std::string::npos) << message;
        EXPECT_NE(message.find("node interval"), std::string::npos) << message;
    }
}

TEST(GridOpsTest, LeavesAShiftedMoleculeAtALatticeTranslateWhenTheSizingThrows) {
    // The sizing errors are raised after the in-place shift, and the case above uses a
    // molecule the shift leaves alone, so nothing pinned where a molecule that is moved
    // ends up. The header promises the original position plus whole multiples of the
    // cell vectors -- a crystallographically equivalent place rather than a corrupted
    // one -- and that promise is what makes not rolling the shift back defensible.
    //
    // The atom sits one cell along x from the 9.4 A the case above uses, so
    // round((4.5 - 19.4) / 10) is -1 and the shift moves it by exactly one cell vector,
    // landing it where that case starts: past the node span, where a zero padding
    // cannot give the padded x axis a second node.
    constexpr double CELL = 10.0;
    OESystem::OESkewGrid grid = MakeTestGrid(); // spacing 1.0, node span [0, 9], centre 4.5
    auto mol = MakeTestMol(9.4 + CELL, 4.5, 4.5);

    OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms();
    std::array<float, 3> before{};
    mol.GetCoords(&(*atom), before.data());

    EXPECT_THROW(wrap_and_pad_grid(grid, mol, CELL, CELL, CELL, 0.0), GridError);

    std::array<float, 3> after{};
    mol.GetCoords(&(*atom), after.data());

    // Without a shift the assertion below would hold vacuously, on the very path the
    // case above already covers.
    ASSERT_NE(after[0], before[0]) << "no shift ran, so this case pins nothing";

    for (int i = 0; i < 3; ++i) {
        SCOPED_TRACE(i);
        const double displacement = static_cast<double>(after[i]) - static_cast<double>(before[i]);
        const double cells = displacement / CELL;
        EXPECT_NEAR(cells, std::round(cells), 1e-6)
            << "the molecule moved " << displacement << " A on this axis, which is not a"
            << " whole number of " << CELL << " A cell vectors";
    }
}

TEST(GridOpsTest, WrapAndPadGridRejectsACellTheGridDoesNotTile) {
    // The padded grid is filled by periodic sampling, so it inherits the periodic
    // path's precondition: the cell has to be n or n - 1 of the grid's own node
    // intervals. Twelve is neither, on a grid that samples ten.
    OESystem::OESkewGrid grid = MakeTestGrid(); // 10 nodes at spacing 1.0
    auto mol = MakeTestMol(4.5, 4.5, 4.5);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 12.0, 10.0, 10.0, 4.75), CellError);
}

TEST(GridOpsTest, WrapAndPadGridRejectsAnIncommensurateCellBeforeMovingTheMolecule) {
    // The cell's first use is the centroid shift, so that is what it has to be
    // valid for. Checked only on the sampling path, a molecule that fits after the
    // shift took the nullptr shortcut before any check ran: the caller got their
    // coordinates translated by a vector that is not a lattice vector of the map,
    // no padded grid, and no error. Here the wrong cell would move the atom to
    // x = 25 + round((4.5 - 25)/12) * 12 = 25 + round(-1.71) * 12 = 1.0 -- inside
    // the span with room for a 0.5 A padding -- where the correct cell puts it
    // at 5.0.
    OESystem::OESkewGrid grid = MakeTestGrid(); // 10 nodes at spacing 1.0, extent 10
    auto mol = MakeTestMol(25.0, 4.5, 4.5);

    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 12.0, 10.0, 10.0, 0.5), CellError);

    std::array<float, 3> coords{};
    OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms();
    mol.GetCoords(&(*atom), coords.data());
    EXPECT_FLOAT_EQ(coords[0], 25.0f) << "the molecule was moved by a rejected cell";
    EXPECT_FLOAT_EQ(coords[1], 4.5f);
    EXPECT_FLOAT_EQ(coords[2], 4.5f);
}

static OESystem::OESkewGrid MakeShiftedGrid(double shift) {
    OESystem::OESkewGrid grid = MakeCubicGrid(10u, 1.0, shift);
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < grid.GetSize(); ++i) {
        values[i] = 1.0f;
    }
    return grid;
}

TEST(GridOpsTest, DiffToCalcRejectsMismatchedGeometry) {
    OESystem::OESkewGrid obs = MakeShiftedGrid(0.0);
    OESystem::OESkewGrid diff = MakeShiftedGrid(5.0);
    EXPECT_THROW(diff_to_calc(obs, diff), GridError);
}

// The cell is now validated against the grid before the molecule is inspected, so
// these three pass MakeTestGrid's own sampled extent of 10 A. An arbitrary cell
// would reach CellError first and stop testing the heavy-atom contract.
TEST(GridOpsTest, WrapAndPadThrowsWhenTheMoleculeHasNoHeavyAtoms) {
    OEChem::OEGraphMol mol; // empty
    OESystem::OESkewGrid grid = MakeTestGrid();
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0), StructureError);
}

TEST(GridOpsTest, WrapAndPadThrowsForAMoleculeOfOnlyDummyAtoms) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(0); // Dummy atom (Z=0)
    const std::array<float, 3> coords = {4.5f, 4.5f, 4.5f};
    mol.SetCoords(atom, coords.data());

    OESystem::OESkewGrid grid = MakeTestGrid();
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0), StructureError);
}

TEST(GridOpsTest, WrapAndPadThrowsForAnAllHydrogenMolecule) {
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(1); // Hydrogen (Z=1)
    const std::array<float, 3> coords = {4.5f, 4.5f, 4.5f};
    mol.SetCoords(atom, coords.data());

    OESystem::OESkewGrid grid = MakeTestGrid();
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0), StructureError);
}

TEST(GridOpsTest, WrapAndPadReturnsNullptrOnlyWhenNoPaddingIsNeeded) {
    // A molecule already well inside the grid needs no padding: nullptr means
    // "unchanged", and nothing else.
    OEChem::OEGraphMol mol;
    OEChem::OEAtomBase* atom = mol.NewAtom(6);
    const std::array<double, 3> coords = {4.5, 4.5, 4.5};
    mol.SetCoords(atom, coords.data());

    OESystem::OESkewGrid grid = MakeTestGrid();
    std::unique_ptr<OESystem::OESkewGrid> result(wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0));
    EXPECT_EQ(result, nullptr);
}

/// Add a heavy atom at (x, y, z) to @p mol.
static void AddCarbon(OEChem::OEGraphMol& mol, const double x, const double y, const double z) {
    OEChem::OEAtomBase* atom = mol.NewAtom(6);
    const std::array<float, 3> coords = {static_cast<float>(x), static_cast<float>(y),
                                         static_cast<float>(z)};
    mol.SetCoords(atom, coords.data());
}

// The padded grid's geometry is built by hand -- the skew carrier has no
// extents-box constructor -- so it is asserted through wrap_and_pad_grid rather
// than by re-deriving it. Asserting against a separately constructed reference
// grid would pin the reference's behaviour and leave this arithmetic free.
TEST(WrapAndPadGrid, SizesThePaddedGridFromTheAtomExtent) {
    struct Case {
        const char* label;
        std::array<double, 3> atom_lo{}; ///< heavy atom at the low corner of the atom extent
        std::array<double, 3> atom_hi{}; ///< heavy atom at the high corner
        double padding;
        std::array<unsigned int, 3> dim{};
        std::array<double, 3> mid{};
        std::array<double, 3> node0{};
    };
    // Every case runs against MakeTestGrid: 10 nodes at spacing 1.0, node span
    // [0, 9], centre 4.5, cell 10. Each atom pair keeps its centroid inside half a
    // cell of that centre, so no coordinate shift runs and the extent is the pair's
    // bounding box grown by the padding.
    const std::array<Case, 3> CASES = {{
        // A whole number of node intervals: 10.0 A -> 11 nodes spanning 10.0 A.
        {"integral extent",
         {4.5, 4.5, 4.5},
         {4.5, 4.5, 4.5},
         5.0,
         {11u, 11u, 11u},
         {4.5, 4.5, 4.5},
         {-0.5, -0.5, -0.5}},
        // Nine and a half node intervals. A truncating count gives 10 nodes
        // spanning 9.0 A, a quarter of an Angstrom short at each face.
        {"fractional extent",
         {4.5, 4.5, 4.5},
         {4.5, 4.5, 4.5},
         4.75,
         {11u, 11u, 11u},
         {4.5, 4.5, 4.5},
         {-0.5, -0.5, -0.5}},
        // A different extent on each axis, so no axis can borrow another's count.
        {"per-axis extents",
         {1.0, 2.0, 3.0},
         {8.0, 6.0, 4.0},
         3.0,
         {14u, 11u, 8u},
         {4.5, 4.0, 3.5},
         {-2.0, -1.0, 0.0}},
    }};

    for (const Case& c : CASES) {
        SCOPED_TRACE(c.label);
        OESystem::OESkewGrid grid = MakeTestGrid();
        OEChem::OEGraphMol mol;
        AddCarbon(mol, c.atom_lo[0], c.atom_lo[1], c.atom_lo[2]);
        AddCarbon(mol, c.atom_hi[0], c.atom_hi[1], c.atom_hi[2]);

        std::unique_ptr<OESystem::OESkewGrid> padded(
            wrap_and_pad_grid(grid, mol, 10.0, 10.0, 10.0, c.padding));
        ASSERT_NE(padded, nullptr) << "expected the padding path, not the nullptr shortcut";

        EXPECT_EQ(padded->GetXDim(), c.dim[0]);
        EXPECT_EQ(padded->GetYDim(), c.dim[1]);
        EXPECT_EQ(padded->GetZDim(), c.dim[2]);
        EXPECT_NEAR(padded->GetXMid(), c.mid[0], 1e-5);
        EXPECT_NEAR(padded->GetYMid(), c.mid[1], 1e-5);
        EXPECT_NEAR(padded->GetZMid(), c.mid[2], 1e-5);

        const GridParams gp = get_grid_params(*padded);
        EXPECT_NEAR(gp.x_origin, c.node0[0], 1e-5);
        EXPECT_NEAR(gp.y_origin, c.node0[1], 1e-5);
        EXPECT_NEAR(gp.z_origin, c.node0[2], 1e-5);

        // The property the node count exists to satisfy: the padded node span
        // contains every atom with its padding. A truncated count breaks this on
        // the fractional case while still producing a plausible grid.
        //
        // The slack is the sizing code's own PAD_INTERVAL_COUNT_TOL against the
        // extent, not a tighter figure of this test's choosing. Snapping a
        // near-whole interval count deliberately accepts a shortfall of up to
        // that much -- a hundred-thousandth of an Angstrom on a ten-Angstrom
        // extent, far below any padding a caller would ask for -- and a test that
        // demanded more would be asserting a guarantee the code does not make.
        const std::array<double, 3> origin = {gp.x_origin, gp.y_origin, gp.z_origin};
        const std::array<double, 3> spacing = {gp.x_spacing, gp.y_spacing, gp.z_spacing};
        const std::array<unsigned int, 3> dim = {gp.x_dim, gp.y_dim, gp.z_dim};
        for (int i = 0; i < 3; ++i) {
            const double lo = std::min(c.atom_lo[i], c.atom_hi[i]) - c.padding;
            const double hi = std::max(c.atom_lo[i], c.atom_hi[i]) + c.padding;
            const double slack = PAD_INTERVAL_COUNT_TOL * (hi - lo);
            EXPECT_LE(origin[i], lo + slack)
                << "axis " << i << " node span starts inside the required extent";
            EXPECT_GE(origin[i] + (dim[i] - 1) * spacing[i], hi - slack)
                << "axis " << i << " node span ends inside the required extent";
        }
    }
}
