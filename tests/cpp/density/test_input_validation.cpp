/// Rejection tests for every validation throw site added in Phase 1.
///
/// Named test_input_validation to avoid confusion with the unrelated
/// tests/python/test_validation.py, which validates scores against reference
/// data.
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <oegrid.h>

#include "detail/miller.h"
#include "vallis/bio/density/density_calculator.h"
#include "vallis/bio/density/error.h"
#include "vallis/bio/density/map_ops.h"
#include "vallis/bio/density/metric.h"
#include "vallis/bio/density/options.h"
#include "vallis/chem/grid/error.h"
#include "vallis/chem/grid/grid.h"
#include "vallis/chem/grid/symop.h"
#include "vallis/chem/grid/unit_cell.h"

#include "fixtures.h"

using namespace vallis::bio::density;
using namespace vallis::chem::grid;
using vallis::bio::density::test::MakeAtomMol;
using vallis::bio::density::test::MakeEmptyGrid;
using vallis::bio::density::test::MakeGaussianGrid;

// ---- Orthorhombic lattice constraint (Task 9) ----

TEST(OrthorhombicGuardTest, AcceptsOrthorhombicCells) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    EXPECT_NO_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0), symops));
    EXPECT_NO_THROW(DensityCalculator(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0), symops));
}

TEST(OrthorhombicGuardTest, RejectsMonoclinicAndTriclinicCells) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 105.0, 90.0), symops),
                 CellError);
    EXPECT_THROW(DensityCalculator(UnitCell(10.0, 10.0, 15.0, 90.0, 90.0, 120.0), symops),
                 CellError);
    EXPECT_THROW(DensityCalculator(UnitCell(10.0, 12.0, 14.0, 88.0, 95.0, 101.0), symops),
                 CellError);
}

TEST(OrthorhombicGuardTest, ToleranceIsOnTheCosineNotTheAngle) {
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    // cos(90 deg) is ~6.1e-17 in IEEE-754: well inside the tolerance.
    EXPECT_NO_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0), symops));
    // cos(90.00000001 deg) is ~1.7e-10: inside the cosine tolerance, would fail
    // a degree tolerance. This case distinguishes the two rules.
    EXPECT_NO_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.00000001, 90.0, 90.0), symops));
    // cos(90.0000001 deg) is ~1.7e-9: outside the cosine tolerance (note: one
    // fewer decimal place in the angle, 10x larger cosine).
    EXPECT_THROW(DensityCalculator(UnitCell(20.0, 25.0, 30.0, 90.0000001, 90.0, 90.0), symops),
                 CellError);
}

TEST(OrthorhombicGuardTest, CellValidityIsCheckedBeforeTheLatticeType) {
    // A cell that is both invalid and non-orthorhombic should report the
    // geometric failure, which is the more specific diagnosis. UnitCell's
    // members are public and mutable, so we construct a valid cell then mutate
    // it to reach DensityCalculator's constructor (passing angles=(150,150,150)
    // directly to UnitCell(...) throws before DensityCalculator is entered).
    std::vector<SymOp> symops = SymOp::ParseAll("x,y,z");
    UnitCell cell(20.0, 25.0, 30.0, 90.0, 90.0, 90.0);
    cell.alpha = 150.0;
    cell.beta = 150.0;
    cell.gamma = 150.0;
    try {
        const DensityCalculator calc(cell, symops);
        FAIL() << "expected CellError";
    } catch (const CellError& e) {
        EXPECT_NE(std::string(e.what()).find("geometrically impossible"), std::string::npos)
            << "got: " << e.what();
    }
}

// ---- QScoreOptions validation ----

TEST(QScoreOptionsValidationTest, AcceptsTheDefaults) {
    QScoreOptions options;
    EXPECT_GT(options.GetSigma(), 0.0);
    EXPECT_GT(options.GetRadialStep(), 0.0);
    EXPECT_GT(options.GetMaxRadius(), 0.0);
    EXPECT_GE(options.GetNumPoints(), 1u);
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveSigma) {
    QScoreOptions options;
    const double default_value = options.GetSigma();
    EXPECT_THROW(options.SetSigma(0.0), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetSigma(), default_value); // Field unchanged after rejection
    EXPECT_THROW(options.SetSigma(-0.5), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetSigma(), default_value); // Still unchanged
    EXPECT_NO_THROW(options.SetSigma(0.8));
    EXPECT_DOUBLE_EQ(options.GetSigma(), 0.8);
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveRadialStep) {
    // A non-positive step makes the radial sweep never advance: the process
    // hangs rather than returning a wrong number.
    QScoreOptions options;
    const double default_value = options.GetRadialStep();
    EXPECT_THROW(options.SetRadialStep(0.0), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetRadialStep(), default_value); // Field unchanged after rejection
    EXPECT_THROW(options.SetRadialStep(-0.1), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetRadialStep(), default_value); // Still unchanged
    EXPECT_NO_THROW(options.SetRadialStep(0.25));
    EXPECT_DOUBLE_EQ(options.GetRadialStep(), 0.25);
}

TEST(QScoreOptionsValidationTest, RejectsNonPositiveMaxRadius) {
    QScoreOptions options;
    const double default_value = options.GetMaxRadius();
    EXPECT_THROW(options.SetMaxRadius(0.0), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetMaxRadius(), default_value); // Field unchanged after rejection
    EXPECT_THROW(options.SetMaxRadius(-2.0), std::invalid_argument);
    EXPECT_DOUBLE_EQ(options.GetMaxRadius(), default_value); // Still unchanged
    EXPECT_NO_THROW(options.SetMaxRadius(3.0));
    EXPECT_DOUBLE_EQ(options.GetMaxRadius(), 3.0);
}

TEST(QScoreOptionsValidationTest, RejectsZeroSamplePoints) {
    QScoreOptions options;
    const unsigned int default_value = options.GetNumPoints();
    EXPECT_THROW(options.SetNumPoints(0), std::invalid_argument);
    EXPECT_EQ(options.GetNumPoints(), default_value); // Field unchanged after rejection
    EXPECT_NO_THROW(options.SetNumPoints(1));
    EXPECT_EQ(options.GetNumPoints(), 1u);
    EXPECT_NO_THROW(options.SetNumPoints(16));
    EXPECT_EQ(options.GetNumPoints(), 16u);
}

TEST(QScoreOptionsValidationTest, RejectsNonFiniteValues) {
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double pos_inf = std::numeric_limits<double>::infinity();
    const double neg_inf = -std::numeric_limits<double>::infinity();
    QScoreOptions options;
    EXPECT_THROW(options.SetSigma(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(pos_inf), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(neg_inf), std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(pos_inf), std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(neg_inf), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(pos_inf), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(neg_inf), std::invalid_argument);
}

TEST(QScoreOptionsValidationTest, RejectsARadialStepBelowTheShellKeyResolution) {
    // Shell keys are round(R * 1e6), so steps below 1e-6 alias distinct shells onto
    // one key; subnormal steps cannot advance the accumulator at all.
    QScoreOptions options;
    EXPECT_THROW(options.SetRadialStep(std::numeric_limits<double>::denorm_min()),
                 std::invalid_argument);
    EXPECT_THROW(options.SetRadialStep(1e-9), std::invalid_argument);
    EXPECT_NO_THROW(options.SetRadialStep(MIN_RADIAL_STEP));
    EXPECT_NO_THROW(options.SetRadialStep(0.25));
}

TEST(QScoreOptionsValidationTest, RejectsAMaxRadiusThatOverflowsTheShellKey) {
    // (2147.47 + 0.01) * 1e6 is the largest shell key that fits in int.
    QScoreOptions options;
    EXPECT_THROW(options.SetMaxRadius(2148.0), std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(std::numeric_limits<double>::max()), std::invalid_argument);
    EXPECT_NO_THROW(options.SetMaxRadius(MAX_RADIUS_LIMIT));
    EXPECT_NO_THROW(options.SetMaxRadius(3.0));
}

TEST(QScoreOptionsValidationTest, RejectsAnAbsurdSamplePointCount) {
    QScoreOptions options;
    EXPECT_THROW(options.SetNumPoints(std::numeric_limits<unsigned int>::max()),
                 std::invalid_argument);
    EXPECT_THROW(options.SetNumPoints(MAX_NUM_POINTS + 1), std::invalid_argument);
    EXPECT_NO_THROW(options.SetNumPoints(MAX_NUM_POINTS));
    EXPECT_NO_THROW(options.SetNumPoints(8));
}

TEST(QScoreOptionsValidationTest, RejectsNegativeZeroAndNegativeSubnormals) {
    // -0.0 compares <= 0.0, so it is already refused; pin that so a future rewrite
    // of the predicate cannot quietly start accepting it.
    QScoreOptions options;
    EXPECT_THROW(options.SetSigma(-0.0), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(-std::numeric_limits<double>::denorm_min()),
                 std::invalid_argument);
    EXPECT_THROW(options.SetMaxRadius(-0.0), std::invalid_argument);
}

// ---- Enum-valued setters reject values their enum does not declare ----
//
// A scoped enum with underlying type `int` can hold any int. `static_cast<AtomRadius>(42)`
// and `static_cast<RadialSampling>(42)` are valid values of their types, and SWIG hands
// one straight through from `SetAtomRadiusMethod(42)` in Python without a cast. Every
// switch over these enums is written without a `default:` label, which is what makes a
// future enumerator a -Wswitch warning; that property says nothing about values the enum
// does not declare, so the setters are where those are closed.

TEST(EnumSetterValidationTest, RsccRejectsAnUndeclaredAtomRadius) {
    // Before this guard the undeclared value matched no arm of the radius switch in
    // `rscc`, leaving `double radius;` indeterminate where get_atom_grid_points consumes
    // it. Measured on a Gaussian grid against a matching calc grid, `overall` came back
    // as a confident 1.0 -- a perfect model-to-map fit -- beside `by_atom` entries that
    // were all NaN.
    RsccOptions options;
    const AtomRadius default_value = options.GetAtomRadiusMethod();
    for (int undeclared : {42, 999, -1}) {
        EXPECT_THROW(options.SetAtomRadiusMethod(static_cast<AtomRadius>(undeclared)),
                     std::invalid_argument)
            << "accepted " << undeclared;
        EXPECT_EQ(options.GetAtomRadiusMethod(), default_value)
            << "field moved after rejecting " << undeclared;
    }
}

TEST(EnumSetterValidationTest, RsrRejectsAnUndeclaredAtomRadius) {
    // RsrOptions carries its own copy of the setter, so it needs its own case: the two
    // classes share the enum but not the code.
    RsrOptions options;
    const AtomRadius default_value = options.GetAtomRadiusMethod();
    for (int undeclared : {42, 999, -1}) {
        EXPECT_THROW(options.SetAtomRadiusMethod(static_cast<AtomRadius>(undeclared)),
                     std::invalid_argument)
            << "accepted " << undeclared;
        EXPECT_EQ(options.GetAtomRadiusMethod(), default_value)
            << "field moved after rejecting " << undeclared;
    }
}

TEST(EnumSetterValidationTest, StillAcceptsEveryDeclaredAtomRadius) {
    // The accepting half. All four enumerators must round-trip through both setters,
    // including ADAPTIVE on RsccOptions: rscc rejects that model when it scores, not when
    // it is configured, and moving the rejection into the setter would be a second
    // behavior change rather than the hole this closes.
    for (AtomRadius declared :
         {AtomRadius::FIXED, AtomRadius::SCALED, AtomRadius::BINNED, AtomRadius::ADAPTIVE}) {
        RsccOptions rscc_options;
        EXPECT_NO_THROW(rscc_options.SetAtomRadiusMethod(declared));
        EXPECT_EQ(rscc_options.GetAtomRadiusMethod(), declared);

        RsrOptions rsr_options;
        EXPECT_NO_THROW(rsr_options.SetAtomRadiusMethod(declared));
        EXPECT_EQ(rsr_options.GetAtomRadiusMethod(), declared);
    }
}

TEST(EnumSetterValidationTest, ARejectedAtomRadiusLeavesScoringOnTheDeclaredModel) {
    // The proof that no path can reach an indeterminate radius from the public API: the
    // rejected set leaves the options carrying their previous model, so the scores are
    // bit-identical to a pristine object's and no atom scores NaN. The same sequence
    // returned overall = 1.0 with every by_atom entry NaN before the setter validated.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);
    const OESystem::OESkewGrid calc = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);

    RsccOptions pristine;
    const DensityScoreResult reference = rscc(mol, obs, 2.0, nullptr, &calc, pristine);

    RsccOptions poked;
    EXPECT_THROW(poked.SetAtomRadiusMethod(static_cast<AtomRadius>(42)), std::invalid_argument);
    const DensityScoreResult after = rscc(mol, obs, 2.0, nullptr, &calc, poked);

    EXPECT_DOUBLE_EQ(after.overall, reference.overall);
    ASSERT_EQ(after.by_atom.size(), reference.by_atom.size());
    for (const auto& [idx, value] : reference.by_atom) {
        ASSERT_EQ(after.by_atom.count(idx), 1u) << "atom " << idx << " went missing";
        EXPECT_FALSE(std::isnan(after.by_atom.at(idx))) << "atom " << idx << " scored NaN";
        EXPECT_DOUBLE_EQ(after.by_atom.at(idx), value);
    }
}

TEST(EnumSetterValidationTest, QScoreRejectsAnUndeclaredRadialSampling) {
    QScoreOptions options;
    const RadialSampling default_value = options.GetRadialSampling();
    for (int undeclared : {42, 999, -1}) {
        EXPECT_THROW(options.SetRadialSampling(static_cast<RadialSampling>(undeclared)),
                     std::invalid_argument)
            << "accepted " << undeclared;
        EXPECT_EQ(options.GetRadialSampling(), default_value)
            << "field moved after rejecting " << undeclared;
    }
}

TEST(EnumSetterValidationTest, StillAcceptsEveryDeclaredRadialSampling) {
    for (RadialSampling declared : {RadialSampling::FIXED, RadialSampling::ADAPTIVE}) {
        QScoreOptions options;
        EXPECT_NO_THROW(options.SetRadialSampling(declared));
        EXPECT_EQ(options.GetRadialSampling(), declared);
    }
}

TEST(EnumSetterValidationTest, ARejectedRadialSamplingLeavesTheFixedSweepGuarded) {
    // An undeclared sampling mode took the `else` arm of both branches in `qscore`: it
    // was validated as adaptive, which consults neither the step nor the maximum radius
    // in the options, and then executed as fixed, which uses both. The fixed sweep's
    // guard was therefore never applied to the parameters the sweep actually ran on.
    // Measured with step 1.0 and max_radius 0.1, that returned overall = nan silently
    // where RadialSampling::FIXED raised GridError.
    QScoreOptions options;
    options.SetRadialStep(1.0);
    options.SetMaxRadius(0.1);
    EXPECT_THROW(options.SetRadialSampling(static_cast<RadialSampling>(42)), std::invalid_argument);

    OESystem::OESkewGrid grid = MakeGaussianGrid(0.0, 0.0, 0.0, options.GetSigma(), 3.0, 0.5);
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    EXPECT_THROW(qscore(mol, grid, 2.0, nullptr, options), GridError);
}

// ---- CoverageOptions validation ----

TEST(CoverageOptionsValidationTest, RejectsNonFiniteSigma) {
    // A NaN sigma makes `mean + sigma * stddev` NaN, every `rho >= threshold`
    // comparison false, and coverage returns a completely plausible 0.0.
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    CoverageOptions options;
    const double default_value = options.GetSigma();
    EXPECT_THROW(options.SetSigma(nan_value), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_THROW(options.SetSigma(-std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_EQ(options.GetSigma(), default_value); // Field unchanged after rejection
}

TEST(CoverageOptionsValidationTest, StillAcceptsZeroAndNegativeSigma) {
    // The accepting half of the boundary, and the reason this guard is weaker than
    // QScoreOptions::SetSigma. Coverage's sigma multiplies stddev in
    // `mean + sigma * stddev`: zero thresholds at the mean and a negative value
    // thresholds below it. Both are meaningful requests, so narrowing this guard to
    // match Q-score's would be a regression, not a consistency fix.
    CoverageOptions options;
    EXPECT_NO_THROW(options.SetSigma(0.0));
    EXPECT_EQ(options.GetSigma(), 0.0);
    EXPECT_NO_THROW(options.SetSigma(-1.0));
    EXPECT_EQ(options.GetSigma(), -1.0);
    EXPECT_NO_THROW(options.SetSigma(1.5));
    EXPECT_EQ(options.GetSigma(), 1.5);
}

// ---- Resolution validation at the five public entry points ----

TEST(ResolutionValidationTest, EveryEntryPointRejectsNonFiniteResolution) {
    // NaN <= 0.0 and +inf <= 0.0 are both false, so the old sign-only guard passed
    // them through. fc_density then returned an all-zero grid with no exception.
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double pos_inf = std::numeric_limits<double>::infinity();

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);
    const OESystem::OESkewGrid calc = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);

    for (double bad : {nan_value, pos_inf, -pos_inf, 0.0, -1.0}) {
        EXPECT_THROW(rscc(mol, obs, bad, nullptr, &calc), GridError) << "resolution " << bad;
        EXPECT_THROW(rsr(mol, obs, bad, nullptr, &calc), GridError) << "resolution " << bad;
        EXPECT_THROW(qscore(mol, obs, bad), GridError) << "resolution " << bad;
        EXPECT_THROW(ediam(mol, obs, bad), GridError) << "resolution " << bad;

        DensityCalculator density(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0),
                                  SymOp::ParseAll("x,y,z"));
        EXPECT_THROW(density.Calculate(mol, obs, bad), GridError) << "resolution " << bad;
    }
}

TEST(ResolutionValidationTest, StillAcceptsAFinitePositiveResolution) {
    // The accepting half: one shared guard must not narrow what the five entry
    // points take.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);
    const OESystem::OESkewGrid calc = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);

    EXPECT_NO_THROW(rscc(mol, obs, 2.0, nullptr, &calc));
    EXPECT_NO_THROW(rsr(mol, obs, 2.0, nullptr, &calc));
    EXPECT_NO_THROW(qscore(mol, obs, 2.0));
    EXPECT_NO_THROW(ediam(mol, obs, 2.0));

    DensityCalculator density(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0),
                              SymOp::ParseAll("x,y,z"));
    EXPECT_NO_THROW(delete density.Calculate(mol, obs, 2.0));
}

// ---- DensityCalculator numeric argument bounds ----

TEST(DensityCalculatorValidationTest, RejectsAnUnboundedScaleShellCount) {
    // n_scale_shells is unsigned: at UINT_MAX, `n_scale_shells + 1` wraps to 0, the
    // shell-edge vector is empty, and `i <= UINT_MAX` never ends -- a non-terminating
    // loop writing past the end of an empty vector on every iteration.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 3.0, 1.0);
    DensityCalculator density(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0),
                              SymOp::ParseAll("x,y,z"));

    EXPECT_THROW(density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false, 0), GridError);
    EXPECT_THROW(density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false, MAX_SCALE_SHELLS + 1),
                 GridError);
    EXPECT_THROW(density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false,
                                   std::numeric_limits<unsigned int>::max()),
                 GridError);
}

TEST(DensityCalculatorValidationTest, StillAcceptsScaleShellCountsUpToTheLimit) {
    // The accepting half of the bound. MAX_SCALE_SHELLS itself must work, or the
    // guard has narrowed the usable range rather than closing the wrap.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 3.0, 1.0);
    DensityCalculator density(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0),
                              SymOp::ParseAll("x,y,z"));

    EXPECT_NO_THROW(delete density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false, 1));
    EXPECT_NO_THROW(delete density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false, 4));
    EXPECT_NO_THROW(
        delete density.Calculate(mol, obs, 2.0, nullptr, 0.35, 46.0, false, MAX_SCALE_SHELLS));
}

TEST(DensityCalculatorValidationTest, RejectsASpacingCoarserThanTheCell) {
    // round(2.0 / 5.0) is 0, so the FFT grid would be 0 x 0 x 0: `% nx` is a division
    // by zero (SIGFPE on x86-64) and the allocation is zero-sized. Every other guard
    // on this path passes.
    //
    // Assert on the message, not just the type. A bare EXPECT_THROW(GridError)
    // cannot tell this guard from a GridError thrown further down the same path:
    // when the FFT was FFTW, deleting the guard left the test passing on arm64
    // because the zero-sized geometry reached the planner and failed there
    // instead. Naming the branch is what makes the guard's absence visible.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 5.0, 5.0);
    DensityCalculator density(UnitCell(2.0, 2.0, 2.0, 90.0, 90.0, 90.0), SymOp::ParseAll("x,y,z"));

    try {
        delete density.Calculate(mol, obs, 2.0);
        FAIL() << "expected GridError for a spacing coarser than the cell";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("too coarse"), std::string::npos)
            << "rejected by the wrong branch: " << error.what();
    }
}

TEST(DensityCalculatorValidationTest, StillAcceptsOneNodeIntervalSpanningTheCellEdge) {
    // One point per axis is the smallest usable grid; the guard rejects below it, not
    // at it. A 1.5 A cell at a 1.5 A node interval is one sample per axis.
    //
    // The cell was 2 A here while the count came from round(edge / spacing), which
    // reached 1 from a 33% disagreement between the map's sampling and the cell's.
    // The per-axis derivation checks that agreement rather than rounding past it, so
    // the count of one now has to be an exact count of one.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 4.5, 1.5);
    DensityCalculator density(UnitCell(1.5, 1.5, 1.5, 90.0, 90.0, 90.0), SymOp::ParseAll("x,y,z"));

    EXPECT_NO_THROW(delete density.Calculate(mol, obs, 2.0));
}

TEST(DensityCalculatorValidationTest, RejectsAResolutionThatExplodesTheMillerBox) {
    // A tiny but finite resolution passes require_usable_resolution and then sizes a
    // triple loop as (2*ceil(a/resolution)+1)^3. Every value here hung the process
    // before the bound existed, and 1e-9 A is an ordinary double rather than a
    // subnormal -- the loop diverges long before 1/resolution overflows, so this is
    // not a subnormal or an overflow special case.
    //
    // Assert on the message, not just the type: several other GridError sites sit on
    // this path, and a bare EXPECT_THROW could not tell the box bound from any of them.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(0.0, 0.0, 0.0, 1.0, 3.0, 0.5);
    DensityCalculator density(UnitCell(2.0, 2.0, 2.0, 90.0, 90.0, 90.0), SymOp::ParseAll("x,y,z"));

    for (double tiny : {1e-9, 1e-300, std::numeric_limits<double>::denorm_min()}) {
        try {
            delete density.Calculate(mol, obs, tiny);
            FAIL() << "expected GridError for resolution " << tiny;
        } catch (const GridError& error) {
            EXPECT_NE(std::string(error.what()).find("Miller-index box"), std::string::npos)
                << "rejected by the wrong branch at resolution " << tiny << ": " << error.what();
        }
    }
}

TEST(DensityCalculatorValidationTest, StillAcceptsRealCrystallographicMillerBoxes) {
    // The accepting half of the bound, in two parts.
    //
    // The two reference geometries are asserted as arithmetic on the constant rather
    // than run end to end: a 200 A cell at 1.0 A is a legal request that allocates
    // gigabytes, so calling Calculate on it would make this a memory test rather than a
    // bound test. Narrowing MAX_MILLER_BOX_POINTS to anything under 6.5e7 -- the kind of
    // "tighten it a bit" edit this guard invites -- fails here. The expressions mirror
    // generate_miller_indices' own `a * (1.0 / resolution)` so a rounding difference in
    // ceil cannot make the test disagree with the code it pins.
    const auto box_points = [](double edge, double resolution) {
        const double extent = std::ceil(edge * (1.0 / resolution));
        return (2.0 * extent + 1.0) * (2.0 * extent + 1.0) * (2.0 * extent + 1.0);
    };
    EXPECT_LE(box_points(200.0, 1.0), MAX_MILLER_BOX_POINTS);
    EXPECT_LE(box_points(100.0, 0.8), MAX_MILLER_BOX_POINTS);

    // And one cell small enough to run all the way through, so the guard is shown to
    // pass real work rather than merely to hold a large number.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 5.0, 5.0, 5.0);
    const OESystem::OESkewGrid obs = MakeGaussianGrid(5.0, 5.0, 5.0, 1.0, 3.0, 1.0);
    DensityCalculator density(UnitCell(10.0, 10.0, 10.0, 90.0, 90.0, 90.0),
                              SymOp::ParseAll("x,y,z"));
    EXPECT_NO_THROW(delete density.Calculate(mol, obs, 0.8));
}

TEST(DensityCalculatorValidationTest, KeepsEveryMillerIndexInsideTheResolutionShell) {
    // MAX_MILLER_BOX_POINTS bounds the product of the three extents, not any one of
    // them, so a cell with one long edge and two short ones drives h far past the point
    // where `h * h` fits in an int while the box stays orders of magnitude under the
    // limit. s2 was accumulated from int products; the overflow wrapped it negative,
    // which passes `s2 <= s_max2` and admitted reflections from outside the shell. The
    // grid that came back looked plausible and was wrong, so the failure this pins is
    // silent -- nothing throws, and only the returned indices show it.
    //
    // a = 50000 A at 1.0 A gives extents 50000, 1, 1 and a box of 100001 * 3 * 3 =
    // 900009 points, about 222x under MAX_MILLER_BOX_POINTS. No tightening of that
    // constant reaches this case, which is why the fix is in the arithmetic instead.
    const double a = 50000.0, b = 1.0, c = 1.0, resolution = 1.0;
    const double s_max2 = (1.0 / resolution) * (1.0 / resolution);

    const auto indices = detail::generate_miller_indices(a, b, c, resolution);
    ASSERT_FALSE(indices.empty());

    // Largest |h| whose square still fits in an int, floor(sqrt(INT_MAX)) = 46340.
    const int MAX_NON_OVERFLOWING_INDEX =
        static_cast<int>(std::sqrt(static_cast<double>(std::numeric_limits<int>::max())));

    // Recomputed in double from h, k, l rather than read back from `stol2`, which is
    // derived from the very expression under test and would let a wrapped value certify
    // itself.
    int out_of_shell = 0;
    int max_abs_h = 0;
    detail::MillerIndex worst{0, 0, 0, 0.0};
    double worst_s2 = 0.0;
    for (const auto& index : indices) {
        const int abs_h = index.h < 0 ? -index.h : index.h;
        if (abs_h > max_abs_h) max_abs_h = abs_h;

        const double hd = index.h, kd = index.k, ld = index.l;
        const double s2 = (hd * hd) / (a * a) + (kd * kd) / (b * b) + (ld * ld) / (c * c);
        if (s2 > s_max2) {
            if (out_of_shell == 0) {
                worst = index;
                worst_s2 = s2;
            }
            ++out_of_shell;
        }
    }

    // Without an index past the int-square limit the overflow cannot occur and the
    // assertion below would hold for a reason unrelated to the defect. Asserted rather
    // than expected so a cell edited to a safe size fails here instead of passing
    // vacuously downstream.
    ASSERT_GT(max_abs_h, MAX_NON_OVERFLOWING_INDEX)
        << "cell no longer drives an extent past " << MAX_NON_OVERFLOWING_INDEX
        << ", so this test cannot observe the overflow it exists to pin";

    EXPECT_EQ(out_of_shell, 0) << out_of_shell << " of " << indices.size()
                               << " returned indices lie outside the " << resolution
                               << " A shell; first is (" << worst.h << ", " << worst.k << ", "
                               << worst.l << ") at s2 = " << worst_s2 << ", over the limit of "
                               << s_max2;
}

// ---- wrap_and_pad_grid cell-edge validation ----

TEST(WrapAndPadValidationTest, RejectsZeroOrNonFiniteCellEdges) {
    // fmod(x, 0.0) is NaN, so a zero edge filled the padded grid with NaN voxels and
    // returned it. The old ternary guarded the centroid shift only.
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double pos_inf = std::numeric_limits<double>::infinity();

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid grid(MakeEmptyGrid(5.0, 1.0));

    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 0.0, 5.0, 5.0), CellError);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 5.0, 0.0, 5.0), CellError);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, 5.0, 5.0, 0.0), CellError);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, nan_value, 5.0, 5.0), CellError);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, pos_inf, 5.0, 5.0), CellError);
    EXPECT_THROW(wrap_and_pad_grid(grid, mol, -5.0, 5.0, 5.0), CellError);
}

TEST(WrapAndPadValidationTest, StillAcceptsPositiveCellEdges) {
    // The atom sits within `padding` of the grid edge, so this actually reaches the
    // periodic sampling rather than returning nullptr for "no padding needed" -- the
    // rejection test above throws before that point and cannot cover it. The grid is
    // 11 nodes at a 1.0 A interval, so 11.0 is the cell edge it samples; the centroid
    // sits 4.0 A from the grid centre, inside half a cell, so no shift runs and the
    // atom stays near the edge where padding is genuinely required.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 4.0, 4.0, 4.0);
    OESystem::OESkewGrid grid(MakeEmptyGrid(5.0, 1.0));
    float* values = grid.GetValues();
    for (unsigned int i = 0; i < grid.GetSize(); ++i) values[i] = 1.0f;

    std::unique_ptr<OESystem::OESkewGrid> padded;
    ASSERT_NO_THROW(padded.reset(wrap_and_pad_grid(grid, mol, 11.0, 11.0, 11.0)));
    ASSERT_NE(padded, nullptr) << "expected the padding path, not the nullptr shortcut";
    const float* padded_values = padded->GetValues();
    for (unsigned int i = 0; i < padded->GetSize(); ++i) {
        ASSERT_FALSE(std::isnan(padded_values[i])) << "NaN voxel at " << i;
    }
}

// ---- wrap_and_pad_grid padding and interval-count validation ----

TEST(WrapAndPadValidationTest, RejectsNonFiniteOrNegativePadding) {
    // padding grows the extent the padded grid is sized from, and that extent divides
    // by the node interval into a float-to-unsigned conversion, which is undefined
    // outside the range the type represents. Of the values below only +inf reached
    // that conversion before this guard existed: for this molecule the other four
    // make every needs_pad comparison false, so the function returned nullptr and
    // reported that the atoms already fit. Turning that silent answer into an error
    // is the behaviour this changes.
    //
    // Assert on the message. +inf does reach the sizing loop and is already rejected
    // there on this arm64 host -- see the interval-count case below -- so the
    // exception type alone cannot say which guard fired.
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    const double pos_inf = std::numeric_limits<double>::infinity();

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    const OESystem::OESkewGrid grid(MakeEmptyGrid(5.0, 1.0)); // 11 nodes at 1.0 A, cell 11

    // -1e-9 is here because the contract is non-negative rather than "not badly
    // negative": a negative padding shrinks the box the atoms have to fit inside,
    // whatever its magnitude. Zero stays admissible and is covered by
    // GridOpsTest.WrapAndPadGridRejectsAPaddingTooSmallForTheNodeInterval.
    for (const double bad : {nan_value, pos_inf, -pos_inf, -5.0, -1e-9}) {
        try {
            std::unique_ptr<OESystem::OESkewGrid> padded(
                wrap_and_pad_grid(grid, mol, 11.0, 11.0, 11.0, bad));
            FAIL() << "expected GridError for a padding of " << bad;
        } catch (const GridError& error) {
            EXPECT_NE(std::string(error.what()).find("finite non-negative padding"),
                      std::string::npos)
                << "rejected by the wrong branch at padding " << bad << ": " << error.what();
        }
    }
}

TEST(WrapAndPadValidationTest, RejectsAnIntervalCountNoGridDimensionCanHold) {
    // A valid padding is not sufficient: the atom extent is caller-controlled too, and
    // it reaches the same conversion. The two atoms below are 5e9 A apart, a separation
    // the two targets convert differently. Compiling the conversion for both: on this
    // arm64 host 5e9 saturates to UINT_MAX, whose `+ 1u` wraps to 0 and is caught by
    // the two-node guard; built for x86-64 it wraps modularly to 705032704, and the
    // dimension of 705032705 that follows passes that guard and reaches SetDim.
    //
    // So assert on the message: on this host the type is GridError with the bound
    // removed as well as with it, and only the message says which guard fired.
    //
    // The atoms straddle the grid centre, so no coordinate shift runs and the extent
    // under test is the pair's own separation.
    OEChem::OEGraphMol mol = MakeAtomMol(6, -2.5e9, 0.0, 0.0);
    OEChem::OEAtomBase* far_atom = mol.NewAtom(6);
    const std::array<double, 3> far_coords = {2.5e9, 0.0, 0.0};
    mol.SetCoords(far_atom, far_coords.data());

    const OESystem::OESkewGrid grid(MakeEmptyGrid(5.0, 1.0)); // 11 nodes at 1.0 A, cell 11

    try {
        std::unique_ptr<OESystem::OESkewGrid> padded(
            wrap_and_pad_grid(grid, mol, 11.0, 11.0, 11.0, 0.0));
        FAIL() << "expected GridError for a 5e9 A atom extent at a 1 A node interval";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("no grid dimension can hold"), std::string::npos)
            << "rejected by the wrong branch: " << error.what();
    }
}

TEST(WrapAndPadValidationTest, RejectsAPaddedCellEdgeNoFloatCanHold) {
    // The interval count is not the only quantity the sizing narrows. The padded
    // grid's cell edge is pad_dim times the source node interval, and OESkewGrid
    // takes it as a float. A count well inside MAX_PAD_INTERVALS still drives that
    // conversion out of range when the source grid is sampled coarsely enough: the
    // count divides the extent by the interval and the edge multiplies it back, so
    // the count bound does not constrain the edge.
    //
    // The source grid is two nodes at a 2^126 A interval, which is a cell edge of
    // 2^127 A that a float holds exactly. A padding of 2^127 A gives an extent of
    // 2^128 A, four intervals, five nodes, and a padded edge of 5 * 2^126 =
    // 4.25e38 A, past the 3.40e38 a float holds -- while the count of 4 is nine
    // orders inside the interval bound. The cell edge, the node interval and the
    // padding are all powers of two, so the interval the node walk derives is
    // exact and the count is exactly 4.
    //
    // Assert on the message. The two-node guard and the interval-count guard raise
    // GridError from this same loop, so the type alone cannot say which fired.
    const float cell_edge = 0x1p127f; // 1.70141e38 A over two nodes
    OESystem::OESkewGrid grid;
    ASSERT_TRUE(grid.SetDim(2u, 2u, 2u));
    ASSERT_TRUE(grid.SetUnitCell(cell_edge, cell_edge, cell_edge, 90.0f, 90.0f, 90.0f, 2u, 2u, 2u));
    ASSERT_TRUE(grid.SetMid(0.0f, 0.0f, 0.0f));

    // The atom sits at the grid centre, so no coordinate shift runs and the extent
    // under test is the padding's alone.
    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);

    try {
        std::unique_ptr<OESystem::OESkewGrid> padded(
            wrap_and_pad_grid(grid, mol, cell_edge, cell_edge, cell_edge, 0x1p127));
        FAIL() << "expected GridError for a padded cell edge past the float maximum";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("which no float can hold"), std::string::npos)
            << "rejected by the wrong branch: " << error.what();
    }
}

// ---- wrap_and_pad_grid centroid-shift validation ----

namespace {

/// Every atom's coordinates in iteration order, for asserting that a rejected
/// call left the caller's molecule alone.
std::vector<float> AtomCoords(OEChem::OEMolBase& mol) {
    std::vector<float> out;
    std::array<float, 3> coords{};
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        mol.GetCoords(&(*atom), coords.data());
        out.push_back(coords[0]);
        out.push_back(coords[1]);
        out.push_back(coords[2]);
    }
    return out;
}

/// A two-node cubic grid with the given cell edge, centred at `xmid` on x and
/// at the origin on the other two axes.
OESystem::OESkewGrid MakeHugeCellGrid(const float cell_edge, const float xmid) {
    OESystem::OESkewGrid grid;
    EXPECT_TRUE(grid.SetDim(2u, 2u, 2u));
    EXPECT_TRUE(grid.SetUnitCell(cell_edge, cell_edge, cell_edge, 90.0f, 90.0f, 90.0f, 2u, 2u, 2u));
    EXPECT_TRUE(grid.SetMid(xmid, 0.0f, 0.0f));
    return grid;
}

} // namespace

TEST(WrapAndPadValidationTest, RejectsACentroidShiftNoFloatCoordinateCanHold) {
    // The shift is computed in double and stored back as a float, and nothing
    // bounded that narrowing. The atom below sits half a cell short of the grid
    // centre, so std::round takes the shift to one full cell edge and the sum
    // lands past the float maximum. Without this guard the conversion saturated
    // on this host, the infinity was written into the caller's molecule, and what
    // the caller saw was the sizing guard rejecting the infinite extent that
    // produced -- an error raised over coordinates the call had already replaced.
    //
    // The grid centre is placed below the float maximum by half the cell edge's
    // node interval, so the grid's own node coordinates stay finite and the shift
    // is the only thing that overflows.
    const float cell_edge = 0x1p127f; // 1.70141e38 A over two nodes
    const float grid_mid = std::numeric_limits<float>::max() - 0x1p125f;
    const OESystem::OESkewGrid grid = MakeHugeCellGrid(cell_edge, grid_mid);

    const double atom_x = static_cast<double>(grid_mid) - 0.5 * static_cast<double>(cell_edge);
    OEChem::OEGraphMol mol = MakeAtomMol(6, atom_x, 0.0, 0.0);
    const std::vector<float> before = AtomCoords(mol);

    // Assert on the message: the sizing guards below raise GridError from this same
    // function, so the type alone cannot say which one fired.
    try {
        std::unique_ptr<OESystem::OESkewGrid> padded(
            wrap_and_pad_grid(grid, mol, cell_edge, cell_edge, cell_edge, 0.0));
        FAIL() << "expected GridError for a centroid shift past the float maximum";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("would shift atom"), std::string::npos)
            << "rejected by the wrong branch: " << error.what();
    }

    // The reason the guard exists: a rejected call must leave the caller's
    // coordinates as they were rather than saturated.
    EXPECT_EQ(AtomCoords(mol), before) << "the rejected call moved the molecule";
}

TEST(WrapAndPadValidationTest, RejectsTheShiftBeforeMovingAnEarlierAtomThatFits) {
    // A guard that tested each coordinate as it wrote it would pass the single-atom
    // case above and still leave a multi-atom molecule half-shifted. Atom 0 sits at
    // the Cartesian origin and atom 1 at the grid centre, so their centroid is
    // between half a cell and one and a half cells short of that centre and the
    // shift is again one full cell edge. Atom 0 lands exactly on that edge, a value
    // a float holds; atom 1 lands past the float maximum. Atom 0 is written first,
    // so it is what distinguishes rejecting before the first write from rejecting
    // during the walk.
    const float cell_edge = 0x1p127f;
    const float grid_mid = std::numeric_limits<float>::max() - 0x1p125f;
    const OESystem::OESkewGrid grid = MakeHugeCellGrid(cell_edge, grid_mid);

    OEChem::OEGraphMol mol = MakeAtomMol(6, 0.0, 0.0, 0.0);
    OEChem::OEAtomBase* far_atom = mol.NewAtom(6);
    const std::array<double, 3> far_coords = {static_cast<double>(grid_mid), 0.0, 0.0};
    mol.SetCoords(far_atom, far_coords.data());
    const std::vector<float> before = AtomCoords(mol);

    try {
        std::unique_ptr<OESystem::OESkewGrid> padded(
            wrap_and_pad_grid(grid, mol, cell_edge, cell_edge, cell_edge, 0.0));
        FAIL() << "expected GridError for a centroid shift past the float maximum";
    } catch (const GridError& error) {
        EXPECT_NE(std::string(error.what()).find("would shift atom"), std::string::npos)
            << "rejected by the wrong branch: " << error.what();
    }

    EXPECT_EQ(AtomCoords(mol), before)
        << "the rejected call moved at least one atom; the shift is not all-or-nothing";
}
