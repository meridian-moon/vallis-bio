/// Tier 2 pins for GridOps functions.
///
/// src/GridOps.cpp had 25% function coverage (three of four functions
/// untested) before this task. These pins make Task 12's error-handling
/// additions verifiable.
#include <gtest/gtest.h>

#include <memory>

#include "vallis/bio/density/map_ops.h"

#include "fixtures.h"
#include "grid_summary.h"
#include "pin_values.h"

using namespace vallis::bio::density;
using namespace vallis::bio::density::test;

TEST(GridOpsCharacterizationTest, DiffToCalc) {
    const OESystem::OESkewGrid obs = MakeRampGrid(2.0, 0.5);
    const OESystem::OESkewGrid diff = MakeUniformGrid(3.0f, 2.0, 0.5);

    std::unique_ptr<OESystem::OESkewGrid> result(diff_to_calc(obs, diff));
    ASSERT_NE(result, nullptr);

    const GridSummary s = Summarize(*result);
    ExpectPinned(s.sum, pins::GRIDOPS_DIFF_TO_CALC_SUM);
    ExpectPinned(s.sum_sq, pins::GRIDOPS_DIFF_TO_CALC_SUM_SQ);
    ExpectPinned(s.min, pins::GRIDOPS_DIFF_TO_CALC_MIN);
    ExpectPinned(s.max, pins::GRIDOPS_DIFF_TO_CALC_MAX);
    ExpectPinned(s.index_moment, pins::GRIDOPS_DIFF_TO_CALC_INDEX_MOMENT);
}
