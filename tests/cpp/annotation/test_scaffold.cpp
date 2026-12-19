#include <gtest/gtest.h>

#include "vallis/bio/annotation.h"

namespace vallis::bio::annotation::test {

// vallis-bio's annotation module builds on vallis-chem's annotation types
// through the SDK headers, so its umbrella header must make them available.
TEST(AnnotationScaffold, UsesChemAnnotationTypes) {
    vallis::chem::annotation::AnnotationSet set;
    EXPECT_EQ(set.Size(), 0U);
}

} // namespace vallis::bio::annotation::test
