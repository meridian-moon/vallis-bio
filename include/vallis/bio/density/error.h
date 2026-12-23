/**
 * @file error.h
 * @brief Exception types and argument checks for density operations.
 *
 * Grid-level failures are reported with vallis-chem's grid exceptions
 * (vallis::chem::grid::GridError, CellError and SymOpError), which density code
 * throws and propagates rather than redefining.
 */

#ifndef VALLIS_DENSITY_ERROR_H
#define VALLIS_DENSITY_ERROR_H

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>

#include "vallis/chem/grid/error.h"

namespace vallis::bio::density {

namespace grid = vallis::chem::grid;

/**
 * @brief Exception thrown when structure preparation or validation fails.
 *
 * @code
 * try {
 *     auto result = rscc(mol, grid, resolution);
 * } catch (const StructureError& e) {
 *     std::cerr << "Structure error: " << e.what() << "\n";
 * }
 * @endcode
 */
class StructureError : public std::runtime_error {
public:
    explicit StructureError(const std::string& message)
        : std::runtime_error(message) {}
};

/// Reject a resolution that is not a finite positive value.
///
/// Five public entry points take a resolution, and what reaches the argument differs.
/// `ediam` and `DensityCalculator::Calculate` divide by it or by its square. `rscc`,
/// `rsr`, and `qscore` size a radius or a sweep step from it under some radius and
/// sampling models and ignore it entirely under others. Validating here rather than
/// per path keeps a resolution no caller can mean from being honoured in one
/// configuration and silently ignored in the next. `NaN <= 0.0` and `+inf <= 0.0` are
/// both false, so a sign test alone lets them through.
inline void require_usable_resolution(double resolution) {
    if (!std::isfinite(resolution) || resolution <= 0.0) {
        std::ostringstream message;
        message << "Resolution must be a finite positive value (got " << resolution << ")";
        throw grid::GridError(message.str());
    }
}

}  // namespace vallis::bio::density

#endif  // VALLIS_DENSITY_ERROR_H
