/**
 * @file metric.h
 * @brief Real-space density scoring metrics.
 *
 * Provides functions for computing RSCC, RSR, Q-score, EDIAm,
 * and Coverage metrics that assess how well a molecular model fits
 * an experimental electron density map.
 */

#ifndef VALLIS_DENSITY_METRIC_H
#define VALLIS_DENSITY_METRIC_H

#include "vallis/bio/density/options.h"
#include "vallis/bio/density/result.h"

namespace OEChem {
class OEMolBase;
class OEAtomBase;
} // namespace OEChem

namespace OESystem {
class OESkewGrid;
}

namespace OESystem {
template <class T>
class OEUnaryPredicate;
}

namespace vallis::bio::density {

/**
 * @brief Real-Space Correlation Coefficient.
 *
 * Pearson correlation between observed and calculated density at
 * grid points within a scaled vdW radius of each atom.
 *
 * @param mol Input molecule.
 * @param grid Observed electron density map.
 * @param resolution Resolution in Angstroms.
 * @param mask Optional atom predicate.
 * @param calc_grid Optional pre-computed calculated density.
 * @return DensityScoreResult with RSCC values.
 * @throws vallis::chem::grid::GridError If calc_grid is null, or its geometry differs
 *         from that of grid.
 * @throws vallis::chem::grid::CellError As get_grid_params, for calc_grid.
 */
DensityScoreResult rscc(OEChem::OEMolBase& mol, const OESystem::OESkewGrid& grid, double resolution,
                        const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr,
                        const OESystem::OESkewGrid* calc_grid = nullptr,
                        const RsccOptions& options = RsccOptions());

/**
 * @brief Real-Space R-Factor.
 *
 * R-factor between observed and calculated density at grid points
 * within an adaptive radius of each atom.
 *
 * @param mol Input molecule.
 * @param grid Observed electron density map.
 * @param resolution Resolution in Angstroms.
 * @param mask Optional atom predicate.
 * @param calc_grid Optional pre-computed calculated density.
 * @return DensityScoreResult with RSR values.
 * @throws vallis::chem::grid::GridError If calc_grid is null, or its geometry differs
 *         from that of grid.
 * @throws vallis::chem::grid::CellError As get_grid_params, for calc_grid.
 */
DensityScoreResult rsr(OEChem::OEMolBase& mol, const OESystem::OESkewGrid& grid, double resolution,
                       const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr,
                       const OESystem::OESkewGrid* calc_grid = nullptr,
                       const RsrOptions& options = RsrOptions());

/**
 * @brief Q-Score (Pintilie et al., 2020).
 *
 * Compares the observed radial density profile around each atom
 * to a reference Gaussian model.
 *
 * @param mol Input molecule.
 * @param grid Observed electron density map.
 * @param resolution Resolution in Angstroms.
 * @param mask Optional atom predicate.
 * @param options Q-score configuration.
 * @return DensityScoreResult with Q-score values.
 */
DensityScoreResult qscore(OEChem::OEMolBase& mol, const OESystem::OESkewGrid& grid,
                          double resolution,
                          const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr,
                          const QScoreOptions& options = QScoreOptions());

/**
 * @brief Electron Density Index Averaged, Modified (EDIAm).
 *
 * Scores atoms based on density at atom centers and bond midpoints,
 * normalized by resolution-dependent expected density.
 *
 * @param mol Input molecule.
 * @param grid Observed electron density map.
 * @param resolution Resolution in Angstroms.
 * @param mask Optional atom predicate.
 * @return DensityScoreResult with EDIAm values in [0, 1].
 */
DensityScoreResult ediam(OEChem::OEMolBase& mol, const OESystem::OESkewGrid& grid,
                         double resolution,
                         const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr);

/**
 * @brief Coverage: fraction of atoms observed in density.
 *
 * Binary metric: an atom has coverage 1 if density at its center
 * exceeds (mean + sigma * std) of the map.
 *
 * @param mol Input molecule.
 * @param grid Observed electron density map.
 * @param sigma Number of standard deviations above mean (default: 1.0).
 * @param mask Optional atom predicate.
 * @return DensityScoreResult with coverage fractions.
 */
DensityScoreResult coverage(OEChem::OEMolBase& mol, const OESystem::OESkewGrid& grid,
                            const OESystem::OEUnaryPredicate<OEChem::OEAtomBase>* mask = nullptr,
                            const CoverageOptions& options = CoverageOptions());

} // namespace vallis::bio::density

#endif // VALLIS_DENSITY_METRIC_H
