/**
 * @file density.h
 * @brief Umbrella header for vallis-bio's density module.
 *
 * Include this header to access model electron density and density-fit
 * scoring: Cromer-Mann scattering factors, Fourier synthesis of model density
 * (DensityCalculator), map preparation (diff_to_calc, wrap_and_pad_grid), and
 * the RSCC, RSR, Q-score, EDIAm and coverage metrics with their options and
 * results. Unit cells, symmetry operators and grid helpers come from
 * vallis-chem's grid module (vallis/chem/grid.h).
 *
 * @code
 * #include <vallis/bio/density.h>
 *
 * vallis::bio::density::DensityScoreResult result =
 *     vallis::bio::density::rscc(mol, obs_grid, 2.0, nullptr, &calc_grid);
 * @endcode
 */

#ifndef VALLIS_DENSITY_H
#define VALLIS_DENSITY_H

/**
 * @namespace vallis::bio::density
 * @brief Model electron density and real-space density-fit scores.
 */

#include "vallis/bio/density/density_calculator.h"
#include "vallis/bio/density/error.h"
#include "vallis/bio/density/map_ops.h"
#include "vallis/bio/density/metric.h"
#include "vallis/bio/density/options.h"
#include "vallis/bio/density/residue.h"
#include "vallis/bio/density/result.h"
#include "vallis/bio/density/scattering_factors.h"

#endif // VALLIS_DENSITY_H
