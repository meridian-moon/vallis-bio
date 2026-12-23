/**
 * @file options.h
 * @brief Configuration options for the RSCC, RSR, Q-score and coverage metrics.
 *
 * AtomRadius selects how RSCC and RSR size each atom's sampling sphere, and
 * RadialSampling how Q-score lays out its radial shells.
 */

#ifndef VALLIS_DENSITY_OPTIONS_H
#define VALLIS_DENSITY_OPTIONS_H

#include <cmath>
#include <sstream>
#include <stdexcept>
#include <string>

namespace vallis::bio::density {

/**
 * @brief Atom radius computation method for density scoring.
 */
enum class AtomRadius {
    FIXED,     ///< Same radius for all atoms
    SCALED,    ///< atom->GetRadius() * scaling factor
    BINNED,    ///< Resolution-dependent bin (Phenix/CCTBX)
    ADAPTIVE   ///< B-factor and resolution dependent (Tickle 2012)
};

namespace detail {
/// Reject an `AtomRadius` value the enum does not declare, naming the setter.
///
/// `AtomRadius` is a scoped enum with underlying type `int`, so
/// `static_cast<AtomRadius>(42)` is a valid value of the type and SWIG passes one
/// through from `SetAtomRadiusMethod(42)` without a cast. It matches no arm of the
/// radius switches in `rscc` and `rsr`, which would leave their `radius` indeterminate.
/// Validating at the setter fails at the point of the mistake and is what makes those
/// switches exhaustive over the values the type can hold rather than only over the ones
/// it declares.
///
/// The switch below deliberately carries no `default:` label, so a new enumerator is a
/// -Wswitch warning here as well; the throw sits after it, where only an undeclared
/// value can arrive.
inline void RequireDeclaredAtomRadius(const char* what, AtomRadius method) {
    switch (method) {
        case AtomRadius::FIXED:
        case AtomRadius::SCALED:
        case AtomRadius::BINNED:
        case AtomRadius::ADAPTIVE:
            return;
    }
    std::ostringstream message;
    message << what << " requires a declared AtomRadius value (got " << static_cast<int>(method)
            << ")";
    throw std::invalid_argument(message.str());
}
}  // namespace detail

/**
 * @brief Configuration for RSCC density scoring.
 *
 * @code
 * RsccOptions opts;
 * opts.SetAtomRadiusMethod(AtomRadius::BINNED);
 * auto result = rscc(mol, grid, resolution, nullptr, nullptr, opts);
 * @endcode
 */
class RsccOptions {
public:
    void SetAtomRadiusMethod(AtomRadius method) {
        detail::RequireDeclaredAtomRadius("RsccOptions::SetAtomRadiusMethod", method);
        method_ = method;
    }
    AtomRadius GetAtomRadiusMethod() const { return method_; }

    void SetFixedAtomRadius(double radius) { fixed_radius_ = radius; }
    double GetFixedAtomRadius() const { return fixed_radius_; }

    void SetAtomRadiusScaling(double scaling) { scaling_ = scaling; }
    double GetAtomRadiusScaling() const { return scaling_; }

private:
    AtomRadius method_ = AtomRadius::BINNED;
    double fixed_radius_ = 1.5;
    double scaling_ = 1.0;
};

/**
 * @brief Configuration for RSR density scoring.
 *
 * @code
 * RsrOptions opts;
 * opts.SetAtomRadiusMethod(AtomRadius::ADAPTIVE);
 * auto result = rsr(mol, grid, resolution, nullptr, nullptr, opts);
 * @endcode
 */
class RsrOptions {
public:
    void SetAtomRadiusMethod(AtomRadius method) {
        detail::RequireDeclaredAtomRadius("RsrOptions::SetAtomRadiusMethod", method);
        method_ = method;
    }
    AtomRadius GetAtomRadiusMethod() const { return method_; }

    void SetFixedAtomRadius(double radius) { fixed_radius_ = radius; }
    double GetFixedAtomRadius() const { return fixed_radius_; }

    void SetAtomRadiusScaling(double scaling) { scaling_ = scaling; }
    double GetAtomRadiusScaling() const { return scaling_; }

private:
    AtomRadius method_ = AtomRadius::ADAPTIVE;
    double fixed_radius_ = 1.5;
    double scaling_ = 1.0;
};

/// The Q-score radial sweep keys each shell as `static_cast<int>(std::round(R * 1e6))`
/// (`src/density/metric.cpp`). Two shells closer together than 1e-6 A collide on that key and the
/// sweep silently merges them; below roughly 1e-13 the accumulator `R += step` stops
/// advancing altogether and the loop never terminates.
constexpr double MIN_RADIAL_STEP = 1e-6;

/// The same shell key overflows `int` once `round(R * 1e6)` passes INT_MAX (2147483647),
/// wrapping to a negative key that aliases another shell. The sweep runs while
/// `R < max_radius + 0.01`, so the largest key comes from `max_radius + 0.01`:
/// (2147.47 + 0.01) * 1e6 = 2147480000, which still fits.
constexpr double MAX_RADIUS_LIMIT = 2147.47;

/// A sweep of more than this many shells is the finite-but-unbounded tail of the same
/// failure the step floor closes: at the floor a full-range sweep would be 2.1e9 shells.
/// The defaults give 4 shells; even 0.001 A sampling over 2 A gives 2000.
constexpr int MAX_SHELLS = 1000000;

/// Each shell allocates `num_points` samples per atom, and the sweep replicates
/// `num_points` centre samples besides. Published Q-score sampling uses 8
/// (Pintilie 2020); this bound is far above any real use and keeps the per-atom sample
/// vectors bounded. Values above INT_MAX additionally wrap the three
/// `static_cast<int>(options.GetNumPoints())` conversions in `qscore` (`src/density/metric.cpp`),
/// which is why this is named rather than cited by line: the line number moved twice
/// during Phase 1 while the construct did not.
constexpr unsigned int MAX_NUM_POINTS = 10000;

/// Shells and points are each bounded on their own, but it is their product that
/// allocates, so the factors have to be bounded together as well: 510000 shells of
/// 10000 points each satisfies both individual bounds and still asks the FIXED
/// precompute for over 100 GB. The default sweep takes 32 samples per atom and an
/// aggressive real configuration (200 shells x 200 points) takes 40000, so this ceiling
/// sits far above any working setup.
///
/// At the ceiling the concurrently live sample buffers come to roughly 144 MB. The
/// arithmetic, per 2e6 samples: the FIXED precompute holds one `std::array<double, 3>`
/// each, 24 B, for 48 MB; the sweep then fills four parallel `std::vector<double>` for
/// the atom being scored (`sample_x`, `sample_y`, `sample_z`, `ref_vals`), 32 B, for
/// 64 MB. The in-grid subset is copied into two more vectors (`map_vals`, `map_refs`),
/// up to 32 MB again, and `push_back` growth can transiently double any of them. Two
/// earlier versions of this comment quoted 48 MB, the precompute alone, and 112 MB,
/// which added the four sweep vectors but dropped the in-grid copies.
constexpr long long MAX_TOTAL_SAMPLES = 2000000;

namespace detail {
/// Reject a non-finite or non-positive option value with a message naming the
/// setter, so the caller can find it without a debugger.
inline void RequirePositiveFinite(const char* what, double value) {
    if (!std::isfinite(value) || value <= 0.0) {
        std::ostringstream message;
        message << "QScoreOptions::" << what << " requires a finite positive value (got " << value
                << ")";
        throw std::invalid_argument(message.str());
    }
}

/// Reject an option value outside its usable range, naming the setter and the bound.
inline void RequireAtMost(const char* what, double value, double limit) {
    if (value > limit) {
        std::ostringstream message;
        message << "QScoreOptions::" << what << " requires a value of at most " << limit
                << " (got " << value << ")";
        throw std::invalid_argument(message.str());
    }
}
}  // namespace detail

/**
 * @brief Radial sampling strategy for Q-score computation.
 */
enum class RadialSampling {
    FIXED,     ///< Fixed radial step and max radius
    ADAPTIVE   ///< Grid-spacing and atom-radius dependent
};

namespace detail {
/// Reject a `RadialSampling` value the enum does not declare.
///
/// `RadialSampling` is a scoped enum with underlying type `int`, so
/// `static_cast<RadialSampling>(42)` is a valid value of the type and SWIG passes one
/// through from `SetRadialSampling(42)` without a cast. `qscore` tests this enum twice,
/// and an undeclared value used to take the `else` arm of both tests: validated as
/// adaptive, then executed as fixed, so the fixed sweep's parameters were never checked.
/// Validating here makes both tests exhaustive over the values the type can hold.
///
/// The switch carries no `default:` label, so a new enumerator is a -Wswitch warning
/// here; the throw sits after it, where only an undeclared value can arrive.
inline void RequireDeclaredRadialSampling(RadialSampling method) {
    switch (method) {
        case RadialSampling::FIXED:
        case RadialSampling::ADAPTIVE:
            return;
    }
    std::ostringstream message;
    message << "QScoreOptions::SetRadialSampling requires a declared RadialSampling value (got "
            << static_cast<int>(method) << ")";
    throw std::invalid_argument(message.str());
}
}  // namespace detail

/**
 * @brief Configuration for Q-score density scoring (Pintilie et al., 2020).
 *
 * @code
 * QScoreOptions opts;
 * opts.SetSigma(0.6);
 * opts.SetNumPoints(8);
 * auto result = qscore(mol, grid, resolution, nullptr, opts);
 * @endcode
 */
class QScoreOptions {
public:
    void SetSigma(double sigma) {
        detail::RequirePositiveFinite("SetSigma", sigma);
        sigma_ = sigma;
    }
    double GetSigma() const { return sigma_; }

    void SetRadialStep(double d_rad) {
        // A non-positive step makes the radial sweep non-terminating.
        detail::RequirePositiveFinite("SetRadialStep", d_rad);
        if (d_rad < MIN_RADIAL_STEP) {
            std::ostringstream message;
            message << "QScoreOptions::SetRadialStep requires a value of at least "
                    << MIN_RADIAL_STEP << " (MIN_RADIAL_STEP, got " << d_rad
                    << "); the radial sweep's shell key has 1e-6 A resolution, so smaller "
                       "steps alias distinct shells onto one key";
            throw std::invalid_argument(message.str());
        }
        d_rad_ = d_rad;
    }
    double GetRadialStep() const { return d_rad_; }

    void SetMaxRadius(double to_rad) {
        detail::RequirePositiveFinite("SetMaxRadius", to_rad);
        detail::RequireAtMost("SetMaxRadius", to_rad, MAX_RADIUS_LIMIT);
        to_rad_ = to_rad;
    }
    double GetMaxRadius() const { return to_rad_; }

    void SetNumPoints(unsigned int num_points) {
        if (num_points == 0) {
            // num_points is unsigned, so zero is the only reachable bad value; name
            // it anyway, per the "errors carry their values" rule in spec 5.3.
            throw std::invalid_argument("QScoreOptions::SetNumPoints requires at least one point, got " +
                                        std::to_string(num_points));
        }
        if (num_points > MAX_NUM_POINTS) {
            throw std::invalid_argument("QScoreOptions::SetNumPoints requires at most " +
                                        std::to_string(MAX_NUM_POINTS) +
                                        " points (MAX_NUM_POINTS), got " +
                                        std::to_string(num_points));
        }
        num_points_ = num_points;
    }
    unsigned int GetNumPoints() const { return num_points_; }

    void SetNormalizeMap(bool normalize) { normalize_map_ = normalize; }
    bool GetNormalizeMap() const { return normalize_map_; }

    void SetIsolatePoints(bool isolate) { isolate_points_ = isolate; }
    bool GetIsolatePoints() const { return isolate_points_; }

    void SetRadialSampling(RadialSampling method) {
        detail::RequireDeclaredRadialSampling(method);
        radial_sampling_ = method;
    }
    RadialSampling GetRadialSampling() const { return radial_sampling_; }

private:
    double sigma_ = 0.6;                              ///< Gaussian width in Angstroms
    double d_rad_ = 0.5;                              ///< Radial step size in Angstroms
    double to_rad_ = 2.0;                             ///< Maximum sampling radius in Angstroms
    unsigned int num_points_ = 8;                     ///< Points per radial shell
    bool normalize_map_ = true;                       ///< Normalize map before scoring
    bool isolate_points_ = true;                      ///< Exclude shell points near neighbor atoms
    RadialSampling radial_sampling_ = RadialSampling::FIXED;  ///< Radial sampling strategy
};

/**
 * @brief Configuration for Coverage density scoring.
 *
 * @code
 * CoverageOptions opts;
 * opts.SetSigma(1.5);
 * auto result = coverage(mol, grid, nullptr, opts);
 * @endcode
 */
class CoverageOptions {
public:
    /// Reject only a non-finite sigma.
    ///
    /// Deliberately weaker than `QScoreOptions::SetSigma`, which also refuses zero and
    /// negatives. The two sigmas are different quantities: Q-score's is a Gaussian width,
    /// which has to be positive, while coverage's is a multiplier in the threshold
    /// `mean + sigma * stddev`. There zero means "threshold at the mean" and a negative
    /// value means "threshold below the mean" -- both meaningful requests, so the
    /// asymmetry is intended and must not be "fixed". NaN is not: it makes every
    /// `rho >= threshold` comparison false and coverage returns a plausible 0.0.
    void SetSigma(double sigma) {
        if (!std::isfinite(sigma)) {
            std::ostringstream message;
            message << "CoverageOptions::SetSigma requires a finite value (got " << sigma << ")";
            throw std::invalid_argument(message.str());
        }
        sigma_ = sigma;
    }
    double GetSigma() const { return sigma_; }

private:
    double sigma_ = 1.0;
};

}  // namespace vallis::bio::density

#endif  // VALLIS_DENSITY_OPTIONS_H
