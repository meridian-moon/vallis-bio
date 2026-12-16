#ifndef VALLIS_STRUCTUREHEALTH_SRC_HBOND_CRITERIA_H
#define VALLIS_STRUCTUREHEALTH_SRC_HBOND_CRITERIA_H

#include "hbond/polar_atoms.h"

#include <oechem.h>

#include <vector>

namespace Vallis::StructureHealth::hbond {

/// \brief One set of hydrogen-bond limits: H...A at most, every angle at least (degrees).
struct HBondLimits {
    double max_hydrogen_acceptor = 2.5;
    double min_angle = 90.0;
};

/// \brief The standard and relaxed limits, sharing one D...A limit.
struct HBondCriteria {
    double max_donor_acceptor = 3.9;
    HBondLimits standard;
    HBondLimits relaxed{3.0, 60.0};
};

/// \brief The strongest criteria set a pair passes.
enum class BondStrength { NONE, WEAK, STANDARD };

/// \brief The conformer views for a test whose anchors are given.
///
/// When an anchor has a non-blank code, that code is the only view (no view
/// when two anchors have different non-blank codes). Otherwise there is one
/// view per distinct non-blank code among the dependencies, in increasing
/// order, or the blank view (' ') when they have none.
std::vector<char> conformer_views(const std::vector<const OEChem::OEAtomBase*>& anchors,
                                  const std::vector<const OEChem::OEAtomBase*>& dependencies);

/// \brief The strongest criteria set the donor-acceptor pair passes in any view.
///
/// In a view, the donor must have the DONOR role and the acceptor the
/// ACCEPTOR role (roles_in_view), D...A must be at most max_donor_acceptor,
/// and some hydrogen position H from donor_hydrogens must give H...A at most
/// the set's limit and D-H...A, D-A-AA and H-A-AA each at least its angle,
/// for every heavy atom AA bonded to the acceptor that is available in the
/// view with finite coordinates. An angle that is undefined (an arm shorter
/// than 1e-6 A) fails. Limits are inclusive (meets_threshold).
BondStrength hbond_strength(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* donor,
                            const PolarType& donor_type, const OEChem::OEAtomBase* acceptor,
                            const PolarType& acceptor_type, const HBondCriteria& criteria);

/// \brief Whether a metal within max_distance satisfies the acceptor.
///
/// The atom must have the ACCEPTOR role in a view that holds the metal. Bonds
/// between them do not matter.
bool metal_satisfies(const OEChem::OEMolBase& mol, const OEChem::OEAtomBase* acceptor,
                     const PolarType& acceptor_type, const OEChem::OEAtomBase* metal,
                     double max_distance);

} // namespace Vallis::StructureHealth::hbond

#endif // VALLIS_STRUCTUREHEALTH_SRC_HBOND_CRITERIA_H
