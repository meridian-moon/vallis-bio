#ifndef VALLIS_STRUCTUREHEALTH_SRC_HBOND_POLAR_ATOMS_H
#define VALLIS_STRUCTUREHEALTH_SRC_HBOND_POLAR_ATOMS_H

#include <oechem.h>

#include <array>
#include <optional>
#include <string>
#include <vector>

namespace Vallis::StructureHealth::hbond {

/// \brief Hydrogen-bond roles as bit flags.
enum Role : unsigned { NO_ROLE = 0U, DONOR = 1U, ACCEPTOR = 2U, DONOR_AND_ACCEPTOR = 3U };

/// \brief How a donor's hydrogens are calculated when the file gives none.
///
/// FIXED_ONE, PLANAR and ROTATABLE are the spec's rules 2, 3 and 4; LINE is
/// rule 5, the point on the donor-acceptor line.
enum class Placement { FIXED_ONE, PLANAR, ROTATABLE, LINE };

/// \brief The typing of one atom that can donate or accept a hydrogen bond.
struct PolarType {
    unsigned base_roles = NO_ROLE;      ///< Roles before the hydrogen-dependent rules.
    bool assessed = false;              ///< A polar atom of a standard residue, typed by name.
    bool histidine_ring = false;        ///< HIS ND1 or NE2: roles come from ring hydrogens.
    bool donates_with_hydrogen = false; ///< An assessed oxygen that donates when it has an H.
    Placement placement = Placement::LINE;
    /// FIXED_ONE: tilt the hydrogen 2 degrees off the external bisector toward
    /// second_name's atom (CA), away from the first (the preceding residue's C).
    bool backbone_nitrogen = false;
    std::string first_name;      ///< FIXED_ONE: X1; PLANAR: C; ROTATABLE: X.
    std::string second_name;     ///< FIXED_ONE: X2; PLANAR: R, bonded to C.
    double planar_angle = 120.0; ///< PLANAR: the C-D-H angle in degrees.
    bool planar_single = false;  ///< PLANAR: one hydrogen, the candidate nearer the acceptor.
};

/// \brief Type an atom by the spec's roles table, or return nothing.
///
/// Standard residues are typed by residue and atom name (a proline N is not
/// typed); an N or O atom of any other residue, waters included, is donor
/// and acceptor with LINE placement. A backbone N
/// bonded to an atom named C is FIXED_ONE; one without is the N terminus,
/// ROTATABLE about CA.
std::optional<PolarType> classify(const OEChem::OEAtomBase* atom);

/// \brief Whether an atom is available in a conformer view.
///
/// The blank view (' ') holds only blank-code atoms; view c holds blank-code
/// atoms and atoms of code c.
bool available_in_view(const OEChem::OEAtomBase* atom, char view);

/// \brief The atom's roles in one conformer view.
///
/// A HIS ring N is a donor when it has a hydrogen in the view and an acceptor
/// when only the other ring N has one; when neither has one, it is donor and
/// acceptor. An assessed oxygen with a hydrogen in the view also donates.
unsigned roles_in_view(const OEChem::OEAtomBase* atom, const PolarType& type, char view);

/// \brief The atoms whose presence decides the atom's roles: its hydrogens and,
///        for a HIS ring N, the other ring N and that N's hydrogens.
std::vector<const OEChem::OEAtomBase*> role_dependencies(const OEChem::OEAtomBase* atom,
                                                         const PolarType& type);

/// \brief Every bonded atom any placement rule names for the donor, all
///        conformer copies included (rule 3's R is bonded to C, not D).
std::vector<const OEChem::OEAtomBase*> defining_atoms(const OEChem::OEAtomBase* donor,
                                                      const PolarType& type);

/// \brief Hydrogens bonded to the donor that are available in the view and
///        have finite coordinates.
std::vector<const OEChem::OEAtomBase*> explicit_hydrogens(const OEChem::OEMolBase& mol,
                                                          const OEChem::OEAtomBase* donor,
                                                          char view);

/// \brief Calculated hydrogen positions for a donor in a view (rules 2-5).
///
/// The donor's own placement rule applies when its defining atoms are bonded,
/// available in the view and finite, and its construction is not degenerate
/// (a vector shorter than 1e-6 A before normalizing); otherwise the hydrogen
/// is on the donor-acceptor line. Every position is 1.0 A from the donor. An
/// acceptor on the donor yields no position.
std::vector<std::array<double, 3>> calculated_hydrogens(const OEChem::OEMolBase& mol,
                                                        const OEChem::OEAtomBase* donor,
                                                        const PolarType& type, char view,
                                                        const std::array<double, 3>& acceptor);

/// \brief The donor's hydrogens in a view: explicit ones (rule 1) when it has
///        any, otherwise calculated_hydrogens().
std::vector<std::array<double, 3>> donor_hydrogens(const OEChem::OEMolBase& mol,
                                                   const OEChem::OEAtomBase* donor,
                                                   const PolarType& type, char view,
                                                   const std::array<double, 3>& acceptor);

} // namespace Vallis::StructureHealth::hbond

#endif // VALLIS_STRUCTUREHEALTH_SRC_HBOND_POLAR_ATOMS_H
