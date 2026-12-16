#include "geometry/ideal_cbeta.h"

#include "vallis/chem/MolHealth/detail/measure.h"

namespace Vallis::StructureHealth::geometry {

using namespace Vallis::MolHealth;

// vallis-chem's measurement helpers live in its own geometry namespace,
// which this file's namespace would otherwise hide.
using Vallis::MolHealth::geometry::place_atom;

namespace {

/// Bond length (angstroms), angles and dihedrals (degrees) of idealized_calpha_angles.
struct CbetaConstants {
    double dist;
    double angle_cab;
    double dihedral_ncab;
    double angle_nab;
    double dihedral_cnab;
};

CbetaConstants constants_for(const std::string& residue_name) {
    if (residue_name == "ALA") {
        return {1.536, 110.1, 122.9, 110.6, -122.6};
    }
    if (residue_name == "PRO") {
        return {1.530, 112.2, 115.1, 103.0, -120.7};
    }
    if (residue_name == "VAL" || residue_name == "THR" || residue_name == "ILE") {
        return {1.540, 109.1, 123.4, 111.5, -122.0};
    }
    return {1.530, 110.1, 122.8, 110.5, -122.6};
}

} // namespace

std::array<double, 3> ideal_cbeta(const std::string& residue_name,
                                  const std::array<double, 3>& nitrogen,
                                  const std::array<double, 3>& alpha,
                                  const std::array<double, 3>& carbon) {
    const CbetaConstants k = constants_for(residue_name);
    const std::array<double, 3> from_carbon =
        place_atom(nitrogen, carbon, alpha, k.dist, k.angle_cab, k.dihedral_ncab);
    const std::array<double, 3> from_nitrogen =
        place_atom(carbon, nitrogen, alpha, k.dist, k.angle_nab, k.dihedral_cnab);
    return {(from_carbon[0] + from_nitrogen[0]) / 2.0, (from_carbon[1] + from_nitrogen[1]) / 2.0,
            (from_carbon[2] + from_nitrogen[2]) / 2.0};
}

} // namespace Vallis::StructureHealth::geometry
