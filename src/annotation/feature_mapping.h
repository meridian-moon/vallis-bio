/// \file feature_mapping.h
/// \brief Conversion of UniProtKB features to vallis-chem annotation records (private).
#pragma once

#include "vallis/bio/annotation/uniprot_entry.h"

#include "vallis/chem/annotation/annotation.h"

#include <string>

namespace vallis::bio::annotation {

/// \brief The outcome of converting one UniProtKB feature.
struct FeatureConversion {
    /// \brief Whether ``annotation`` holds a converted, validated annotation.
    bool converted = false;
    /// \brief Why the feature was not converted; empty when it was.
    std::string reason;
    /// \brief The annotation; meaningful only when ``converted`` is true.
    vallis::chem::annotation::Annotation annotation;
};

/// \brief Convert a UniProtKB feature to an annotation on a reference sequence.
///
/// The feature type selects the annotation kind and type (a region, site, connection,
/// variant, or a plain ``uniprot_feature`` annotation for a type with no mapping). Every
/// annotation targets ``begin`` to ``end`` of ``reference_id`` through ``REFERENCE_RANGE``
/// targets and carries no id or provenance; the caller adds those. A begin or end modifier
/// other than ``EXACT`` sets the property ``location_uncertain``.
///
/// An active site whose mechanism is ``Nucleophile`` on a one-position range of a Cys, Ser,
/// Thr, Tyr or Lys of ``reference_sequence`` gets, when ``infer_reactive_atoms`` is true, a
/// ``REACTIVE_ATOM`` target naming the side chain's reactive atom and the property
/// ``reactive_atom_inferred``.
///
/// \param feature The feature as UniProtKB gives it.
/// \param reference_id The id of the reference sequence the positions are on.
/// \param begin The feature's first position, carried to the reference; 0 when unknown.
/// \param end The feature's last position, carried to the reference; 0 when unknown.
/// \param reference_sequence The reference's sequence, one letter per position.
/// \param infer_reactive_atoms Whether to infer the reactive atom of nucleophilic active sites.
/// \return The conversion. ``converted`` is false, with reason ``unknown position``, when the
///     feature's or the carried begin or end is 0; false, with reason ``reference residues
///     unknown``, for a variant with no original residues whose range is not inside
///     ``reference_sequence``; and false, with the validation message as reason, when the
///     annotation would not pass ``KindRegistry::Validate``.
FeatureConversion convert_feature(const UniProtFeature& feature, const std::string& reference_id,
                                  int begin, int end, const std::string& reference_sequence,
                                  bool infer_reactive_atoms);

} // namespace vallis::bio::annotation
