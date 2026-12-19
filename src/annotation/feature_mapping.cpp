#include "feature_mapping.h"

#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/annotation/registry.h"
#include "vallis/chem/annotation/target.h"
#include "vallis/chem/annotation/value.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace vallis::bio::annotation {

namespace {

namespace chem = vallis::chem::annotation;

constexpr const char* EXACT_MODIFIER = "EXACT";
constexpr const char* DISORDERED_DESCRIPTION = "Disordered";
constexpr const char* NUCLEOPHILE = "Nucleophile";
constexpr const char* DISULFIDE_ATOM = "SG";

constexpr const char* PROPERTY_LOCATION_UNCERTAIN = "location_uncertain";
constexpr const char* PROPERTY_REACTIVE_ATOM_INFERRED = "reactive_atom_inferred";
constexpr const char* PROPERTY_BEGIN = "begin";
constexpr const char* PROPERTY_END = "end";
constexpr const char* PROPERTY_DESCRIPTION = "description";

constexpr const char* REASON_UNKNOWN_POSITION = "unknown position";
constexpr const char* REASON_REFERENCE_RESIDUES_UNKNOWN = "reference residues unknown";

/// How one UniProtKB feature type maps to an annotation.
struct TypeMapping {
    const char* uniprot_type;
    const char* kind;
    /// The annotation type; for a variant, whose type follows its residues, the origin.
    const char* type_or_origin;
};

// The spec's feature-mapping table. Types not listed become KIND_UNIPROT_FEATURE annotations.
constexpr std::array<TypeMapping, 30> TYPE_MAPPINGS = {{
    {"Domain", chem::KIND_REGION, chem::REGION_DOMAIN},
    {"Repeat", chem::KIND_REGION, chem::REGION_REPEAT},
    {"Zinc finger", chem::KIND_REGION, chem::REGION_ZINC_FINGER},
    {"Motif", chem::KIND_REGION, chem::REGION_MOTIF},
    {"Region", chem::KIND_REGION, chem::REGION_REGION},
    {"Coiled coil", chem::KIND_REGION, chem::REGION_COILED_COIL},
    {"Compositional bias", chem::KIND_REGION, chem::REGION_COMPOSITIONAL_BIAS},
    {"Transmembrane", chem::KIND_REGION, chem::REGION_TRANSMEMBRANE},
    {"Intramembrane", chem::KIND_REGION, chem::REGION_INTRAMEMBRANE},
    {"Topological domain", chem::KIND_REGION, chem::REGION_TOPOLOGICAL_DOMAIN},
    {"Signal", chem::KIND_REGION, chem::REGION_SIGNAL_PEPTIDE},
    {"Transit peptide", chem::KIND_REGION, chem::REGION_TRANSIT_PEPTIDE},
    {"Propeptide", chem::KIND_REGION, chem::REGION_PROPEPTIDE},
    {"Chain", chem::KIND_REGION, chem::REGION_CHAIN},
    {"Peptide", chem::KIND_REGION, chem::REGION_PEPTIDE},
    {"Helix", chem::KIND_REGION, chem::REGION_HELIX},
    {"Beta strand", chem::KIND_REGION, chem::REGION_STRAND},
    {"Turn", chem::KIND_REGION, chem::REGION_TURN},
    {"Active site", chem::KIND_SITE, chem::SITE_CATALYTIC},
    {"Binding site", chem::KIND_SITE, chem::SITE_BINDING},
    {"Site", chem::KIND_SITE, chem::SITE_SITE},
    {"Modified residue", chem::KIND_SITE, chem::SITE_MODIFIED_RESIDUE},
    {"Lipidation", chem::KIND_SITE, chem::SITE_LIPIDATION},
    {"Glycosylation", chem::KIND_SITE, chem::SITE_GLYCOSYLATION},
    {"Disulfide bond", chem::KIND_CONNECTION, chem::CONNECTION_DISULFIDE},
    {"Cross-link", chem::KIND_CONNECTION, chem::CONNECTION_CROSS_LINK},
    {"Natural variant", chem::KIND_VARIANT, chem::ORIGIN_NATURAL},
    {"Mutagenesis", chem::KIND_VARIANT, chem::ORIGIN_MUTAGENESIS},
    {"Sequence conflict", chem::KIND_VARIANT, chem::ORIGIN_CONFLICT},
    {"Alternative sequence", chem::KIND_VARIANT, chem::ORIGIN_ISOFORM},
}};
// A size larger than the rows listed would leave null rows that find_mapping dereferences.
static_assert(TYPE_MAPPINGS.back().uniprot_type != nullptr, "TYPE_MAPPINGS has empty rows");

// The active-site mechanisms UniProtKB writes at the start of a description, in match order.
constexpr std::array<const char*, 5> MECHANISMS = {
    "Proton donor/acceptor", NUCLEOPHILE, "Proton donor", "Proton acceptor", "Charge relay system",
};

/// The side-chain atom a nucleophilic residue attacks with.
struct ReactiveAtom {
    char residue;
    const char* atom_name;
};

constexpr std::array<ReactiveAtom, 5> REACTIVE_ATOMS = {{
    {'C', "SG"},
    {'S', "OG"},
    {'T', "OG1"},
    {'Y', "OH"},
    {'K', "NZ"},
}};

const TypeMapping* find_mapping(const std::string& uniprot_type) {
    const auto found = std::find_if(
        TYPE_MAPPINGS.begin(), TYPE_MAPPINGS.end(),
        [&](const TypeMapping& mapping) { return uniprot_type == mapping.uniprot_type; });
    return found == TYPE_MAPPINGS.end() ? nullptr : &*found;
}

/// The first of ``MECHANISMS`` the description starts with, or the whole description.
///
/// A plain prefix match, so ``Nucleophile/proton donor`` reads as ``Nucleophile``. UniProtKB uses
/// ``Proton donor/acceptor`` as a mechanism of its own, so it is listed before ``Proton donor``.
std::string mechanism_of(const std::string& description) {
    for (const char* mechanism : MECHANISMS) {
        if (description.rfind(mechanism, 0) == 0) {
            return mechanism;
        }
    }
    return description;
}

/// The reference's residues ``begin`` to ``end``, or empty when the range is not inside it.
std::string reference_slice(const std::string& reference_sequence, int begin, int end) {
    if (begin < 1 || end < begin || static_cast<std::size_t>(end) > reference_sequence.size()) {
        return {};
    }
    return reference_sequence.substr(static_cast<std::size_t>(begin) - 1,
                                     static_cast<std::size_t>(end - begin) + 1);
}

/// The reactive atom of a one-position nucleophile, or null when the residue has none listed.
const char* reactive_atom_at(const std::string& reference_sequence, int begin, int end) {
    const std::string residue = reference_slice(reference_sequence, begin, end);
    if (residue.size() != 1) {
        return nullptr;
    }
    const auto found =
        std::find_if(REACTIVE_ATOMS.begin(), REACTIVE_ATOMS.end(),
                     [&](const ReactiveAtom& atom) { return atom.residue == residue.front(); });
    return found == REACTIVE_ATOMS.end() ? nullptr : found->atom_name;
}

chem::Annotation make_region(const UniProtFeature& feature, const TypeMapping& mapping,
                             const std::string& reference_id, int begin, int end) {
    chem::RegionAnnotation region;
    const bool disordered = std::string_view(mapping.type_or_origin) == chem::REGION_REGION &&
                            feature.description == DISORDERED_DESCRIPTION;
    region.SetRegionType(disordered ? chem::REGION_DISORDERED : mapping.type_or_origin);
    region.SetLabel(feature.description);
    region.AddTarget(chem::Target::ReferenceRange(reference_id, begin, end));
    return region;
}

chem::Annotation make_site(const UniProtFeature& feature, const TypeMapping& mapping,
                           const std::string& reference_id, int begin, int end,
                           const std::string& reference_sequence, bool infer_reactive_atoms) {
    chem::SiteAnnotation site;
    const std::string_view site_type(mapping.type_or_origin);
    site.SetSiteType(mapping.type_or_origin);
    site.SetLabel(feature.description);
    site.AddTarget(chem::Target::ReferenceRange(reference_id, begin, end));
    if (site_type == chem::SITE_CATALYTIC) {
        const std::string mechanism = mechanism_of(feature.description);
        if (!mechanism.empty()) {
            site.SetMechanism(mechanism);
        }
        const char* atom_name = (infer_reactive_atoms && mechanism == NUCLEOPHILE)
                                    ? reactive_atom_at(reference_sequence, begin, end)
                                    : nullptr;
        if (atom_name != nullptr) {
            chem::Target reactive =
                chem::Target::ReferenceRange(reference_id, begin, end, chem::ROLE_REACTIVE_ATOM);
            reactive.atom_name = atom_name;
            site.AddTarget(std::move(reactive));
            site.SetProperty(PROPERTY_REACTIVE_ATOM_INFERRED, chem::Value::FromBool(true));
        }
    } else if (site_type == chem::SITE_BINDING) {
        if (!feature.ligand_name.empty()) {
            site.SetLigandName(feature.ligand_name);
        }
        if (!feature.ligand_id.empty()) {
            site.SetLigandId(feature.ligand_id);
        }
    }
    return site;
}

chem::Annotation make_connection(const UniProtFeature& feature, const TypeMapping& mapping,
                                 const std::string& reference_id, int begin, int end) {
    // UniProtKB names no atoms for a cross-link, whose chemistry varies; a disulfide's are
    // always the two cysteine sulfurs.
    const bool disulfide = std::string_view(mapping.type_or_origin) == chem::CONNECTION_DISULFIDE;
    const std::string atom_name = disulfide ? DISULFIDE_ATOM : "";
    chem::ConnectionAnnotation connection = chem::ConnectionAnnotation::BetweenPositions(
        mapping.type_or_origin, reference_id, begin, atom_name, end, atom_name);
    connection.SetLabel(feature.description);
    return connection;
}

chem::Annotation make_variant(const UniProtFeature& feature, const TypeMapping& mapping,
                              const std::string& reference_id, int begin, int end,
                              const std::string& reference_sequence) {
    std::string reference_residues = feature.original_sequence;
    if (reference_residues.empty()) {
        reference_residues = reference_slice(reference_sequence, begin, end);
    }
    // UniProtKB writes an insertion as a change of a neighbouring residue, so every variant it
    // gives replaces residues; without them the variant would state nothing it differs from.
    if (reference_residues.empty()) {
        throw std::invalid_argument(REASON_REFERENCE_RESIDUES_UNKNOWN);
    }
    std::string observed_residues =
        feature.alternative_sequences.empty() ? "" : feature.alternative_sequences.front();

    const char* variant_type = chem::VARIANT_DELINS;
    if (observed_residues.empty()) {
        variant_type = chem::VARIANT_DELETION;
    } else if (reference_residues.size() == 1 && observed_residues.size() == 1) {
        variant_type = chem::VARIANT_SUBSTITUTION;
    }

    chem::VariantAnnotation variant;
    variant.SetVariantType(variant_type);
    variant.SetLabel(feature.description);
    variant.SetReferenceResidues(std::move(reference_residues));
    variant.SetObservedResidues(std::move(observed_residues));
    variant.SetOrigin(mapping.type_or_origin);
    variant.AddTarget(chem::Target::ReferenceRange(reference_id, begin, end));
    return variant;
}

chem::Annotation make_generic(const UniProtFeature& feature, const std::string& reference_id,
                              int begin, int end) {
    chem::Annotation annotation(chem::KIND_UNIPROT_FEATURE);
    annotation.SetType(feature.type);
    annotation.SetProperty(PROPERTY_BEGIN, chem::Value::FromInt(begin));
    annotation.SetProperty(PROPERTY_END, chem::Value::FromInt(end));
    annotation.SetProperty(PROPERTY_DESCRIPTION, chem::Value::FromString(feature.description));
    annotation.AddTarget(chem::Target::ReferenceRange(reference_id, begin, end));
    return annotation;
}

chem::Annotation make_annotation(const UniProtFeature& feature, const std::string& reference_id,
                                 int begin, int end, const std::string& reference_sequence,
                                 bool infer_reactive_atoms) {
    const TypeMapping* mapping = find_mapping(feature.type);
    if (mapping == nullptr) {
        return make_generic(feature, reference_id, begin, end);
    }
    const std::string_view kind(mapping->kind);
    if (kind == chem::KIND_REGION) {
        return make_region(feature, *mapping, reference_id, begin, end);
    }
    if (kind == chem::KIND_SITE) {
        return make_site(feature, *mapping, reference_id, begin, end, reference_sequence,
                         infer_reactive_atoms);
    }
    if (kind == chem::KIND_CONNECTION) {
        return make_connection(feature, *mapping, reference_id, begin, end);
    }
    return make_variant(feature, *mapping, reference_id, begin, end, reference_sequence);
}

} // namespace

FeatureConversion convert_feature(const UniProtFeature& feature, const std::string& reference_id,
                                  int begin, int end, const std::string& reference_sequence,
                                  bool infer_reactive_atoms) {
    FeatureConversion result;
    if (feature.begin == 0 || feature.end == 0 || begin == 0 || end == 0) {
        result.reason = REASON_UNKNOWN_POSITION;
        return result;
    }
    // A malformed range (AddTarget) or an inconsistent annotation (Validate) throws
    // std::invalid_argument; the caller reports the feature instead of failing the entry.
    try {
        chem::Annotation annotation = make_annotation(feature, reference_id, begin, end,
                                                      reference_sequence, infer_reactive_atoms);
        if (feature.begin_modifier != EXACT_MODIFIER || feature.end_modifier != EXACT_MODIFIER) {
            annotation.SetProperty(PROPERTY_LOCATION_UNCERTAIN, chem::Value::FromBool(true));
        }
        chem::KindRegistry::Instance().Validate(annotation);
        result.annotation = std::move(annotation);
        result.converted = true;
    } catch (const std::invalid_argument& error) {
        result.reason = error.what();
    }
    return result;
}

} // namespace vallis::bio::annotation
