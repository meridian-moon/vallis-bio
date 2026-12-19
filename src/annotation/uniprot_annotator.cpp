#include "vallis/bio/annotation/uniprot_annotator.h"

#include "feature_mapping.h"

#include "vallis/bio/StructureHealth/StructureHealth.h"

#include "vallis/chem/MolIO/structure/oemol_bridge.h"
#include "vallis/chem/MolIO/structure/structure.h"
#include "vallis/chem/annotation/differences.h"
#include "vallis/chem/annotation/header.h"
#include "vallis/chem/annotation/kinds.h"
#include "vallis/chem/annotation/sequence.h"
#include "vallis/chem/annotation/value.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace vallis::bio::annotation {

namespace {

namespace chem = vallis::chem::annotation;
namespace structure = Vallis::MolIO::structure;

constexpr const char* SOURCE = "UniProtKB";
constexpr const char* REFERENCE_PREFIX = "UniProtKB:";
constexpr const char* PUBMED = "PubMed";
constexpr const char* PROTEIN_COMPONENT = "protein";
constexpr const char* ORGANISM_TAXID = "ORGANISM_TAXID";
constexpr const char* PROPERTY_PARTIAL = "partial";
constexpr const char* REASON_NOT_IN_ISOFORM = "not present in isoform";
constexpr const char* REASON_DESCRIBES_ISOFORM = "describes an isoform of the canonical sequence";
constexpr const char* REASON_RESIDUES_DIFFER = "reference residues differ in isoform";

constexpr const char* ALTERNATIVE_SEQUENCE = "Alternative sequence";
// The variant types other than an alternative sequence, which state the canonical's residues.
constexpr std::array<const char*, 3> CANONICAL_VARIANTS = {
    "Natural variant",
    "Mutagenesis",
    "Sequence conflict",
};

// UniProtKB writes these as two positions joined, not as a range: the residues between the two
// partners are not part of the feature.
constexpr const char* DISULFIDE_BOND = "Disulfide bond";
constexpr const char* CROSS_LINK = "Cross-link";

/// Aligns one chain of the annotated structure to a reference of the set.
using ChainAligner = std::function<chem::SequenceMap(
    chem::AnnotationSet&, const std::string&, const std::string&, const chem::AlignmentOptions&)>;

std::string created_by() {
    return "vallis-bio " + std::to_string(VALLIS_BIO_VERSION_MAJOR) + "." +
           std::to_string(VALLIS_BIO_VERSION_MINOR) + "." +
           std::to_string(VALLIS_BIO_VERSION_PATCH) + " UniProtAnnotator";
}

std::string reference_id_of(const UniProtEntry& entry) {
    return REFERENCE_PREFIX + entry.GetAccession();
}

/// The provenance every annotation and reference from an entry starts from.
chem::Provenance entry_provenance(const UniProtEntry& entry) {
    chem::Provenance provenance;
    provenance.source = SOURCE;
    provenance.source_version = "entry " + std::to_string(entry.GetEntryVersion());
    provenance.record_id = entry.GetAccession();
    provenance.created_by = created_by();
    return provenance;
}

chem::ReferenceSequence make_reference(const UniProtEntry& entry) {
    chem::ReferenceSequence reference;
    reference.id = reference_id_of(entry);
    reference.sequence = entry.GetSequence();
    reference.description = entry.GetProteinName();
    reference.organism = entry.GetOrganism();
    reference.taxon_id = entry.GetTaxonId();
    reference.provenance = entry_provenance(entry);
    return reference;
}

/// The entry's provenance with a feature's evidence codes and PubMed references, each once.
chem::Provenance feature_provenance(const UniProtEntry& entry, const UniProtFeature& feature) {
    chem::Provenance provenance = entry_provenance(entry);
    for (const UniProtEvidence& evidence : feature.evidences) {
        if (!evidence.code.empty() &&
            std::find(provenance.evidence.begin(), provenance.evidence.end(), evidence.code) ==
                provenance.evidence.end()) {
            provenance.evidence.push_back(evidence.code);
        }
        if (evidence.source == PUBMED && !evidence.id.empty()) {
            chem::Reference reference{PUBMED, evidence.id, ""};
            if (std::find(provenance.references.begin(), provenance.references.end(), reference) ==
                provenance.references.end()) {
                provenance.references.push_back(std::move(reference));
            }
        }
    }
    return provenance;
}

std::string feature_name(const UniProtFeature& feature) {
    if (!feature.feature_id.empty()) {
        return feature.feature_id;
    }
    return feature.type + " " + std::to_string(feature.begin) + "-" + std::to_string(feature.end);
}

bool selected_type(const UniProtAnnotatorOptions& options, const UniProtFeature& feature) {
    return options.feature_types.empty() ||
           std::find(options.feature_types.begin(), options.feature_types.end(), feature.type) !=
               options.feature_types.end();
}

std::string trimmed(const std::string& text) {
    const auto first = text.find_first_not_of(' ');
    if (first == std::string::npos) {
        return "";
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

/// The chains with an amino-acid residue, in the order of their first such atom.
std::vector<std::string> protein_chains(const OEChem::OEMolBase& mol) {
    std::vector<std::string> chains;
    std::set<std::string> seen;
    for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        if (!OEChem::OEHasResidue(atom)) {
            continue;
        }
        const OEChem::OEResidue& residue = OEChem::OEAtomGetResidue(atom);
        if (!OEBio::OEIsStandardProteinResidue(residue)) {
            continue;
        }
        std::string chain = trimmed(residue.GetExtChainID());
        if (seen.insert(chain).second) {
            chains.push_back(std::move(chain));
        }
    }
    return chains;
}

// Shared residues kept on each side of the part where an isoform differs from the canonical
// when that part is aligned. They hold it in place: under a semi-global alignment, a short
// isoform part alone could align anywhere inside a long canonical one.
constexpr std::size_t ISOFORM_ANCHOR = 30;

/// The isoform position of each canonical position (index 0 unused), 0 where unaligned.
///
/// The residues the two sequences share at their starts and at their ends map one to one. Only
/// the part between them, with up to ISOFORM_ANCHOR shared residues on each side, is aligned, so
/// the alignment stays small for real isoforms however long the protein; a pure deletion or
/// insertion needs none. That part of the isoform is aligned to the canonical as a construct,
/// semi-globally, so canonical residues beyond either end of the isoform cost nothing. A global
/// alignment charges a missing canonical tail as one gap and can then pair the isoform's last
/// residue with the canonical's last, carrying C-terminal features to a single isoform residue.
///
/// \throws std::invalid_argument When the aligned part would take more than
///     ISOFORM_ALIGNMENT_MAX_CELLS cells.
std::vector<int> canonical_to_isoform(const UniProtEntry& canonical, const UniProtEntry& isoform) {
    const std::string& canonical_sequence = canonical.GetSequence();
    const std::string& isoform_sequence = isoform.GetSequence();
    const std::size_t canonical_length = canonical_sequence.size();
    const std::size_t isoform_length = isoform_sequence.size();
    const std::size_t shorter = std::min(canonical_length, isoform_length);
    std::size_t prefix = 0;
    while (prefix < shorter && canonical_sequence[prefix] == isoform_sequence[prefix]) {
        ++prefix;
    }
    // The suffix stops where the prefix ends, so that no residue is in both.
    std::size_t suffix = 0;
    while (suffix < shorter - prefix && canonical_sequence[canonical_length - 1 - suffix] ==
                                            isoform_sequence[isoform_length - 1 - suffix]) {
        ++suffix;
    }

    std::vector<int> positions(canonical_length + 1, 0);
    for (std::size_t position = 1; position <= prefix; ++position) {
        positions[position] = static_cast<int>(position);
    }
    for (std::size_t back = 0; back < suffix; ++back) {
        positions[canonical_length - back] = static_cast<int>(isoform_length - back);
    }
    const std::size_t canonical_part = canonical_length - prefix - suffix;
    const std::size_t isoform_part = isoform_length - prefix - suffix;
    if (canonical_part == 0 || isoform_part == 0) {
        return positions;
    }

    const std::size_t before = std::min(prefix, ISOFORM_ANCHOR);
    const std::size_t after = std::min(suffix, ISOFORM_ANCHOR);
    const std::size_t canonical_window = canonical_part + before + after;
    const std::size_t isoform_window = isoform_part + before + after;
    // Compared by division, as the product of two sequence lengths can overflow.
    if (canonical_window + 1 > ISOFORM_ALIGNMENT_MAX_CELLS / (isoform_window + 1)) {
        throw std::invalid_argument(
            "isoform " + isoform.GetAccession() + " differs from " + canonical.GetAccession() +
            " over " + std::to_string(canonical_part) + " x " + std::to_string(isoform_part) +
            " residues, more than the alignment limit");
    }
    const std::size_t window_start = prefix - before;
    for (const chem::Run& run :
         chem::align_sequences(canonical_sequence.substr(window_start, canonical_window),
                               isoform_sequence.substr(window_start, isoform_window),
                               chem::AlignmentMode::SEMI_GLOBAL)) {
        if (run.type != chem::RunType::MATCH) {
            continue;
        }
        for (int offset = 0; offset < run.length; ++offset) {
            const std::size_t canonical_position =
                window_start + static_cast<std::size_t>(run.reference_begin + offset);
            const std::size_t isoform_position =
                window_start + static_cast<std::size_t>(run.construct_begin + offset);
            // The anchors already map one to one; only pairs between the differing parts are
            // taken, which keeps the map increasing whatever the alignment does with them.
            if (canonical_position > prefix && canonical_position <= prefix + canonical_part &&
                isoform_position > prefix && isoform_position <= prefix + isoform_part) {
                positions[canonical_position] = static_cast<int>(isoform_position);
            }
        }
    }
    return positions;
}

/// A feature's positions carried to the selected reference.
struct CarriedRange {
    int begin = 0;
    int end = 0;
    bool partial = false;
};

/// Carry a feature to the isoform; false when no position of it maps.
///
/// The two partners of a connection keep both their positions and are never partial, as the
/// residues between them are not part of it; a connection with an unmapped partner does not map.
/// A range is carried to its first and last mapped positions, which are its own begin and end
/// when both map, and is partial unless every one of its canonical positions maps to
/// consecutive isoform positions: an isoform deletion or insertion inside it makes it partial.
/// A reversed range is carried like a connection, for convert_feature to judge as it would
/// without an isoform.
bool carry_to_isoform(const UniProtFeature& feature, const std::vector<int>& positions,
                      CarriedRange& out) {
    const std::size_t canonical_length = positions.size() - 1;
    if (feature.type == DISULFIDE_BOND || feature.type == CROSS_LINK ||
        feature.begin > feature.end) {
        const auto mapped = [&](int position) {
            return position >= 1 && static_cast<std::size_t>(position) <= canonical_length
                       ? positions[static_cast<std::size_t>(position)]
                       : 0;
        };
        const int begin = mapped(feature.begin);
        const int end = mapped(feature.end);
        if (begin == 0 || end == 0) {
            return false;
        }
        out = {begin, end, false};
        return true;
    }
    // Only positions inside the canonical can map, so the walk is bounded by its length
    // whatever range an entry gives (a malformed one can reach INT_MAX).
    if (feature.end < 1) {
        return false;
    }
    const std::size_t from = static_cast<std::size_t>(std::max(feature.begin, 1));
    const std::size_t to = std::min(static_cast<std::size_t>(feature.end), canonical_length);
    int first = 0;
    int last = 0;
    std::size_t mapped_count = 0;
    for (std::size_t position = from; position <= to; ++position) {
        const int carried = positions[position];
        if (carried == 0) {
            continue;
        }
        if (first == 0) {
            first = carried;
        }
        last = carried;
        ++mapped_count;
    }
    if (first == 0) {
        return false;
    }
    const std::int64_t length = std::int64_t{feature.end} - feature.begin + 1;
    const bool partial = static_cast<std::int64_t>(mapped_count) != length ||
                         std::int64_t{last} - first + 1 != length;
    out = {first, last, partial};
    return true;
}

/// Whether a variant carried to the isoform still states the isoform's residues at its range.
///
/// A partial range has lost residues its original sequence names, and an aligned column can pair
/// different residues, so the canonical's residues hold only where the isoform has them too. A
/// variant without original residues takes the isoform's own.
bool residues_hold_in_isoform(const UniProtFeature& feature, const CarriedRange& range,
                              const std::string& isoform_sequence) {
    if (range.partial) {
        return false;
    }
    if (feature.original_sequence.empty()) {
        return true;
    }
    if (range.begin < 1 || range.end < range.begin ||
        static_cast<std::size_t>(range.end) > isoform_sequence.size()) {
        return false;
    }
    return isoform_sequence.compare(static_cast<std::size_t>(range.begin) - 1,
                                    static_cast<std::size_t>(range.end - range.begin) + 1,
                                    feature.original_sequence) == 0;
}

/// The positive integers of a comma- or space-separated list; other items are left out.
std::vector<int> parse_taxids(const std::string& text) {
    constexpr const char* SEPARATORS = ", \t\r\n";
    std::vector<int> taxids;
    std::size_t begin = text.find_first_not_of(SEPARATORS);
    while (begin != std::string::npos) {
        const std::size_t end = std::min(text.find_first_of(SEPARATORS, begin), text.size());
        const char* first = text.data() + begin;
        const char* last = text.data() + end;
        int taxid = 0;
        const auto [stop, error] = std::from_chars(first, last, taxid);
        if (error == std::errc() && stop == last && taxid > 0) {
            taxids.push_back(taxid);
        }
        begin = text.find_first_not_of(SEPARATORS, end);
    }
    return taxids;
}

/// An mmCIF source category and its item holding the source organism's taxon id.
struct SourceCategory {
    const char* name;
    const char* taxid_item;
};

// The categories MolIO reads an entity's SOURCE ORGANISM_TAXID from.
constexpr std::array<SourceCategory, 3> SOURCE_CATEGORIES = {{
    {"_entity_src_gen", "pdbx_gene_src_ncbi_taxonomy_id"},
    {"_entity_src_nat", "pdbx_ncbi_taxonomy_id"},
    {"_pdbx_entity_src_syn", "ncbi_taxonomy_id"},
}};

/// The taxon ids of an entity's mmCIF source rows after the first.
///
/// MolIO models only an entity's first source row as SOURCE tokens and keeps the others as raw
/// rows, but a chimeric entity has one row per fusion partner (2RH1: human, then T4 phage).
std::vector<int> later_source_taxids(const structure::Structure& header,
                                     const std::string& entity_id) {
    std::vector<int> taxids;
    for (const structure::RawCategory& category : header.extra_rows) {
        const auto source = std::find_if(
            SOURCE_CATEGORIES.begin(), SOURCE_CATEGORIES.end(),
            [&](const SourceCategory& candidate) { return category.name == candidate.name; });
        if (source == SOURCE_CATEGORIES.end()) {
            continue;
        }
        const auto& items = category.items;
        const auto entity_item = std::find(items.begin(), items.end(), "entity_id");
        const auto taxid_item = std::find(items.begin(), items.end(), source->taxid_item);
        if (entity_item == items.end() || taxid_item == items.end()) {
            continue;
        }
        const auto entity_column = static_cast<std::size_t>(entity_item - items.begin());
        const auto taxid_column = static_cast<std::size_t>(taxid_item - items.begin());
        for (const std::vector<std::string>& row : category.rows) {
            if (row.size() > std::max(entity_column, taxid_column) &&
                structure::text_from_raw(row[entity_column]) == entity_id) {
                const std::vector<int> listed =
                    parse_taxids(structure::text_from_raw(row[taxid_column]));
                taxids.insert(taxids.end(), listed.begin(), listed.end());
            }
        }
    }
    return taxids;
}

/// The source organism taxon ids of a chain's entity; empty when unknown.
///
/// They are the ids the entity's SOURCE ORGANISM_TAXID token lists, which a chimeric entity read
/// from PDB format gives as one id per fusion partner (``9606, 10665``), and those of the entity's
/// later mmCIF source rows.
std::vector<int> organism_taxids(const structure::Structure& header, const std::string& chain) {
    for (const structure::Entity& entity : header.entities) {
        if (std::find(entity.strand_ids.begin(), entity.strand_ids.end(), chain) ==
            entity.strand_ids.end()) {
            continue;
        }
        std::vector<int> taxids;
        for (const structure::SpecToken& token : entity.source) {
            if (token.first == ORGANISM_TAXID) {
                const std::vector<int> listed = parse_taxids(token.second);
                taxids.insert(taxids.end(), listed.begin(), listed.end());
            }
        }
        const std::vector<int> later = later_source_taxids(header, entity.id);
        taxids.insert(taxids.end(), later.begin(), later.end());
        return taxids;
    }
    return {};
}

/// The origins of the header's variants, by observed residue (component and name ignored).
std::map<chem::ResidueKey, std::string> header_variant_origins(const OEChem::OEMolBase& mol) {
    chem::AnnotationSet scratch;
    chem::annotate_from_header(mol, scratch);
    std::map<chem::ResidueKey, std::string> origins;
    for (const chem::Annotation& annotation : scratch.OfKind(chem::KIND_VARIANT)) {
        const chem::VariantAnnotation variant = chem::VariantAnnotation::FromAnnotation(annotation);
        const std::string origin = variant.GetOrigin();
        if (origin.empty()) {
            continue;
        }
        for (chem::ResidueKey key : variant.ObservedResidueKeys()) {
            key.component.clear();
            origins.emplace(std::move(key), origin);
        }
    }
    return origins;
}

/// Give the substitutions among ``ids`` their header origin, or ``species_difference``.
void classify_substitutions(chem::AnnotationSet& set, const std::vector<std::string>& ids,
                            const std::map<chem::ResidueKey, std::string>& header_origins,
                            bool species_difference) {
    for (const std::string& id : ids) {
        const chem::Annotation annotation = set.Get(id);
        if (annotation.GetKind() != chem::KIND_VARIANT ||
            annotation.GetType() != chem::VARIANT_SUBSTITUTION) {
            continue;
        }
        chem::VariantAnnotation variant = chem::VariantAnnotation::FromAnnotation(annotation);
        std::string origin = variant.GetOrigin();
        for (chem::ResidueKey key : variant.ObservedResidueKeys()) {
            key.component.clear();
            const auto found = header_origins.find(key);
            if (found != header_origins.end()) {
                origin = found->second;
                break;
            }
        }
        if (species_difference && origin == chem::ORIGIN_UNCLASSIFIED) {
            origin = chem::ORIGIN_SPECIES_DIFFERENCE;
        }
        if (origin != variant.GetOrigin()) {
            variant.SetOrigin(origin);
            set.Replace(variant);
        }
    }
}

/// The isoform a run selects: null for none or for the isoform the canonical entry displays.
const UniProtEntry* selected_isoform(const UniProtEntry& canonical, const UniProtEntry* isoform) {
    if (isoform == nullptr) {
        return nullptr;
    }
    if (!canonical.ListsIsoform(isoform->GetAccession())) {
        throw std::invalid_argument("isoform " + isoform->GetAccession() + " is not listed in " +
                                    canonical.GetAccession());
    }
    return isoform->GetAccession() == canonical.DisplayedIsoform() ? nullptr : isoform;
}

void convert_features(const UniProtAnnotatorOptions& options, const UniProtEntry& canonical,
                      const UniProtEntry& selected, bool isoform_selected, chem::AnnotationSet& set,
                      UniProtAnnotationReport& report) {
    const std::string reference_id = reference_id_of(selected);
    const std::vector<int> positions =
        isoform_selected ? canonical_to_isoform(canonical, selected) : std::vector<int>();
    for (const UniProtFeature& feature : canonical.GetFeatures()) {
        if (!selected_type(options, feature)) {
            continue;
        }
        // An alternative sequence turns the canonical into an isoform; on the selected isoform
        // it would state that the isoform differs from itself, or from another isoform.
        if (isoform_selected && feature.type == ALTERNATIVE_SEQUENCE) {
            report.skipped_features.push_back({feature_name(feature), REASON_DESCRIBES_ISOFORM});
            continue;
        }
        // An unknown position is left for convert_feature to report, carried or not.
        CarriedRange range{feature.begin, feature.end, false};
        if (isoform_selected && feature.begin != 0 && feature.end != 0) {
            if (!carry_to_isoform(feature, positions, range)) {
                report.skipped_features.push_back({feature_name(feature), REASON_NOT_IN_ISOFORM});
                continue;
            }
            const bool canonical_variant =
                std::find(CANONICAL_VARIANTS.begin(), CANONICAL_VARIANTS.end(), feature.type) !=
                CANONICAL_VARIANTS.end();
            if (canonical_variant &&
                !residues_hold_in_isoform(feature, range, selected.GetSequence())) {
                report.skipped_features.push_back({feature_name(feature), REASON_RESIDUES_DIFFER});
                continue;
            }
        }
        FeatureConversion conversion =
            convert_feature(feature, reference_id, range.begin, range.end, selected.GetSequence(),
                            options.infer_reactive_atoms);
        if (!conversion.converted) {
            report.skipped_features.push_back({feature_name(feature), conversion.reason});
            continue;
        }
        if (range.partial) {
            conversion.annotation.SetProperty(PROPERTY_PARTIAL, chem::Value::FromBool(true));
        }
        conversion.annotation.SetProvenance(feature_provenance(canonical, feature));
        set.Add(std::move(conversion.annotation));
    }
}

void annotate_differences(const OEChem::OEMolBase& mol, const UniProtEntry& canonical,
                          const UniProtEntry& selected, chem::AnnotationSet& set,
                          const std::vector<chem::SequenceMap>& maps) {
    const std::map<chem::ResidueKey, std::string> header_origins = header_variant_origins(mol);
    const structure::Structure header = structure::from_oemol(mol);
    chem::DifferenceOptions difference_options;
    difference_options.origin = chem::ORIGIN_UNCLASSIFIED;
    difference_options.provenance = entry_provenance(selected);
    const int taxon_id = canonical.GetTaxonId();
    for (const chem::SequenceMap& map : maps) {
        const std::vector<std::string> ids =
            chem::annotate_sequence_differences(set, map, difference_options);
        const std::vector<int> taxids = organism_taxids(header, map.GetChain());
        const bool species_difference =
            taxon_id != 0 && !taxids.empty() &&
            std::find(taxids.begin(), taxids.end(), taxon_id) == taxids.end();
        classify_substitutions(set, ids, header_origins, species_difference);
    }
}

/// Annotate a molecule, or a design unit's component ``mol``, into ``set``.
UniProtAnnotationReport annotate_structure(const UniProtAnnotatorOptions& options,
                                           const OEChem::OEMolBase& mol,
                                           const ChainAligner& align_chain,
                                           const UniProtEntry& canonical,
                                           const UniProtEntry* isoform, chem::AnnotationSet& set) {
    const UniProtEntry* chosen_isoform = selected_isoform(canonical, isoform);
    const UniProtEntry& selected = chosen_isoform != nullptr ? *chosen_isoform : canonical;
    const std::string reference_id = reference_id_of(selected);

    set.AddReference(make_reference(canonical));
    if (chosen_isoform != nullptr) {
        set.AddReference(make_reference(*chosen_isoform));
    }

    UniProtAnnotationReport report;
    chem::AlignmentOptions alignment_options;
    alignment_options.min_identity = options.min_identity;
    alignment_options.min_coverage = options.min_coverage;
    std::vector<chem::SequenceMap> maps;
    const std::vector<std::string> chains =
        options.chains.empty() ? protein_chains(mol) : options.chains;
    for (const std::string& chain : chains) {
        try {
            chem::SequenceMap map = align_chain(set, reference_id, chain, alignment_options);
            report.aligned.push_back({chain, reference_id, map.GetIdentity(), map.GetCoverage()});
            maps.push_back(std::move(map));
        } catch (const std::invalid_argument& error) {
            report.skipped_chains.push_back({chain, error.what()});
        }
    }

    convert_features(options, canonical, selected, chosen_isoform != nullptr, set, report);

    if (options.annotate_differences && !maps.empty()) {
        annotate_differences(mol, canonical, selected, set, maps);
    }
    return report;
}

/// Run ``annotate`` on a copy of ``set`` and keep the copy only when it succeeds.
template <class Run>
UniProtAnnotationReport into_copy(chem::AnnotationSet& set, const Run& annotate) {
    chem::AnnotationSet work = set;
    UniProtAnnotationReport report = annotate(work);
    set = std::move(work);
    return report;
}

/// Run ``annotate`` on the molecule of the design unit's ``protein`` component.
template <class Run>
UniProtAnnotationReport with_protein_component(const OEBio::OEDesignUnit& du, const Run& annotate) {
    for (OESystem::OEIter<std::pair<std::string, const OEChem::OEMolBase&>> tagged =
             du.GetTaggedComponents(OEBio::OEDesignUnitComponents::All);
         tagged; ++tagged) {
        if (tagged->first == PROTEIN_COMPONENT) {
            return annotate(tagged->second);
        }
    }
    throw std::invalid_argument(std::string("design unit has no component '") + PROTEIN_COMPONENT +
                                "'");
}

} // namespace

UniProtAnnotator::UniProtAnnotator(UniProtAnnotatorOptions options)
    : options_(std::move(options)) {}

AnnotationResult UniProtAnnotator::Annotate(const OEChem::OEMolBase& mol,
                                            const UniProtEntry& canonical) const {
    AnnotationResult result;
    result.report = AnnotateInto(mol, canonical, nullptr, result.set);
    return result;
}

AnnotationResult UniProtAnnotator::Annotate(const OEChem::OEMolBase& mol,
                                            const UniProtEntry& canonical,
                                            const UniProtEntry& isoform) const {
    AnnotationResult result;
    result.report = AnnotateInto(mol, canonical, &isoform, result.set);
    return result;
}

UniProtAnnotationReport UniProtAnnotator::AnnotateInto(const OEChem::OEMolBase& mol,
                                                       const UniProtEntry& canonical,
                                                       const UniProtEntry* isoform,
                                                       chem::AnnotationSet& set) const {
    const ChainAligner align_chain =
        [&mol](chem::AnnotationSet& target, const std::string& reference_id,
               const std::string& chain, const chem::AlignmentOptions& alignment_options) {
            return chem::align_to_reference(target, reference_id, mol, chain, alignment_options);
        };
    return into_copy(set, [&](chem::AnnotationSet& work) {
        return annotate_structure(options_, mol, align_chain, canonical, isoform, work);
    });
}

AnnotationResult UniProtAnnotator::Annotate(const OEBio::OEDesignUnit& du,
                                            const UniProtEntry& canonical,
                                            const UniProtEntry* isoform) const {
    AnnotationResult result;
    result.report = AnnotateInto(du, canonical, isoform, result.set);
    return result;
}

UniProtAnnotationReport UniProtAnnotator::AnnotateInto(const OEBio::OEDesignUnit& du,
                                                       const UniProtEntry& canonical,
                                                       const UniProtEntry* isoform,
                                                       chem::AnnotationSet& set) const {
    const ChainAligner align_chain =
        [&du](chem::AnnotationSet& target, const std::string& reference_id,
              const std::string& chain, const chem::AlignmentOptions& alignment_options) {
            return chem::align_to_reference(target, reference_id, du, PROTEIN_COMPONENT, chain,
                                            alignment_options);
        };
    return into_copy(set, [&](chem::AnnotationSet& work) {
        return with_protein_component(du, [&](const OEChem::OEMolBase& protein) {
            return annotate_structure(options_, protein, align_chain, canonical, isoform, work);
        });
    });
}

} // namespace vallis::bio::annotation
