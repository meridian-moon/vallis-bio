/// \file uniprot_annotator.h
/// \brief Structure annotations built from a UniProtKB entry.
#pragma once

#include "vallis/bio/annotation/uniprot_entry.h"

#include "vallis/chem/annotation/annotation_set.h"

#include <cstddef>
#include <string>
#include <vector>

namespace OEChem {
class OEMolBase;
}

namespace OEBio {
class OEDesignUnit;
}

namespace vallis::bio::annotation {

/// \brief The most cells, (canonical residues + 1) x (isoform residues + 1), an isoform
/// alignment may take.
///
/// The aligner keeps three integer matrices of that many cells, so the limit caps the alignment
/// at about 300 MB. Only the part where the isoform differs from the canonical is aligned, with a
/// few shared residues on each side, so real isoforms of even the longest proteins fit; an
/// isoform whose differing part exceeds the limit is refused.
inline constexpr std::size_t ISOFORM_ALIGNMENT_MAX_CELLS = 25000000;

/// \brief What UniProtAnnotator annotates and how strictly it aligns.
struct UniProtAnnotatorOptions {
    /// \brief UniProtKB feature types to convert, such as ``Active site``; empty means all.
    std::vector<std::string> feature_types;
    /// \brief Chains to align; empty means every chain with an amino-acid residue.
    std::vector<std::string> chains;
    /// \brief Lowest identity a chain's alignment may reach, passed to ``align_to_reference``.
    double min_identity = 0.9;
    /// \brief Lowest coverage a chain's alignment may reach, passed to ``align_to_reference``.
    double min_coverage = 0.5;
    /// \brief Whether to annotate each aligned chain's differences from the reference.
    bool annotate_differences = true;
    /// \brief Whether to infer the reactive atom of nucleophilic active sites.
    bool infer_reactive_atoms = true;
};

/// \brief A chain aligned to the selected reference.
struct AlignedChain {
    /// \brief The chain id.
    std::string chain;
    /// \brief The reference the chain is aligned to, such as ``UniProtKB:P00533``.
    std::string reference_id;
    /// \brief Identical aligned columns over aligned columns.
    double identity = 0.0;
    /// \brief Aligned construct positions over construct positions, without expression tags.
    double coverage = 0.0;
};

/// \brief A chain that was not aligned.
struct SkippedChain {
    /// \brief The chain id.
    std::string chain;
    /// \brief Why, as ``align_to_reference`` reported it.
    std::string reason;
};

/// \brief A UniProtKB feature that was not converted.
struct SkippedFeature {
    /// \brief The feature id, or ``<type> <begin>-<end>`` when the feature has none.
    std::string feature;
    /// \brief Why, such as ``not present in isoform``, ``reference residues differ in isoform``
    ///     or ``unknown position``.
    std::string reason;
};

/// \brief What one annotation run aligned and what it left out.
struct UniProtAnnotationReport {
    /// \brief The aligned chains, in the order they were tried.
    std::vector<AlignedChain> aligned;
    /// \brief The chains that could not be aligned, in the order they were tried.
    std::vector<SkippedChain> skipped_chains;
    /// \brief The features that were not converted, in the entry's order.
    std::vector<SkippedFeature> skipped_features;
};

/// \brief A new annotation set and the report of the run that filled it.
struct AnnotationResult {
    /// \brief The annotations, reference sequences and sequence maps.
    vallis::chem::annotation::AnnotationSet set;
    /// \brief What was aligned and what was left out.
    UniProtAnnotationReport report;
};

/// \brief Annotates a structure from a UniProtKB entry, or one of its isoforms.
///
/// A run adds the canonical sequence as the reference ``UniProtKB:<accession>`` and, for an
/// isoform other than the one the canonical entry displays, the isoform as
/// ``UniProtKB:<isoform accession>``; the isoform, when added, is the selected reference, else
/// the canonical. Each chain is aligned to the selected reference with ``align_to_reference``.
/// Every feature of the canonical entry whose type ``feature_types`` admits becomes an
/// annotation with ``REFERENCE_RANGE`` targets on the selected reference, so it keeps its full
/// extent whatever part of it the structure holds. With an isoform selected, feature positions
/// are carried from the canonical sequence to the isoform through a semi-global alignment of the
/// isoform to the canonical, so canonical residues beyond the isoform's ends stay unmapped. The
/// residues the two share at their starts and ends map one to one, and only the part between
/// them is aligned, which ``ISOFORM_ALIGNMENT_MAX_CELLS`` bounds:
/// a feature partly outside the isoform keeps its mapped part and gets the property
/// ``partial = true``, as does a range with an isoform deletion or insertion inside it, and
/// one with no mapped position is reported, not converted. Variant features state the
/// canonical's residues, so with an isoform selected an ``Alternative sequence`` is reported
/// (``describes an isoform of the canonical sequence``), and a ``Natural variant``,
/// ``Mutagenesis`` or ``Sequence conflict`` that is partial, or whose original residues are not
/// the isoform's at the carried range, is reported (``reference residues differ in isoform``);
/// one without original residues takes the isoform's. With
/// ``annotate_differences``, each aligned chain's differences from the reference are annotated
/// as well; a substitution takes the origin of a header SEQADV variant on the same residue, or
/// ``species_difference`` when the chain's source organism is known and is not the entry's.
///
/// Every annotation carries provenance: source ``UniProtKB``, ``source_version``
/// ``entry <entry version>``, ``record_id`` the accession (the isoform's for differences from
/// an isoform), a feature's ECO evidence codes and PubMed references, and ``created_by``
/// ``vallis-bio <version> UniProtAnnotator``.
class UniProtAnnotator {
public:
    /// \brief An annotator with the given options.
    explicit UniProtAnnotator(UniProtAnnotatorOptions options = {});

    /// \brief Annotate a molecule from a canonical entry, in a new set.
    ///
    /// \param mol The structure.
    /// \param canonical The canonical UniProtKB entry.
    /// \return The new set and the run's report.
    /// \throws std::invalid_argument When a reference conflicts with one the set holds.
    AnnotationResult Annotate(const OEChem::OEMolBase& mol, const UniProtEntry& canonical) const;

    /// \brief Annotate a molecule from an isoform of a canonical entry, in a new set.
    ///
    /// \param mol The structure.
    /// \param canonical The canonical UniProtKB entry, whose features are converted.
    /// \param isoform The isoform's entry; the displayed isoform behaves as no isoform.
    /// \return The new set and the run's report.
    /// \throws std::invalid_argument ``isoform <accession> is not listed in <canonical>`` when
    ///     the canonical entry does not list the isoform, or ``isoform <accession> differs from
    ///     <canonical> over <n> x <m> residues, more than the alignment limit`` when aligning the
    ///     part where they differ would take more than ``ISOFORM_ALIGNMENT_MAX_CELLS`` cells.
    AnnotationResult Annotate(const OEChem::OEMolBase& mol, const UniProtEntry& canonical,
                              const UniProtEntry& isoform) const;

    /// \brief Annotate a molecule into the caller's set.
    ///
    /// The set keeps what it held; the run adds to it. The set is unchanged when the call
    /// throws.
    ///
    /// \param mol The structure.
    /// \param canonical The canonical UniProtKB entry, whose features are converted.
    /// \param isoform The isoform's entry, or null for the canonical sequence.
    /// \param set The set to add to.
    /// \return The run's report.
    /// \throws std::invalid_argument When the canonical entry does not list the isoform, the
    ///     isoform differs from the canonical over more than the alignment limit (as for
    ///     Annotate), or a reference conflicts with one the set holds.
    UniProtAnnotationReport AnnotateInto(const OEChem::OEMolBase& mol,
                                         const UniProtEntry& canonical, const UniProtEntry* isoform,
                                         vallis::chem::annotation::AnnotationSet& set) const;

    /// \brief Annotate the component tagged ``protein`` of a design unit, in a new set.
    ///
    /// The sequence maps carry the component ``protein``.
    ///
    /// \param du The design unit.
    /// \param canonical The canonical UniProtKB entry, whose features are converted.
    /// \param isoform The isoform's entry, or null for the canonical sequence.
    /// \return The new set and the run's report.
    /// \throws std::invalid_argument When the design unit has no ``protein`` component, the
    ///     canonical entry does not list the isoform, or the isoform differs from the canonical
    ///     over more than the alignment limit (as for the molecule Annotate).
    AnnotationResult Annotate(const OEBio::OEDesignUnit& du, const UniProtEntry& canonical,
                              const UniProtEntry* isoform = nullptr) const;

    /// \brief Annotate the component tagged ``protein`` of a design unit into the caller's set.
    ///
    /// \param du The design unit.
    /// \param canonical The canonical UniProtKB entry, whose features are converted.
    /// \param isoform The isoform's entry, or null for the canonical sequence.
    /// \param set The set to add to; unchanged when the call throws.
    /// \return The run's report.
    /// \throws std::invalid_argument As for the design-unit Annotate, or when a reference
    ///     conflicts with one the set holds.
    UniProtAnnotationReport AnnotateInto(const OEBio::OEDesignUnit& du,
                                         const UniProtEntry& canonical, const UniProtEntry* isoform,
                                         vallis::chem::annotation::AnnotationSet& set) const;

private:
    UniProtAnnotatorOptions options_;
};

} // namespace vallis::bio::annotation
