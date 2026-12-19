/// \file uniprot_entry.h
/// \brief A UniProtKB entry read from the UniProt REST API's JSON format.
#pragma once

#include <string>
#include <vector>

namespace vallis::bio::annotation {

/// \brief One evidence attribution of a UniProtKB feature.
struct UniProtEvidence {
    /// \brief ECO evidence code, such as ``ECO:0000269``.
    std::string code;
    /// \brief Source database of the evidence, such as ``PubMed``; empty when none is given.
    std::string source;
    /// \brief Identifier in the source database; empty when none is given.
    std::string id;
};

/// \brief One sequence feature of a UniProtKB entry.
///
/// Positions are 1-based and inclusive, on the entry's sequence. A position UniProtKB marks
/// unknown has no value and reads as 0, with its modifier (``UNKNOWN``) kept.
struct UniProtFeature {
    /// \brief Feature type as UniProtKB spells it, such as ``Active site`` or ``Domain``.
    std::string type;
    /// \brief First position, or 0 when unknown.
    int begin = 0;
    /// \brief Last position, or 0 when unknown.
    int end = 0;
    /// \brief Certainty of the first position: ``EXACT``, ``OUTSIDE``, ``UNSURE`` or ``UNKNOWN``.
    std::string begin_modifier = "EXACT";
    /// \brief Certainty of the last position, as for ``begin_modifier``.
    std::string end_modifier = "EXACT";
    /// \brief Free-text description; empty when none is given.
    std::string description;
    /// \brief Stable feature identifier, such as ``VSP_002887``; empty when none is given.
    std::string feature_id;
    /// \brief Evidence attributions, in the entry's order.
    std::vector<UniProtEvidence> evidences;
    /// \brief Name of the bound ligand of a binding site, such as ``Zn(2+)``.
    std::string ligand_name;
    /// \brief Identifier of the bound ligand, such as ``ChEBI:CHEBI:29105``.
    std::string ligand_id;
    /// \brief Residues an alternative sequence or variant replaces; empty for a deletion.
    std::string original_sequence;
    /// \brief Replacement sequences; empty for a deletion.
    std::vector<std::string> alternative_sequences;
};

/// \brief One isoform listed in an entry's ALTERNATIVE PRODUCTS comment.
struct UniProtIsoform {
    /// \brief Isoform accession, such as ``P00533-2``.
    std::string id;
    /// \brief The isoform's name followed by its synonyms.
    std::vector<std::string> names;
    /// \brief Whether the entry's sequence is this isoform's.
    bool displayed = false;
};

/// \brief A UniProtKB entry: identity, sequence, features and isoforms.
///
/// Read from the JSON the UniProt REST API returns for
/// ``https://rest.uniprot.org/uniprotkb/<accession>.json``. Fields the parser does not read
/// are ignored; a field that is absent leaves its getter's empty or zero value.
class UniProtEntry {
public:
    /// \brief Parse an entry from UniProt REST JSON text.
    ///
    /// \param text The JSON document.
    /// \return The entry.
    /// \throws std::invalid_argument When the text is not JSON, ``primaryAccession`` or
    ///     ``sequence.value`` is missing, or a field read has the wrong type or an integer out of
    ///     range. The message starts with the JSON path, such as
    ///     ``$.primaryAccession: missing``; the path is ``$`` when the text is not JSON.
    static UniProtEntry FromJson(const std::string& text);

    /// \brief Parse an entry from a file of UniProt REST JSON.
    ///
    /// A path ending in ``.gz`` is read as gzip-compressed text, any other as plain text.
    ///
    /// \param path The file to read.
    /// \return The entry.
    /// \throws std::runtime_error ``cannot read <path>`` when the file cannot be opened or read.
    /// \throws std::invalid_argument As for FromJson.
    static UniProtEntry FromFile(const std::string& path);

    /// \brief The primary accession, such as ``P00533`` or, for an isoform, ``P00533-2``.
    const std::string& GetAccession() const { return accession_; }
    /// \brief The entry name, such as ``EGFR_HUMAN``.
    const std::string& GetEntryName() const { return entry_name_; }
    /// \brief The entry's version in UniProtKB.
    int GetEntryVersion() const { return entry_version_; }
    /// \brief The sequence's version in UniProtKB.
    int GetSequenceVersion() const { return sequence_version_; }
    /// \brief The recommended full protein name.
    const std::string& GetProteinName() const { return protein_name_; }
    /// \brief The gene names, one per gene that has one, in the entry's order.
    const std::vector<std::string>& GetGeneNames() const { return gene_names_; }
    /// \brief The organism's scientific name.
    const std::string& GetOrganism() const { return organism_; }
    /// \brief The organism's NCBI taxonomy identifier.
    int GetTaxonId() const { return taxon_id_; }
    /// \brief The sequence, one letter per residue.
    const std::string& GetSequence() const { return sequence_; }
    /// \brief The sequence features, in the entry's order.
    const std::vector<UniProtFeature>& GetFeatures() const { return features_; }
    /// \brief The isoforms of the ALTERNATIVE PRODUCTS comments, in the entry's order.
    const std::vector<UniProtIsoform>& GetIsoforms() const { return isoforms_; }

    /// \brief Whether the entry lists an isoform with this accession.
    bool ListsIsoform(const std::string& accession) const;

    /// \brief The accession of the isoform whose sequence the entry displays.
    ///
    /// \return The first displayed isoform's accession, or empty when none is listed.
    std::string DisplayedIsoform() const;

private:
    std::string accession_;
    std::string entry_name_;
    int entry_version_ = 0;
    int sequence_version_ = 0;
    std::string protein_name_;
    std::vector<std::string> gene_names_;
    std::string organism_;
    int taxon_id_ = 0;
    std::string sequence_;
    std::vector<UniProtFeature> features_;
    std::vector<UniProtIsoform> isoforms_;
};

} // namespace vallis::bio::annotation
