#include <gtest/gtest.h>

#include "vallis/bio/StructureHealth/StructureHealth.h"
#include "vallis/bio/annotation.h"

#include <oebio.h>
#include <oechem.h>
#include <oeplatform.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <fstream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::bio::annotation::test {

namespace {

namespace chem = vallis::chem::annotation;

std::string data_path(const std::string& relative) {
    return std::string(VALLIS_BIO_ANNOTATION_TEST_DATA_DIR) + "/" + relative;
}

/// Read a structure from tests/data; OEChem picks the format from the extension.
OEChem::OEGraphMol read(const std::string& relative) {
    const std::string path = data_path(relative);
    OEChem::oemolistream stream;
    OEChem::OEGraphMol mol;
    if (!stream.open(path) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read " + path);
    }
    return mol;
}

/// Read a committed UniProtKB entry (release 2026_04).
UniProtEntry entry(const std::string& accession) {
    return UniProtEntry::FromFile(data_path("uniprot/" + accession + ".json.gz"));
}

/// The JSON text of a committed UniProtKB entry.
std::string entry_text(const std::string& accession) {
    const std::string path = data_path("uniprot/" + accession + ".json.gz");
    auto file = std::make_unique<OEPlatform::oeifstream>(path.c_str());
    if (!*file) {
        throw std::runtime_error("cannot read " + path);
    }
    OEPlatform::oeigzstream gz(file.release(), true);
    std::string text;
    std::array<char, 65536> buffer{};
    for (std::size_t count = gz.read(buffer.data(), buffer.size()); count > 0;
         count = gz.read(buffer.data(), buffer.size())) {
        text.append(buffer.data(), count);
    }
    return text;
}

std::string version_text() {
    return std::to_string(VALLIS_BIO_VERSION_MAJOR) + "." +
           std::to_string(VALLIS_BIO_VERSION_MINOR) + "." +
           std::to_string(VALLIS_BIO_VERSION_PATCH);
}

/// The substitutions of the set at a reference position.
std::vector<chem::VariantAnnotation> substitutions_at(const chem::AnnotationSet& set,
                                                      const std::string& reference_id,
                                                      int position) {
    std::vector<chem::VariantAnnotation> found;
    for (const chem::Annotation& annotation :
         set.OfKind(chem::KIND_VARIANT, chem::VARIANT_SUBSTITUTION)) {
        const chem::VariantAnnotation variant = chem::VariantAnnotation::FromAnnotation(annotation);
        chem::Target range;
        if (variant.GetReferenceRange(range) && range.reference_id == reference_id &&
            range.begin == position) {
            found.push_back(variant);
        }
    }
    return found;
}

/// Expect one substitution at a reference position, on the residue and with the origin given.
void expect_substitution(const chem::AnnotationSet& set, const std::string& reference_id,
                         int position, int residue_number, const std::string& origin) {
    const std::vector<chem::VariantAnnotation> found =
        substitutions_at(set, reference_id, position);
    ASSERT_EQ(found.size(), 1U) << "substitutions at " << position;
    const std::vector<chem::ResidueKey> residues = found[0].ObservedResidueKeys();
    ASSERT_EQ(residues.size(), 1U);
    EXPECT_EQ(residues[0].chain, "A");
    EXPECT_EQ(residues[0].number, residue_number);
    EXPECT_EQ(found[0].GetOrigin(), origin) << "at " << position;
}

const SkippedFeature* find_skipped_feature(const UniProtAnnotationReport& report,
                                           const std::string& feature) {
    const auto& skipped = report.skipped_features;
    const auto found = std::find_if(skipped.begin(), skipped.end(),
                                    [&](const SkippedFeature& s) { return s.feature == feature; });
    return found == skipped.end() ? nullptr : &*found;
}

/// The annotations with a REFERENCE_RANGE subject exactly ``begin`` to ``end`` on a reference.
std::vector<chem::Annotation> with_range(const chem::AnnotationSet& set, const std::string& kind,
                                         const std::string& reference_id, int begin, int end) {
    std::vector<chem::Annotation> found;
    for (const chem::Annotation& annotation : set.OfKind(kind)) {
        for (const chem::Target& target : annotation.GetTargets()) {
            if (target.form == chem::TargetForm::REFERENCE_RANGE &&
                target.reference_id == reference_id && target.begin == begin && target.end == end) {
                found.push_back(annotation);
                break;
            }
        }
    }
    return found;
}

/// The substitutions of the set with an origin.
int count_origin(const chem::AnnotationSet& set, const std::string& origin) {
    int count = 0;
    for (const chem::Annotation& annotation :
         set.OfKind(chem::KIND_VARIANT, chem::VARIANT_SUBSTITUTION)) {
        if (chem::VariantAnnotation::FromAnnotation(annotation).GetOrigin() == origin) {
            ++count;
        }
    }
    return count;
}

/// Read tests/data/6LU7.pdb with its SOURCE records replaced by ``source``, one per line.
///
/// 6LU7's own SOURCE records split a value across lines, which MolIO keeps as text rather than
/// tokens, so the replacement has one short token per record.
OEChem::OEGraphMol read_6lu7_with_source(const std::vector<std::string>& source) {
    const std::string path = data_path("6LU7.pdb");
    std::ifstream in(path);
    std::string text;
    bool replaced = false;
    for (std::string line; std::getline(in, line);) {
        if (line.rfind("SOURCE", 0) != 0) {
            text += line + "\n";
        } else if (!replaced) {
            for (const std::string& record : source) {
                text += record + "\n";
            }
            replaced = true;
        }
    }
    OEChem::oemolistream stream;
    stream.SetFormat(OEChem::OEFormat::PDB);
    OEChem::OEGraphMol mol;
    if (!replaced || !stream.openstring(text) || !OEChem::OEReadMolecule(stream, mol)) {
        throw std::runtime_error("cannot read the edited " + path);
    }
    return mol;
}

/// Expect every variant on ``isoform`` to state the isoform's residues at its range.
///
/// An insertion's range is empty (begin one past end), and so are its reference residues.
void expect_isoform_reference_residues(const chem::AnnotationSet& set,
                                       const UniProtEntry& isoform) {
    const std::string isoform_id = "UniProtKB:" + isoform.GetAccession();
    const std::string& sequence = isoform.GetSequence();
    int checked = 0;
    for (const chem::Annotation& annotation : set.OfKind(chem::KIND_VARIANT)) {
        const chem::VariantAnnotation variant = chem::VariantAnnotation::FromAnnotation(annotation);
        chem::Target range;
        if (!variant.GetReferenceRange(range) || range.reference_id != isoform_id) {
            continue;
        }
        ++checked;
        ASSERT_GE(range.begin, 1) << variant.GetLabel();
        ASSERT_LE(range.end, static_cast<int>(sequence.size())) << variant.GetLabel();
        const std::string expected =
            range.end < range.begin
                ? ""
                : sequence.substr(static_cast<std::size_t>(range.begin) - 1,
                                  static_cast<std::size_t>(range.end - range.begin) + 1);
        EXPECT_EQ(variant.GetReferenceResidues(), expected)
            << variant.GetLabel() << " at " << range.begin << ".." << range.end;
    }
    EXPECT_GT(checked, 0);
}

bool is_partial(const chem::Annotation& annotation) {
    return annotation.HasProperty("partial") && annotation.GetProperty("partial").AsBool();
}

/// A UniProtKB feature of ``type`` from ``begin`` to ``end``, as entry JSON.
nlohmann::json feature_json(const std::string& type, int begin, int end,
                            const std::string& description) {
    return {
        {"type", type},
        {"location",
         {{"start", {{"value", begin}, {"modifier", "EXACT"}}},
          {"end", {{"value", end}, {"modifier", "EXACT"}}}}},
        {"description", description},
    };
}

/// A synthetic canonical entry Q99999 that lists the isoform Q99999-2.
UniProtEntry synthetic_canonical(const std::string& sequence, const nlohmann::json& features) {
    const nlohmann::json document = {
        {"primaryAccession", "Q99999"},
        {"sequence", {{"value", sequence}}},
        {"features", features},
        {"comments",
         {{{"commentType", "ALTERNATIVE PRODUCTS"},
           {"isoforms",
            {{{"isoformIds", {"Q99999-1"}}, {"isoformSequenceStatus", "Displayed"}},
             {{"isoformIds", {"Q99999-2"}}, {"isoformSequenceStatus", "Described"}}}}}}},
    };
    return UniProtEntry::FromJson(document.dump());
}

/// The entry of the synthetic isoform Q99999-2.
UniProtEntry synthetic_isoform(const std::string& sequence) {
    const nlohmann::json document = {
        {"primaryAccession", "Q99999-2"},
        {"sequence", {{"value", sequence}}},
    };
    return UniProtEntry::FromJson(document.dump());
}

/// Annotate a molecule with no chains from a synthetic canonical entry and its isoform.
///
/// Features are converted whether or not a chain aligns, so the carry-over needs no structure.
AnnotationResult annotate_synthetic(const UniProtEntry& canonical, const UniProtEntry& isoform) {
    UniProtAnnotatorOptions options;
    options.annotate_differences = false;
    const OEChem::OEGraphMol mol;
    return UniProtAnnotator(options).Annotate(mol, canonical, isoform);
}

/// A sequence of ``length`` residues that repeats the twenty amino acids in ``period``.
///
/// The twenty letters are distinct, so the sequence shifted by fewer than twenty residues
/// differs from itself at every position: an indel in it has one place only.
std::string repeated_sequence(std::size_t length, const std::string& period) {
    std::string sequence;
    sequence.reserve(length);
    while (sequence.size() < length) {
        sequence += period;
    }
    sequence.resize(length);
    return sequence;
}

constexpr const char* AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY";

} // namespace

TEST(UniProtAnnotator, MproInsideThePolyprotein) {
    const OEChem::OEGraphMol mol = read("6LU7.pdb");
    const AnnotationResult r = UniProtAnnotator().Annotate(mol, entry("P0DTD1"));

    ASSERT_EQ(r.report.aligned.size(), 1U);
    EXPECT_EQ(r.report.aligned[0].chain, "A");
    EXPECT_EQ(r.report.aligned[0].reference_id, "UniProtKB:P0DTD1");
    EXPECT_GE(r.report.aligned[0].identity, 0.9);
    EXPECT_GE(r.report.aligned[0].coverage, 0.5);

    // The N3 inhibitor of chain C has amino-acid residues but does not align.
    const auto& skipped = r.report.skipped_chains;
    const auto inhibitor = std::find_if(skipped.begin(), skipped.end(),
                                        [](const SkippedChain& s) { return s.chain == "C"; });
    ASSERT_NE(inhibitor, skipped.end());
    EXPECT_FALSE(inhibitor->reason.empty());

    const chem::Resolution resolution = chem::resolve(r.set, mol);
    int reactive_sites = 0;
    for (const chem::Annotation& site : r.set.OfKind(chem::KIND_SITE, chem::SITE_CATALYTIC)) {
        if (site.TargetsWithRole(chem::ROLE_REACTIVE_ATOM).empty()) {
            continue;
        }
        ++reactive_sites;
        EXPECT_TRUE(site.GetProperty("reactive_atom_inferred").AsBool());
        const std::vector<chem::AtomPosition> atoms =
            resolution.AtomsFor(site.GetId(), chem::ROLE_REACTIVE_ATOM);
        ASSERT_EQ(atoms.size(), 1U);
        const OEChem::OEAtomBase* atom = mol.GetAtom(OEChem::OEHasAtomIdx(atoms[0].index));
        ASSERT_NE(atom, nullptr);
        const chem::AtomKey key = chem::atom_key_of(*atom);
        EXPECT_EQ(key.residue.chain, "A");
        EXPECT_EQ(key.residue.number, 145);
        EXPECT_EQ(key.residue.name, "CYS");
        EXPECT_EQ(key.atom_name, "SG");
    }
    EXPECT_EQ(reactive_sites, 1);
}

TEST(UniProtAnnotator, FeaturesKeepTheirFullExtent) {
    const UniProtEntry polyprotein = entry("P0DTD1");
    const AnnotationResult r = UniProtAnnotator().Annotate(read("6LU7.pdb"), polyprotein);

    // Mpro is residues 3264..3569 of the polyprotein; the Nsp1 globular domain lies far before.
    const auto& features = polyprotein.GetFeatures();
    const auto domain = std::find_if(features.begin(), features.end(), [](const UniProtFeature& f) {
        return f.type == "Domain" && f.description == "CoV Nsp1 globular";
    });
    ASSERT_NE(domain, features.end());
    ASSERT_LT(domain->end, 3264);
    const std::vector<chem::Annotation> found =
        with_range(r.set, chem::KIND_REGION, "UniProtKB:P0DTD1", domain->begin, domain->end);
    ASSERT_EQ(found.size(), 1U);
    EXPECT_EQ(found[0].GetType(), chem::REGION_DOMAIN);
    EXPECT_EQ(found[0].GetLabel(), "CoV Nsp1 globular");
    EXPECT_FALSE(is_partial(found[0]));
}

TEST(UniProtAnnotator, IsoformTrimsAndSkipsFeatures) {
    UniProtAnnotatorOptions options;
    options.chains = {"A"};
    const AnnotationResult r = UniProtAnnotator(options).Annotate(
        read("mmcif/1ivo.cif.gz"), entry("P00533"), entry("P00533-2"));

    ASSERT_EQ(r.report.aligned.size(), 1U);
    EXPECT_EQ(r.report.aligned[0].chain, "A");
    EXPECT_EQ(r.report.aligned[0].reference_id, "UniProtKB:P00533-2");
    EXPECT_TRUE(r.set.HasReference("UniProtKB:P00533"));
    EXPECT_TRUE(r.set.HasReference("UniProtKB:P00533-2"));
    EXPECT_TRUE(r.set.HasSequenceMap("UniProtKB:P00533-2", "A"));

    // The kinase domain lies past the isoform's 405 residues.
    const SkippedFeature* kinase = find_skipped_feature(r.report, "Domain 712-979");
    ASSERT_NE(kinase, nullptr);
    EXPECT_EQ(kinase->reason, "not present in isoform");
    EXPECT_TRUE(with_range(r.set, chem::KIND_REGION, "UniProtKB:P00533", 712, 979).empty());

    // The isoform's 405 residues pair with canonical 1..405; canonical 406..1210 has no isoform
    // position. The mature chain (25..1210) and the extracellular domain (25..645) cross that
    // end and keep their mapped part, 25..405.
    const std::vector<chem::Annotation> chain =
        with_range(r.set, chem::KIND_REGION, "UniProtKB:P00533-2", 25, 405);
    ASSERT_EQ(chain.size(), 2U);
    for (const chem::Annotation& region : chain) {
        EXPECT_TRUE(is_partial(region)) << region.GetLabel();
    }
    const auto has_type = [&](const std::string& type) {
        return std::any_of(chain.begin(), chain.end(),
                           [&](const chem::Annotation& a) { return a.GetType() == type; });
    };
    EXPECT_TRUE(has_type(chem::REGION_CHAIN));
    EXPECT_TRUE(has_type(chem::REGION_TOPOLOGICAL_DOMAIN));

    // The cytoplasmic domain, 669..1210 of the canonical, lies wholly past the isoform's end.
    const SkippedFeature* cytoplasmic =
        find_skipped_feature(r.report, "Topological domain 669-1210");
    ASSERT_NE(cytoplasmic, nullptr);
    EXPECT_EQ(cytoplasmic->reason, "not present in isoform");

    // The signal peptide maps whole and is not partial.
    const std::vector<chem::Annotation> signal =
        with_range(r.set, chem::KIND_REGION, "UniProtKB:P00533-2", 1, 24);
    ASSERT_EQ(signal.size(), 1U);
    EXPECT_FALSE(is_partial(signal[0]));

    // Features are on the selected reference only.
    for (const chem::Annotation& annotation : r.set.Annotations()) {
        for (const chem::Target& target : annotation.GetTargets()) {
            if (target.form == chem::TargetForm::REFERENCE_RANGE) {
                EXPECT_EQ(target.reference_id, "UniProtKB:P00533-2") << annotation.GetKind();
            }
        }
    }

    // VSP_002887 turns canonical FL at 404..405 into the isoform's LS: it describes the
    // isoform, not a difference from it.
    const SkippedFeature* isoform_sequence = find_skipped_feature(r.report, "VSP_002887");
    ASSERT_NE(isoform_sequence, nullptr);
    EXPECT_EQ(isoform_sequence->reason, "describes an isoform of the canonical sequence");

    // Every variant states the residues the isoform has at its range.
    expect_isoform_reference_residues(r.set, entry("P00533-2"));
}

TEST(UniProtAnnotator, IsoformVariantsNeedTheirResiduesInTheIsoform) {
    // The isoform lacks canonical 40..41 and has W for canonical 100, so canonical 1..39 ->
    // 1..39, 42..164 -> 40..162, and canonical 100 pairs with isoform 98, a mismatch.
    const std::string sequence = entry("P00720").GetSequence();
    ASSERT_EQ(sequence.size(), 164U);
    ASSERT_NE(sequence[99], 'W');
    const std::string isoform =
        sequence.substr(0, 39) + sequence.substr(41, 58) + "W" + sequence.substr(100);
    const auto variant_json = [&](const std::string& type, int begin, int end,
                                  const std::string& original, const std::string& description) {
        nlohmann::json feature = feature_json(type, begin, end, description);
        feature["alternativeSequence"] = {{"alternativeSequences", {"A"}}};
        if (!original.empty()) {
            feature["alternativeSequence"]["originalSequence"] = original;
        }
        return feature;
    };
    const UniProtEntry canonical = synthetic_canonical(
        sequence,
        {variant_json("Natural variant", 20, 20, sequence.substr(19, 1), "Shared"),
         variant_json("Mutagenesis", 30, 30, "", "No original residues"),
         variant_json("Natural variant", 38, 43, sequence.substr(37, 6), "Across the deletion"),
         variant_json("Sequence conflict", 100, 100, sequence.substr(99, 1), "Mismatched"),
         variant_json("Alternative sequence", 40, 41, sequence.substr(39, 2), "In isoform 2")});
    const AnnotationResult r = annotate_synthetic(canonical, synthetic_isoform(isoform));
    const std::string isoform_id = "UniProtKB:Q99999-2";

    ASSERT_EQ(with_range(r.set, chem::KIND_VARIANT, isoform_id, 20, 20).size(), 1U);
    ASSERT_EQ(with_range(r.set, chem::KIND_VARIANT, isoform_id, 30, 30).size(), 1U);
    for (const std::string& name : {"Natural variant 38-43", "Sequence conflict 100-100"}) {
        const SkippedFeature* skipped = find_skipped_feature(r.report, name);
        ASSERT_NE(skipped, nullptr) << name;
        EXPECT_EQ(skipped->reason, "reference residues differ in isoform") << name;
    }
    const SkippedFeature* alternative =
        find_skipped_feature(r.report, "Alternative sequence 40-41");
    ASSERT_NE(alternative, nullptr);
    EXPECT_EQ(alternative->reason, "describes an isoform of the canonical sequence");
    EXPECT_EQ(r.set.OfKind(chem::KIND_VARIANT).size(), 2U);
    expect_isoform_reference_residues(r.set, synthetic_isoform(isoform));
}

TEST(UniProtAnnotator, ConnectionNeedsBothPartnersInTheIsoform) {
    // P00533 with an added disulfide from 300, inside the isoform, to 500, past its end. The
    // residues between the partners are not part of a connection, so it cannot be trimmed.
    nlohmann::json document = nlohmann::json::parse(entry_text("P00533"));
    document["features"].push_back({
        {"type", "Disulfide bond"},
        {"location",
         {{"start", {{"value", 300}, {"modifier", "EXACT"}}},
          {"end", {{"value", 500}, {"modifier", "EXACT"}}}}},
        {"description", ""},
    });
    const UniProtEntry canonical = UniProtEntry::FromJson(document.dump());

    UniProtAnnotatorOptions options;
    options.chains = {"A"};
    options.feature_types = {"Disulfide bond"};
    options.annotate_differences = false;
    const AnnotationResult r =
        UniProtAnnotator(options).Annotate(read("mmcif/1ivo.cif.gz"), canonical, entry("P00533-2"));

    const SkippedFeature* crossing = find_skipped_feature(r.report, "Disulfide bond 300-500");
    ASSERT_NE(crossing, nullptr);
    EXPECT_EQ(crossing->reason, "not present in isoform");
    // A disulfide with both partners inside the isoform is kept.
    EXPECT_EQ(with_range(r.set, chem::KIND_CONNECTION, "UniProtKB:P00533-2", 31, 31).size(), 1U);
}

TEST(UniProtAnnotator, MalformedRangeIsCarriedOnlyWithinTheCanonical) {
    // A hostile or malformed entry can give any int as a position. Only the part of a range
    // inside the canonical sequence can map, so 1..INT_MAX keeps the isoform's 100 residues.
    const std::string sequence = entry("P00720").GetSequence();
    ASSERT_EQ(sequence.size(), 164U);
    const UniProtEntry canonical = synthetic_canonical(
        sequence, {feature_json("Domain", 1, std::numeric_limits<int>::max(), "Unbounded"),
                   feature_json("Domain", 500, 600, "Past the end")});
    const AnnotationResult r =
        annotate_synthetic(canonical, synthetic_isoform(sequence.substr(0, 100)));

    const std::vector<chem::Annotation> unbounded =
        with_range(r.set, chem::KIND_REGION, "UniProtKB:Q99999-2", 1, 100);
    ASSERT_EQ(unbounded.size(), 1U);
    EXPECT_EQ(unbounded[0].GetLabel(), "Unbounded");
    EXPECT_TRUE(is_partial(unbounded[0]));

    const SkippedFeature* past_end = find_skipped_feature(r.report, "Domain 500-600");
    ASSERT_NE(past_end, nullptr);
    EXPECT_EQ(past_end->reason, "not present in isoform");
}

TEST(UniProtAnnotator, IsoformIndelsInsideAFeatureMarkItPartial) {
    // The isoform lacks canonical 40..49 and has eight extra residues after canonical 110, so
    // canonical 1..39 -> 1..39, 50..110 -> 40..100 and 111..164 -> 109..162.
    const std::string sequence = entry("P00720").GetSequence();
    ASSERT_EQ(sequence.size(), 164U);
    const std::string isoform =
        sequence.substr(0, 39) + sequence.substr(49, 61) + "WPHWPHWP" + sequence.substr(110);
    const UniProtEntry canonical =
        synthetic_canonical(sequence, {feature_json("Domain", 20, 70, "Across the deletion"),
                                       feature_json("Domain", 90, 130, "Across the insertion"),
                                       feature_json("Domain", 140, 160, "Without an indel"),
                                       feature_json("Disulfide bond", 30, 60, "")});
    const AnnotationResult r = annotate_synthetic(canonical, synthetic_isoform(isoform));
    const std::string isoform_id = "UniProtKB:Q99999-2";

    // Both ends map, but canonical 40..49 inside the domain has no isoform residue.
    const std::vector<chem::Annotation> deletion =
        with_range(r.set, chem::KIND_REGION, isoform_id, 20, 60);
    ASSERT_EQ(deletion.size(), 1U);
    EXPECT_TRUE(is_partial(deletion[0]));

    // Both ends map, but the isoform residues between them include eight not in the canonical.
    const std::vector<chem::Annotation> insertion =
        with_range(r.set, chem::KIND_REGION, isoform_id, 80, 128);
    ASSERT_EQ(insertion.size(), 1U);
    EXPECT_TRUE(is_partial(insertion[0]));

    const std::vector<chem::Annotation> whole =
        with_range(r.set, chem::KIND_REGION, isoform_id, 138, 158);
    ASSERT_EQ(whole.size(), 1U);
    EXPECT_FALSE(is_partial(whole[0]));

    // A disulfide is its two partners; the residues between them are not part of it.
    const std::vector<chem::Annotation> first =
        with_range(r.set, chem::KIND_CONNECTION, isoform_id, 30, 30);
    const std::vector<chem::Annotation> second =
        with_range(r.set, chem::KIND_CONNECTION, isoform_id, 50, 50);
    ASSERT_EQ(first.size(), 1U);
    ASSERT_EQ(second.size(), 1U);
    EXPECT_EQ(first[0].GetId(), second[0].GetId());
    EXPECT_FALSE(is_partial(first[0]));
}

TEST(UniProtAnnotator, OversizedIsoformAlignmentThrows) {
    // Two 6000-residue sequences with nothing in common at either end must be aligned whole,
    // which takes more cells than the limit allows.
    const std::string forward = AMINO_ACIDS;
    const std::string backward(forward.rbegin(), forward.rend());
    const std::string sequence = repeated_sequence(6000, forward);
    const std::string isoform_sequence = repeated_sequence(6000, backward);
    ASSERT_GT(std::size_t{6001} * 6001, ISOFORM_ALIGNMENT_MAX_CELLS);
    const UniProtEntry canonical = synthetic_canonical(
        sequence, nlohmann::json::array({feature_json("Domain", 100, 200, "Domain")}));
    const UniProtEntry isoform = synthetic_isoform(isoform_sequence);

    try {
        annotate_synthetic(canonical, isoform);
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(),
                     "isoform Q99999-2 differs from Q99999 over 6000 x 6000 residues, "
                     "more than the alignment limit");
    }

    // The caller's set is left as it was.
    chem::AnnotationSet set;
    const OEChem::OEGraphMol mol;
    EXPECT_THROW(UniProtAnnotator().AnnotateInto(mol, canonical, &isoform, set),
                 std::invalid_argument);
    EXPECT_EQ(set.Size(), 0U);
    EXPECT_TRUE(set.References().empty());
}

TEST(UniProtAnnotator, LongIsoformAlignsOnlyWhereItDiffers) {
    // 20000 residues, far over the limit if aligned whole; the isoform replaces canonical
    // 10001..10010 with four residues, so canonical 10011.. maps to isoform 10005..
    const std::string sequence = repeated_sequence(20000, AMINO_ACIDS);
    const std::string isoform = sequence.substr(0, 10000) + "WWWW" + sequence.substr(10010);
    ASSERT_GT(std::size_t{20001} * (isoform.size() + 1), ISOFORM_ALIGNMENT_MAX_CELLS);
    const UniProtEntry canonical =
        synthetic_canonical(sequence, {feature_json("Domain", 100, 200, "Before"),
                                       feature_json("Domain", 9900, 10100, "Across"),
                                       feature_json("Domain", 15000, 15100, "After")});
    const AnnotationResult r = annotate_synthetic(canonical, synthetic_isoform(isoform));
    const std::string isoform_id = "UniProtKB:Q99999-2";

    const std::vector<chem::Annotation> before =
        with_range(r.set, chem::KIND_REGION, isoform_id, 100, 200);
    ASSERT_EQ(before.size(), 1U);
    EXPECT_FALSE(is_partial(before[0]));

    const std::vector<chem::Annotation> across =
        with_range(r.set, chem::KIND_REGION, isoform_id, 9900, 10094);
    ASSERT_EQ(across.size(), 1U);
    EXPECT_TRUE(is_partial(across[0]));

    const std::vector<chem::Annotation> after =
        with_range(r.set, chem::KIND_REGION, isoform_id, 14994, 15094);
    ASSERT_EQ(after.size(), 1U);
    EXPECT_FALSE(is_partial(after[0]));
    EXPECT_TRUE(r.report.skipped_features.empty());
}

TEST(UniProtAnnotator, IsoformDeletionAndTruncationNeedNoAlignment) {
    // Both isoforms share everything but a deleted part with the 20000-residue canonical, so
    // nothing is aligned; aligning either whole would exceed the limit.
    const std::string sequence = repeated_sequence(20000, AMINO_ACIDS);
    ASSERT_GT(std::size_t{20001} * 12001, ISOFORM_ALIGNMENT_MAX_CELLS);
    const UniProtEntry canonical =
        synthetic_canonical(sequence, {feature_json("Domain", 100, 200, "Before"),
                                       feature_json("Domain", 9900, 10100, "Across deletion"),
                                       feature_json("Domain", 10003, 10007, "Deleted"),
                                       feature_json("Domain", 11900, 12100, "Across end"),
                                       feature_json("Domain", 15000, 15100, "After")});
    const std::string isoform_id = "UniProtKB:Q99999-2";

    // Canonical 10001..10010 is deleted, so canonical 10011.. maps to isoform 10001..
    const AnnotationResult deletion = annotate_synthetic(
        canonical, synthetic_isoform(sequence.substr(0, 10000) + sequence.substr(10010)));
    ASSERT_EQ(with_range(deletion.set, chem::KIND_REGION, isoform_id, 100, 200).size(), 1U);
    const std::vector<chem::Annotation> across =
        with_range(deletion.set, chem::KIND_REGION, isoform_id, 9900, 10090);
    ASSERT_EQ(across.size(), 1U);
    EXPECT_TRUE(is_partial(across[0]));
    const SkippedFeature* deleted = find_skipped_feature(deletion.report, "Domain 10003-10007");
    ASSERT_NE(deleted, nullptr);
    EXPECT_EQ(deleted->reason, "not present in isoform");
    const std::vector<chem::Annotation> shifted =
        with_range(deletion.set, chem::KIND_REGION, isoform_id, 11890, 12090);
    ASSERT_EQ(shifted.size(), 1U);
    EXPECT_FALSE(is_partial(shifted[0]));
    EXPECT_EQ(with_range(deletion.set, chem::KIND_REGION, isoform_id, 14990, 15090).size(), 1U);

    // The isoform ends at canonical 12000.
    const AnnotationResult truncation =
        annotate_synthetic(canonical, synthetic_isoform(sequence.substr(0, 12000)));
    const std::vector<chem::Annotation> kept =
        with_range(truncation.set, chem::KIND_REGION, isoform_id, 9900, 10100);
    ASSERT_EQ(kept.size(), 1U);
    EXPECT_FALSE(is_partial(kept[0]));
    const std::vector<chem::Annotation> trimmed =
        with_range(truncation.set, chem::KIND_REGION, isoform_id, 11900, 12000);
    ASSERT_EQ(trimmed.size(), 1U);
    EXPECT_TRUE(is_partial(trimmed[0]));
    const SkippedFeature* past_end = find_skipped_feature(truncation.report, "Domain 15000-15100");
    ASSERT_NE(past_end, nullptr);
    EXPECT_EQ(past_end->reason, "not present in isoform");
}

TEST(UniProtAnnotator, UnlistedIsoformThrows) {
    const OEChem::OEGraphMol mol = read("mmcif/1l63.cif.gz");
    try {
        UniProtAnnotator().Annotate(mol, entry("P00720"), entry("P00533-2"));
        FAIL() << "expected std::invalid_argument";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ(e.what(), "isoform P00533-2 is not listed in P00720");
    }

    chem::AnnotationSet set;
    const UniProtEntry isoform = entry("P00533-2");
    EXPECT_THROW(UniProtAnnotator().AnnotateInto(mol, entry("P00720"), &isoform, set),
                 std::invalid_argument);
    EXPECT_EQ(set.Size(), 0U);
    EXPECT_TRUE(set.References().empty());
}

TEST(UniProtAnnotator, DisplayedIsoformIsTheCanonical) {
    nlohmann::json document = nlohmann::json::parse(entry_text("P00533"));
    document["primaryAccession"] = "P00533-1";
    const UniProtEntry displayed = UniProtEntry::FromJson(document.dump());
    ASSERT_EQ(displayed.GetAccession(), "P00533-1");

    UniProtAnnotatorOptions options;
    options.chains = {"A"};
    const AnnotationResult r =
        UniProtAnnotator(options).Annotate(read("mmcif/1ivo.cif.gz"), entry("P00533"), displayed);

    ASSERT_EQ(r.set.References().size(), 1U);
    EXPECT_EQ(r.set.References()[0].id, "UniProtKB:P00533");
    EXPECT_FALSE(r.set.HasReference("UniProtKB:P00533-1"));
    ASSERT_EQ(r.report.aligned.size(), 1U);
    EXPECT_EQ(r.report.aligned[0].reference_id, "UniProtKB:P00533");
    EXPECT_EQ(find_skipped_feature(r.report, "Domain 712-979"), nullptr);
}

TEST(UniProtAnnotator, EngineeredOriginComesFromTheHeader) {
    // 2RH1 is the beta-2 adrenergic receptor with T4 lysozyme fused into its third loop, so
    // only about a third of chain A aligns to P00720: the coverage threshold is lowered.
    UniProtAnnotatorOptions options;
    options.chains = {"A"};
    options.min_coverage = 0.25;
    const AnnotationResult r =
        UniProtAnnotator(options).Annotate(read("mmcif/2rh1.cif.gz"), entry("P00720"));

    ASSERT_EQ(r.report.aligned.size(), 1U)
        << (r.report.skipped_chains.empty() ? std::string() : r.report.skipped_chains[0].reason);
    expect_substitution(r.set, "UniProtKB:P00720", 54, 1054, chem::ORIGIN_ENGINEERED);
    expect_substitution(r.set, "UniProtKB:P00720", 97, 1097, chem::ORIGIN_ENGINEERED);

    // The entity's first mmCIF source row is human (9606) and a later one T4 phage (10665),
    // P00720's organism, so no substitution is a species difference.
    EXPECT_EQ(count_origin(r.set, chem::ORIGIN_SPECIES_DIFFERENCE), 0);
}

TEST(UniProtAnnotator, ConflictOriginComesFromTheHeader) {
    const AnnotationResult r =
        UniProtAnnotator().Annotate(read("mmcif/1l63.cif.gz"), entry("P00720"));

    ASSERT_EQ(r.report.aligned.size(), 1U);
    expect_substitution(r.set, "UniProtKB:P00720", 54, 54, chem::ORIGIN_CONFLICT);
    expect_substitution(r.set, "UniProtKB:P00720", 97, 97, chem::ORIGIN_CONFLICT);
}

TEST(UniProtAnnotator, SpeciesDifferenceAgainstAnOrtholog) {
    UniProtAnnotatorOptions options;
    options.min_identity = 0.8;
    const AnnotationResult r =
        UniProtAnnotator(options).Annotate(read("mmcif/2rh1.cif.gz"), entry("P18762"));

    ASSERT_FALSE(r.report.aligned.empty());
    EXPECT_EQ(r.report.aligned[0].reference_id, "UniProtKB:P18762");
    EXPECT_GE(count_origin(r.set, chem::ORIGIN_SPECIES_DIFFERENCE), 1);
}

TEST(UniProtAnnotator, SameSpeciesKeepsSubstitutionsUnclassified) {
    // 1L63's source organism is P00720's (T4 phage, 10665): no species difference.
    const AnnotationResult r =
        UniProtAnnotator().Annotate(read("mmcif/1l63.cif.gz"), entry("P00720"));
    EXPECT_GT(count_origin(r.set, chem::ORIGIN_UNCLASSIFIED), 0);
    EXPECT_EQ(count_origin(r.set, chem::ORIGIN_SPECIES_DIFFERENCE), 0);
}

TEST(UniProtAnnotator, OrganismTaxidCanListSeveralIds) {
    // A P0DTD1 whose Mpro starts with Ala instead of Ser, so 6LU7's Ser 1 is a substitution at
    // polyprotein position 3264; the header lists the taxon ids given.
    nlohmann::json document = nlohmann::json::parse(entry_text("P0DTD1"));
    std::string sequence = document["sequence"]["value"].get<std::string>();
    ASSERT_EQ(sequence[3263], 'S');
    sequence[3263] = 'A';
    document["sequence"]["value"] = sequence;
    const UniProtEntry polyprotein = UniProtEntry::FromJson(document.dump());
    ASSERT_EQ(polyprotein.GetTaxonId(), 2697049);

    const auto origin_at_3264 = [&](const std::string& taxids) {
        const OEChem::OEGraphMol mol = read_6lu7_with_source({
            "SOURCE    MOL_ID: 1;",
            "SOURCE   2 ORGANISM_TAXID: " + taxids + ";",
            "SOURCE   3 MOL_ID: 2;",
            "SOURCE   4 SYNTHETIC: YES;",
            "SOURCE   5 ORGANISM_TAXID: 32630",
        });
        const AnnotationResult r = UniProtAnnotator().Annotate(mol, polyprotein);
        const std::vector<chem::VariantAnnotation> found =
            substitutions_at(r.set, "UniProtKB:P0DTD1", 3264);
        return found.size() == 1 ? found[0].GetOrigin() : std::string("none");
    };
    EXPECT_EQ(origin_at_3264("9606, 2697049"), chem::ORIGIN_UNCLASSIFIED);
    EXPECT_EQ(origin_at_3264("9606 2697049"), chem::ORIGIN_UNCLASSIFIED);
    EXPECT_EQ(origin_at_3264("9606, 10665"), chem::ORIGIN_SPECIES_DIFFERENCE);
    // No id parses: the organism is unknown.
    EXPECT_EQ(origin_at_3264("unknown"), chem::ORIGIN_UNCLASSIFIED);
}

TEST(UniProtAnnotator, FeatureTypeFilter) {
    UniProtAnnotatorOptions options;
    options.feature_types = {"Active site"};
    const AnnotationResult r =
        UniProtAnnotator(options).Annotate(read("6LU7.pdb"), entry("P0DTD1"));

    EXPECT_TRUE(r.set.OfKind(chem::KIND_REGION).empty());
    EXPECT_TRUE(r.set.OfKind(chem::KIND_CONNECTION).empty());
    EXPECT_TRUE(r.set.OfKind(chem::KIND_SITE, chem::SITE_BINDING).empty());
    EXPECT_FALSE(r.set.OfKind(chem::KIND_SITE, chem::SITE_CATALYTIC).empty());
}

TEST(UniProtAnnotator, ProvenanceIsComplete) {
    const UniProtEntry polyprotein = entry("P0DTD1");
    const AnnotationResult r = UniProtAnnotator().Annotate(read("6LU7.pdb"), polyprotein);

    const std::string created_by = "vallis-bio " + version_text() + " UniProtAnnotator";
    const std::string source_version = "entry " + std::to_string(polyprotein.GetEntryVersion());
    ASSERT_GT(r.set.Size(), 0U);
    bool any_evidence = false;
    bool any_pubmed = false;
    bool any_difference = false;
    for (const chem::Annotation& annotation : r.set.Annotations()) {
        const chem::Provenance& provenance = annotation.GetProvenance();
        EXPECT_EQ(provenance.source, "UniProtKB");
        EXPECT_EQ(provenance.source_version, source_version);
        EXPECT_EQ(provenance.record_id, "P0DTD1");
        EXPECT_EQ(provenance.created_by, created_by);
        for (const std::string& code : provenance.evidence) {
            EXPECT_EQ(code.rfind("ECO:", 0), 0U) << code;
            any_evidence = true;
        }
        for (const chem::Reference& reference : provenance.references) {
            EXPECT_EQ(reference.database, "PubMed");
            EXPECT_FALSE(reference.id.empty());
            EXPECT_TRUE(reference.url.empty());
            any_pubmed = true;
        }
        any_difference = any_difference || annotation.GetKind() == chem::KIND_SEGMENT;
    }
    EXPECT_TRUE(any_evidence);
    EXPECT_TRUE(any_pubmed);
    EXPECT_TRUE(any_difference);

    const chem::ReferenceSequence reference = r.set.GetReference("UniProtKB:P0DTD1");
    EXPECT_EQ(reference.sequence, polyprotein.GetSequence());
    EXPECT_EQ(reference.taxon_id, polyprotein.GetTaxonId());
    EXPECT_EQ(reference.provenance.created_by, created_by);
}

TEST(UniProtAnnotator, AnnotateIntoChangesTheCallersSet) {
    const OEChem::OEGraphMol mol = read("6LU7.pdb");
    chem::AnnotationSet s;
    const std::vector<std::string> header_ids = chem::annotate_from_header(mol, s);
    const std::size_t n = s.Size();
    ASSERT_GT(n, 0U);
    ASSERT_EQ(header_ids.size(), n);

    const UniProtAnnotationReport report =
        UniProtAnnotator().AnnotateInto(mol, entry("P0DTD1"), nullptr, s);

    EXPECT_GT(s.Size(), n);
    for (const std::string& id : header_ids) {
        EXPECT_TRUE(s.Contains(id)) << id;
    }
    EXPECT_FALSE(report.aligned.empty());
    EXPECT_TRUE(s.HasReference("UniProtKB:P0DTD1"));
}

TEST(UniProtAnnotator, DesignUnitProteinComponent) {
    OEChem::OEGraphMol mol = read("6LU7.pdb");
    OEChem::OEGraphMol ligand;
    OEChem::OEGraphMol protein;
    OEChem::OEGraphMol water;
    OEChem::OEGraphMol other;
    ASSERT_TRUE(OEBio::OESplitMolComplex(ligand, protein, water, other, mol));
    const OEBio::OEDesignUnit du(protein, ligand);

    const AnnotationResult r = UniProtAnnotator().Annotate(du, entry("P0DTD1"));

    ASSERT_FALSE(r.report.aligned.empty());
    EXPECT_EQ(r.report.aligned[0].chain, "A");
    const std::vector<chem::SequenceMap> maps = r.set.SequenceMaps();
    ASSERT_FALSE(maps.empty());
    for (const chem::SequenceMap& map : maps) {
        EXPECT_EQ(map.GetComponent(), "protein");
    }

    chem::AnnotationSet s;
    const UniProtAnnotationReport report =
        UniProtAnnotator().AnnotateInto(du, entry("P0DTD1"), nullptr, s);
    EXPECT_FALSE(report.aligned.empty());
    EXPECT_TRUE(s.HasSequenceMap("UniProtKB:P0DTD1", "A", "protein"));
}

} // namespace vallis::bio::annotation::test
