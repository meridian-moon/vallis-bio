#include <gtest/gtest.h>

#include "feature_mapping.h"

#include "vallis/bio/annotation.h"

#include <string>
#include <utility>
#include <vector>

namespace vallis::bio::annotation::test {

namespace {

namespace chem = vallis::chem::annotation;

constexpr const char* REFERENCE_ID = "UniProtKB:P00533";

UniProtFeature make_feature(std::string type, std::string description, int begin, int end) {
    UniProtFeature feature;
    feature.type = std::move(type);
    feature.description = std::move(description);
    feature.begin = begin;
    feature.end = end;
    return feature;
}

/// Convert a feature whose carried positions equal its own.
FeatureConversion convert(const UniProtFeature& feature, const std::string& reference_sequence = "",
                          bool infer_reactive_atoms = true) {
    return convert_feature(feature, REFERENCE_ID, feature.begin, feature.end, reference_sequence,
                           infer_reactive_atoms);
}

/// Every converted annotation must pass the kind registry's validation.
void expect_valid(const FeatureConversion& conversion) {
    ASSERT_TRUE(conversion.converted) << "reason: " << conversion.reason;
    EXPECT_TRUE(conversion.reason.empty());
    EXPECT_NO_THROW(chem::KindRegistry::Instance().Validate(conversion.annotation));
}

void expect_reference_range(const chem::Target& target, int begin, int end,
                            const std::string& role = chem::ROLE_SUBJECT,
                            const std::string& atom_name = "") {
    EXPECT_EQ(target.form, chem::TargetForm::REFERENCE_RANGE);
    EXPECT_EQ(target.role, role);
    EXPECT_EQ(target.reference_id, REFERENCE_ID);
    EXPECT_EQ(target.begin, begin);
    EXPECT_EQ(target.end, end);
    EXPECT_EQ(target.atom_name, atom_name);
}

/// A reference of 30 residues with a Cys at 3 and a His at 5.
constexpr const char* REFERENCE_SEQUENCE = "MKCAHSTYKLLLGGGAAAVEAKSRWWWWWW";

} // namespace

TEST(FeatureMapping, DomainBecomesARegion) {
    const FeatureConversion conversion =
        convert(make_feature("Domain", "Protein kinase", 712, 979));
    expect_valid(conversion);
    const chem::Annotation& annotation = conversion.annotation;
    EXPECT_EQ(annotation.GetKind(), chem::KIND_REGION);
    EXPECT_EQ(annotation.GetType(), "domain");
    EXPECT_EQ(annotation.GetLabel(), "Protein kinase");
    ASSERT_EQ(annotation.GetTargets().size(), 1U);
    expect_reference_range(annotation.GetTargets()[0], 712, 979);
    EXPECT_FALSE(annotation.HasProperty("location_uncertain"));
    EXPECT_NO_THROW(chem::RegionAnnotation::FromAnnotation(annotation));
}

TEST(FeatureMapping, DisorderedRegion) {
    const FeatureConversion disordered = convert(make_feature("Region", "Disordered", 1, 24));
    expect_valid(disordered);
    EXPECT_EQ(disordered.annotation.GetKind(), chem::KIND_REGION);
    EXPECT_EQ(chem::RegionAnnotation::FromAnnotation(disordered.annotation).GetRegionType(),
              "disordered");
    EXPECT_EQ(disordered.annotation.GetLabel(), "Disordered");

    const FeatureConversion other =
        convert(make_feature("Region", "Important for dimerization", 5, 9));
    expect_valid(other);
    EXPECT_EQ(other.annotation.GetType(), "region");
}

TEST(FeatureMapping, NucleophileCysteineGetsSG) {
    const FeatureConversion conversion =
        convert(make_feature("Active site", "Nucleophile", 3, 3), REFERENCE_SEQUENCE);
    expect_valid(conversion);
    const chem::SiteAnnotation site = chem::SiteAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(site.GetKind(), chem::KIND_SITE);
    EXPECT_EQ(site.GetSiteType(), "catalytic");
    EXPECT_EQ(site.GetMechanism(), "Nucleophile");
    const std::vector<chem::Target> subjects = site.TargetsWithRole(chem::ROLE_SUBJECT);
    ASSERT_EQ(subjects.size(), 1U);
    expect_reference_range(subjects[0], 3, 3);
    const std::vector<chem::Target> reactive = site.ReactiveAtoms();
    ASSERT_EQ(reactive.size(), 1U);
    expect_reference_range(reactive[0], 3, 3, chem::ROLE_REACTIVE_ATOM, "SG");
    ASSERT_TRUE(site.HasProperty("reactive_atom_inferred"));
    EXPECT_TRUE(site.GetProperty("reactive_atom_inferred").AsBool());
}

TEST(FeatureMapping, InferenceCanBeTurnedOff) {
    const FeatureConversion conversion =
        convert(make_feature("Active site", "Nucleophile", 3, 3), REFERENCE_SEQUENCE, false);
    expect_valid(conversion);
    const chem::SiteAnnotation site = chem::SiteAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(site.GetMechanism(), "Nucleophile");
    EXPECT_TRUE(site.ReactiveAtoms().empty());
    EXPECT_FALSE(site.HasProperty("reactive_atom_inferred"));
}

TEST(FeatureMapping, ProtonDonorGetsNoReactiveAtom) {
    // Position 5 of the reference is His.
    const FeatureConversion conversion =
        convert(make_feature("Active site", "Proton donor", 5, 5), REFERENCE_SEQUENCE);
    expect_valid(conversion);
    const chem::SiteAnnotation site = chem::SiteAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(site.GetSiteType(), "catalytic");
    EXPECT_EQ(site.GetMechanism(), "Proton donor");
    EXPECT_TRUE(site.ReactiveAtoms().empty());
    EXPECT_FALSE(site.HasProperty("reactive_atom_inferred"));
}

TEST(FeatureMapping, DisulfideNamesBothSulfurs) {
    const FeatureConversion conversion = convert(make_feature("Disulfide bond", "", 10, 25));
    expect_valid(conversion);
    const chem::ConnectionAnnotation connection =
        chem::ConnectionAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(connection.GetConnectionType(), "disulfide");
    ASSERT_EQ(connection.GetTargets().size(), 2U);
    expect_reference_range(connection.GetTargets()[0], 10, 10, chem::ROLE_SUBJECT, "SG");
    expect_reference_range(connection.GetTargets()[1], 25, 25, chem::ROLE_SUBJECT, "SG");
}

TEST(FeatureMapping, CrossLinkHasNoAtomNames) {
    const FeatureConversion conversion = convert(make_feature(
        "Cross-link", "Glycyl lysine isopeptide (Lys-Gly) (interchain with G-Cter in ubiquitin)", 9,
        16));
    expect_valid(conversion);
    const chem::ConnectionAnnotation connection =
        chem::ConnectionAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(connection.GetConnectionType(), "cross_link");
    EXPECT_EQ(connection.GetLabel(),
              "Glycyl lysine isopeptide (Lys-Gly) (interchain with G-Cter in ubiquitin)");
    ASSERT_EQ(connection.GetTargets().size(), 2U);
    expect_reference_range(connection.GetTargets()[0], 9, 9);
    expect_reference_range(connection.GetTargets()[1], 16, 16);
}

TEST(FeatureMapping, AlternativeSequenceDeletion) {
    UniProtFeature feature = make_feature("Alternative sequence", "In isoform 2.", 19, 24);
    feature.original_sequence = "VEAKSR";
    const FeatureConversion conversion = convert(feature, REFERENCE_SEQUENCE);
    expect_valid(conversion);
    const chem::VariantAnnotation variant =
        chem::VariantAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(variant.GetVariantType(), "deletion");
    EXPECT_EQ(variant.GetOrigin(), "isoform");
    EXPECT_EQ(variant.GetReferenceResidues(), "VEAKSR");
    EXPECT_EQ(variant.GetObservedResidues(), "");
    chem::Target range;
    ASSERT_TRUE(variant.GetReferenceRange(range));
    expect_reference_range(range, 19, 24);
}

TEST(FeatureMapping, VariantResiduesComeFromTheReferenceWhenNotGiven) {
    // Position 3 of the reference is Cys; the feature names only the replacement.
    UniProtFeature feature = make_feature("Mutagenesis", "Loss of activity.", 3, 3);
    feature.alternative_sequences = {"A"};
    const FeatureConversion conversion = convert(feature, REFERENCE_SEQUENCE);
    expect_valid(conversion);
    const chem::VariantAnnotation variant =
        chem::VariantAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(variant.GetVariantType(), "substitution");
    EXPECT_EQ(variant.GetOrigin(), "mutagenesis");
    EXPECT_EQ(variant.GetReferenceResidues(), "C");
    EXPECT_EQ(variant.GetObservedResidues(), "A");
}

TEST(FeatureMapping, VariantWithUnknownReferenceResiduesIsNotConverted) {
    // The feature names no original residues and its range lies past the reference's 30, so
    // the residues it replaces are unknown.
    UniProtFeature replaced = make_feature("Natural variant", "In a patient.", 40, 41);
    replaced.alternative_sequences = {"A"};
    const FeatureConversion past_end = convert(replaced, REFERENCE_SEQUENCE);
    EXPECT_FALSE(past_end.converted);
    EXPECT_EQ(past_end.reason, "reference residues unknown");

    // A deletion with no reference sequence at all.
    const FeatureConversion no_reference =
        convert(make_feature("Mutagenesis", "Loss of activity.", 3, 4));
    EXPECT_FALSE(no_reference.converted);
    EXPECT_EQ(no_reference.reason, "reference residues unknown");
}

TEST(FeatureMapping, VariantTypeFollowsResidueCounts) {
    struct Case {
        std::string original;
        std::vector<std::string> alternatives;
        int begin;
        int end;
        std::string expected_type;
        std::string expected_observed;
    };
    const std::vector<Case> cases = {
        {"A", {"V"}, 16, 16, "substitution", "V"},
        {"A", {}, 16, 16, "deletion", ""},
        {"AA", {"G"}, 16, 17, "delins", "G"},
        {"AA", {"GV"}, 16, 17, "delins", "GV"},
        {"A", {"VW"}, 16, 16, "delins", "VW"},
        // Only the first alternative is kept.
        {"A", {"V", "L"}, 16, 16, "substitution", "V"},
    };
    for (const Case& c : cases) {
        SCOPED_TRACE(c.original + " -> " + c.expected_observed);
        UniProtFeature feature = make_feature("Natural variant", "In a patient.", c.begin, c.end);
        feature.original_sequence = c.original;
        feature.alternative_sequences = c.alternatives;
        const FeatureConversion conversion = convert(feature, REFERENCE_SEQUENCE);
        expect_valid(conversion);
        const chem::VariantAnnotation variant =
            chem::VariantAnnotation::FromAnnotation(conversion.annotation);
        EXPECT_EQ(variant.GetVariantType(), c.expected_type);
        EXPECT_EQ(variant.GetOrigin(), "natural");
        EXPECT_EQ(variant.GetReferenceResidues(), c.original);
        EXPECT_EQ(variant.GetObservedResidues(), c.expected_observed);
    }
}

TEST(FeatureMapping, UnknownTypeIsKept) {
    const FeatureConversion conversion =
        convert(make_feature("Non-terminal residue", "Partial sequence", 1, 1));
    expect_valid(conversion);
    const chem::Annotation& annotation = conversion.annotation;
    EXPECT_EQ(annotation.GetKind(), "uniprot_feature");
    EXPECT_EQ(annotation.GetType(), "Non-terminal residue");
    EXPECT_EQ(annotation.GetProperty("begin").AsInt(), 1);
    EXPECT_EQ(annotation.GetProperty("end").AsInt(), 1);
    EXPECT_EQ(annotation.GetProperty("description").AsString(), "Partial sequence");
    ASSERT_EQ(annotation.GetTargets().size(), 1U);
    expect_reference_range(annotation.GetTargets()[0], 1, 1);
}

TEST(FeatureMapping, UncertainAndUnknownLocations) {
    UniProtFeature outside = make_feature("Chain", "Epidermal growth factor receptor", 25, 1210);
    outside.begin_modifier = "OUTSIDE";
    const FeatureConversion uncertain = convert(outside);
    expect_valid(uncertain);
    ASSERT_TRUE(uncertain.annotation.HasProperty("location_uncertain"));
    EXPECT_TRUE(uncertain.annotation.GetProperty("location_uncertain").AsBool());

    UniProtFeature unsure_end = make_feature("Domain", "Kinase", 25, 300);
    unsure_end.end_modifier = "UNSURE";
    const FeatureConversion uncertain_end = convert(unsure_end);
    expect_valid(uncertain_end);
    EXPECT_TRUE(uncertain_end.annotation.GetProperty("location_uncertain").AsBool());

    UniProtFeature unknown = make_feature("Chain", "Mature protein", 0, 1210);
    unknown.begin_modifier = "UNKNOWN";
    const FeatureConversion not_converted = convert(unknown);
    EXPECT_FALSE(not_converted.converted);
    EXPECT_EQ(not_converted.reason, "unknown position");

    UniProtFeature unknown_end = make_feature("Chain", "Mature protein", 25, 0);
    unknown_end.end_modifier = "UNKNOWN";
    const FeatureConversion end_not_converted = convert(unknown_end);
    EXPECT_FALSE(end_not_converted.converted);
    EXPECT_EQ(end_not_converted.reason, "unknown position");

    // A position the caller could not carry to the reference arrives as 0 too.
    const FeatureConversion not_carried =
        convert_feature(make_feature("Domain", "Kinase", 25, 300), REFERENCE_ID, 0, 280, "", true);
    EXPECT_FALSE(not_carried.converted);
    EXPECT_EQ(not_carried.reason, "unknown position");
}

TEST(FeatureMapping, CarriedPositionsAreUsed) {
    const FeatureConversion conversion =
        convert_feature(make_feature("Domain", "Kinase", 25, 300), REFERENCE_ID, 20, 295, "", true);
    expect_valid(conversion);
    ASSERT_EQ(conversion.annotation.GetTargets().size(), 1U);
    expect_reference_range(conversion.annotation.GetTargets()[0], 20, 295);
}

TEST(FeatureMapping, BindingSiteLigand) {
    UniProtFeature feature = make_feature("Binding site", "", 30, 30);
    feature.ligand_name = "Zn(2+)";
    feature.ligand_id = "ChEBI:CHEBI:29105";
    const FeatureConversion conversion = convert(feature);
    expect_valid(conversion);
    const chem::SiteAnnotation site = chem::SiteAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(site.GetSiteType(), "binding");
    EXPECT_EQ(site.GetLigandName(), "Zn(2+)");
    EXPECT_EQ(site.GetLigandId(), "ChEBI:CHEBI:29105");
    ASSERT_EQ(site.GetTargets().size(), 1U);
    expect_reference_range(site.GetTargets()[0], 30, 30);
}

TEST(FeatureMapping, MechanismComesFromTheDescription) {
    const std::vector<std::pair<std::string, std::string>> cases = {
        // UniProtKB uses "Proton donor/acceptor" as a mechanism of its own, so it is matched
        // before "Proton donor".
        {"Proton donor/acceptor", "Proton donor/acceptor"},
        {"Proton donor; for X", "Proton donor"},
        {"Nucleophile/proton donor", "Nucleophile"},
        {"Nucleophile", "Nucleophile"},
        {"Nucleophile; for 3C-like proteinase activity", "Nucleophile"},
        {"Proton donor", "Proton donor"},
        {"Proton acceptor", "Proton acceptor"},
        {"Proton acceptor; for protease activity", "Proton acceptor"},
        {"Charge relay system", "Charge relay system"},
        {"Charge relay system; for serine protease activity", "Charge relay system"},
        {"Schiff-base intermediate with substrate", "Schiff-base intermediate with substrate"},
    };
    for (const auto& [description, mechanism] : cases) {
        SCOPED_TRACE(description);
        const FeatureConversion conversion =
            convert(make_feature("Active site", description, 5, 5), REFERENCE_SEQUENCE);
        expect_valid(conversion);
        EXPECT_EQ(chem::SiteAnnotation::FromAnnotation(conversion.annotation).GetMechanism(),
                  mechanism);
    }
}

TEST(FeatureMapping, NucleophilePrefixGetsAReactiveAtom) {
    const FeatureConversion conversion =
        convert(make_feature("Active site", "Nucleophile/proton donor", 3, 3), REFERENCE_SEQUENCE);
    expect_valid(conversion);
    const chem::SiteAnnotation site = chem::SiteAnnotation::FromAnnotation(conversion.annotation);
    EXPECT_EQ(site.GetMechanism(), "Nucleophile");
    const std::vector<chem::Target> reactive = site.ReactiveAtoms();
    ASSERT_EQ(reactive.size(), 1U);
    expect_reference_range(reactive[0], 3, 3, chem::ROLE_REACTIVE_ATOM, "SG");
    ASSERT_TRUE(site.HasProperty("reactive_atom_inferred"));
    EXPECT_TRUE(site.GetProperty("reactive_atom_inferred").AsBool());
}

TEST(FeatureMapping, ReactiveAtomFollowsTheResidue) {
    // Positions in REFERENCE_SEQUENCE: 3 C, 5 H, 6 S, 7 T, 8 Y, 9 K, 10 L.
    const std::vector<std::pair<int, std::string>> cases = {
        {3, "SG"}, {6, "OG"}, {7, "OG1"}, {8, "OH"}, {9, "NZ"}, {5, ""}, {10, ""},
    };
    for (const auto& [position, atom_name] : cases) {
        SCOPED_TRACE(position);
        const FeatureConversion conversion = convert(
            make_feature("Active site", "Nucleophile", position, position), REFERENCE_SEQUENCE);
        expect_valid(conversion);
        const chem::SiteAnnotation site =
            chem::SiteAnnotation::FromAnnotation(conversion.annotation);
        const std::vector<chem::Target> reactive = site.ReactiveAtoms();
        if (atom_name.empty()) {
            EXPECT_TRUE(reactive.empty());
            EXPECT_FALSE(site.HasProperty("reactive_atom_inferred"));
        } else {
            ASSERT_EQ(reactive.size(), 1U);
            expect_reference_range(reactive[0], position, position, chem::ROLE_REACTIVE_ATOM,
                                   atom_name);
            EXPECT_TRUE(site.GetProperty("reactive_atom_inferred").AsBool());
        }
    }
}

TEST(FeatureMapping, NoReactiveAtomOutsideTheReference) {
    const FeatureConversion conversion =
        convert(make_feature("Active site", "Nucleophile", 40, 40), REFERENCE_SEQUENCE);
    expect_valid(conversion);
    EXPECT_TRUE(
        chem::SiteAnnotation::FromAnnotation(conversion.annotation).ReactiveAtoms().empty());
}

// One row per UniProtKB type of the spec's feature-mapping table.
TEST(FeatureMapping, EveryTypeOfTheTable) {
    struct Row {
        std::string uniprot_type;
        std::string description;
        std::string expected_kind;
        std::string expected_type;
    };
    const std::vector<Row> rows = {
        {"Domain", "Protein kinase", "region", "domain"},
        {"Repeat", "ANK 1", "region", "repeat"},
        {"Zinc finger", "C2H2-type", "region", "zinc_finger"},
        {"Motif", "Nuclear localization signal", "region", "motif"},
        {"Region", "Disordered", "region", "disordered"},
        {"Region", "Interaction with GRB2", "region", "region"},
        {"Coiled coil", "", "region", "coiled_coil"},
        {"Compositional bias", "Basic and acidic residues", "region", "compositional_bias"},
        {"Transmembrane", "Helical", "region", "transmembrane"},
        {"Intramembrane", "Helical", "region", "intramembrane"},
        {"Topological domain", "Extracellular", "region", "topological_domain"},
        {"Signal", "", "region", "signal_peptide"},
        {"Transit peptide", "Mitochondrion", "region", "transit_peptide"},
        {"Propeptide", "Removed in mature form", "region", "propeptide"},
        {"Chain", "Epidermal growth factor receptor", "region", "chain"},
        {"Peptide", "Angiotensin-2", "region", "peptide"},
        {"Helix", "", "region", "helix"},
        {"Beta strand", "", "region", "strand"},
        {"Turn", "", "region", "turn"},
        {"Active site", "Proton acceptor", "site", "catalytic"},
        {"Binding site", "", "site", "binding"},
        {"Site", "Cleavage; by caspase-3", "site", "site"},
        {"Modified residue", "Phosphotyrosine", "site", "modified_residue"},
        {"Lipidation", "S-palmitoyl cysteine", "site", "lipidation"},
        {"Glycosylation", "N-linked (GlcNAc...) asparagine", "site", "glycosylation"},
        {"Disulfide bond", "", "connection", "disulfide"},
        {"Cross-link", "Glycyl lysine isopeptide", "connection", "cross_link"},
        {"Natural variant", "In a patient", "variant", "substitution"},
        {"Mutagenesis", "Loss of activity", "variant", "substitution"},
        {"Sequence conflict", "In Ref. 2", "variant", "substitution"},
        {"Alternative sequence", "In isoform 2", "variant", "substitution"},
        {"Non-terminal residue", "", "uniprot_feature", "Non-terminal residue"},
        {"Non-standard residue", "Selenocysteine", "uniprot_feature", "Non-standard residue"},
    };
    const std::vector<std::pair<std::string, std::string>> origins = {
        {"Natural variant", "natural"},
        {"Mutagenesis", "mutagenesis"},
        {"Sequence conflict", "conflict"},
        {"Alternative sequence", "isoform"},
    };
    for (const Row& row : rows) {
        SCOPED_TRACE(row.uniprot_type + " / " + row.description);
        const bool is_connection = row.expected_kind == "connection";
        UniProtFeature feature =
            make_feature(row.uniprot_type, row.description, 9, is_connection ? 16 : 9);
        feature.original_sequence = "K";
        feature.alternative_sequences = {"R"};
        const FeatureConversion conversion = convert(feature, REFERENCE_SEQUENCE);
        expect_valid(conversion);
        const chem::Annotation& annotation = conversion.annotation;
        EXPECT_EQ(annotation.GetKind(), row.expected_kind);
        EXPECT_EQ(annotation.GetType(), row.expected_type);
        if (row.expected_kind == "variant") {
            std::string expected_origin;
            for (const auto& [type, origin] : origins) {
                if (type == row.uniprot_type) {
                    expected_origin = origin;
                }
            }
            EXPECT_EQ(chem::VariantAnnotation::FromAnnotation(annotation).GetOrigin(),
                      expected_origin);
        } else if (row.expected_kind == "uniprot_feature") {
            EXPECT_EQ(annotation.GetProperty("description").AsString(), row.description);
        } else {
            EXPECT_EQ(annotation.GetLabel(), row.description);
        }
    }
}

TEST(FeatureMapping, InvalidResultIsNotConverted) {
    // A deletion's reference residues must cover its range; three residues cannot cover two.
    UniProtFeature feature = make_feature("Alternative sequence", "In isoform 3.", 19, 20);
    feature.original_sequence = "VEA";
    const FeatureConversion conversion = convert(feature, REFERENCE_SEQUENCE);
    EXPECT_FALSE(conversion.converted);
    EXPECT_NE(conversion.reason.find("deletion"), std::string::npos) << conversion.reason;

    // A range that ends before it begins cannot be a reference-range target.
    const FeatureConversion reversed = convert(make_feature("Domain", "Kinase", 20, 10));
    EXPECT_FALSE(reversed.converted);
    EXPECT_FALSE(reversed.reason.empty());
}

} // namespace vallis::bio::annotation::test
