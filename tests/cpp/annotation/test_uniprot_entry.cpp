#include <gtest/gtest.h>

#include "vallis/bio/annotation.h"

#include <oeplatform.h>

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

namespace vallis::bio::annotation::test {

namespace {

// The fixtures are UniProtKB release 2026_04 (entryAudit lastAnnotationUpdateDate 2026-11-04);
// the sequence lengths and feature counts below are facts of that release.
std::string data_path(const std::string& relative) {
    return std::string(VALLIS_BIO_ANNOTATION_TEST_DATA_DIR) + "/" + relative;
}

const UniProtFeature* find_feature(const UniProtEntry& entry, const std::string& type,
                                   const std::string& description) {
    const auto& features = entry.GetFeatures();
    const auto found = std::find_if(features.begin(), features.end(), [&](const auto& feature) {
        return feature.type == type && feature.description == description;
    });
    return found == features.end() ? nullptr : &*found;
}

bool has_feature(const UniProtEntry& entry, const std::string& type,
                 const std::string& description) {
    return find_feature(entry, type, description) != nullptr;
}

const UniProtFeature* find_feature_id(const UniProtEntry& entry, const std::string& feature_id) {
    const auto& features = entry.GetFeatures();
    const auto found = std::find_if(features.begin(), features.end(), [&](const auto& feature) {
        return feature.feature_id == feature_id;
    });
    return found == features.end() ? nullptr : &*found;
}

void expect_error(const std::string& text, const std::string& message_start) {
    try {
        UniProtEntry::FromJson(text);
        ADD_FAILURE() << "no error for " << text;
    } catch (const std::invalid_argument& e) {
        EXPECT_EQ(std::string(e.what()).rfind(message_start, 0), 0U)
            << "message: " << e.what() << "\nexpected to start with: " << message_start;
    }
}

void write_file(const std::string& path, const std::string& bytes) {
    std::ofstream out(path, std::ios::binary);
    out << bytes;
}

void expect_too_large(const std::string& path, std::size_t max_bytes) {
    try {
        UniProtEntry::FromFile(path, max_bytes);
        ADD_FAILURE() << "no error for " << path;
    } catch (const std::runtime_error& error) {
        EXPECT_EQ(std::string(error.what()),
                  path + ": entry exceeds " + std::to_string(max_bytes) + " bytes");
    }
}

} // namespace

TEST(UniProtEntry, ParsesTheCanonicalEntry) {
    const UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P00533.json.gz"));
    EXPECT_EQ(e.GetAccession(), "P00533");
    EXPECT_EQ(e.GetEntryName(), "EGFR_HUMAN");
    EXPECT_EQ(e.GetEntryVersion(), 302);
    EXPECT_EQ(e.GetSequenceVersion(), 2);
    EXPECT_EQ(e.GetProteinName(), "Epidermal growth factor receptor");
    ASSERT_FALSE(e.GetGeneNames().empty());
    EXPECT_EQ(e.GetGeneNames().front(), "EGFR");
    EXPECT_EQ(e.GetOrganism(), "Homo sapiens");
    EXPECT_EQ(e.GetTaxonId(), 9606);
    EXPECT_EQ(e.GetSequence().size(), 1210U);
    EXPECT_EQ(e.GetSequence().substr(0, 10), "MRPSGTAGAA");
    EXPECT_EQ(e.GetFeatures().size(), 314U);
    EXPECT_TRUE(e.ListsIsoform("P00533-2"));
    EXPECT_FALSE(e.ListsIsoform("P00533-9"));
    EXPECT_EQ(e.DisplayedIsoform(), "P00533-1");
    ASSERT_EQ(e.GetIsoforms().size(), 4U);
    EXPECT_TRUE(e.GetIsoforms()[0].displayed);
    EXPECT_FALSE(e.GetIsoforms()[1].displayed);
    EXPECT_FALSE(e.GetIsoforms()[1].names.empty());
    EXPECT_TRUE(has_feature(e, "Domain", "Protein kinase"));
    const UniProtFeature* kinase = find_feature(e, "Domain", "Protein kinase");
    ASSERT_NE(kinase, nullptr);
    EXPECT_EQ(kinase->begin, 712);
    EXPECT_EQ(kinase->end, 979);
    EXPECT_EQ(kinase->begin_modifier, "EXACT");
    EXPECT_EQ(kinase->end_modifier, "EXACT");
}

TEST(UniProtEntry, IsoformEntryHasItsOwnSequenceAndNoFeatures) {
    const UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P00533-2.json.gz"));
    EXPECT_EQ(e.GetAccession(), "P00533-2");
    EXPECT_EQ(e.GetSequence().size(), 405U);
    EXPECT_TRUE(e.GetFeatures().empty());
}

TEST(UniProtEntry, ActiveSitesDisulfidesAndBindingSiteLigands) {
    const UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P0DTD1.json.gz"));
    EXPECT_EQ(e.GetAccession(), "P0DTD1");
    EXPECT_EQ(e.GetSequence().size(), 7096U);
    EXPECT_EQ(e.DisplayedIsoform(), "P0DTD1-1");

    const UniProtFeature* active =
        find_feature(e, "Active site", "For ADP-ribosylhydrolase activity");
    ASSERT_NE(active, nullptr);
    EXPECT_EQ(active->begin, 1062);
    EXPECT_EQ(active->end, 1062);
    ASSERT_EQ(active->evidences.size(), 1U);
    EXPECT_EQ(active->evidences[0].code, "ECO:0000305");
    EXPECT_EQ(active->evidences[0].source, "PubMed");
    EXPECT_EQ(active->evidences[0].id, "37242344");

    const auto& features = e.GetFeatures();
    const auto disulfide = std::find_if(features.begin(), features.end(),
                                        [](const auto& f) { return f.type == "Disulfide bond"; });
    ASSERT_NE(disulfide, features.end());
    EXPECT_EQ(disulfide->begin, 2263);
    EXPECT_EQ(disulfide->end, 2291);

    const auto binding = std::find_if(features.begin(), features.end(), [](const auto& f) {
        return f.type == "Binding site" && !f.ligand_name.empty();
    });
    ASSERT_NE(binding, features.end());
    EXPECT_EQ(binding->ligand_name, "Zn(2+)");
    EXPECT_EQ(binding->ligand_id, "ChEBI:CHEBI:29105");
    ASSERT_FALSE(binding->evidences.empty());
    for (const auto& feature : features) {
        for (const auto& evidence : feature.evidences) {
            EXPECT_EQ(evidence.code.rfind("ECO:", 0), 0U) << evidence.code;
        }
    }
}

TEST(UniProtEntry, AlternativeSequenceFeature) {
    const UniProtEntry e = UniProtEntry::FromFile(data_path("uniprot/P00533.json.gz"));

    const UniProtFeature* substitution = find_feature_id(e, "VSP_002887");
    ASSERT_NE(substitution, nullptr);
    EXPECT_EQ(substitution->type, "Alternative sequence");
    EXPECT_EQ(substitution->description, "in isoform 2");
    EXPECT_EQ(substitution->begin, 404);
    EXPECT_EQ(substitution->end, 405);
    EXPECT_EQ(substitution->original_sequence, "FL");
    ASSERT_EQ(substitution->alternative_sequences.size(), 1U);
    EXPECT_EQ(substitution->alternative_sequences[0], "LS");
    EXPECT_EQ(substitution->evidences.size(), 4U);

    // A deletion has an empty alternativeSequence object.
    const UniProtFeature* deletion = find_feature_id(e, "VSP_002888");
    ASSERT_NE(deletion, nullptr);
    EXPECT_EQ(deletion->begin, 406);
    EXPECT_EQ(deletion->end, 1210);
    EXPECT_TRUE(deletion->original_sequence.empty());
    EXPECT_TRUE(deletion->alternative_sequences.empty());
}

TEST(UniProtEntry, MalformedInputNamesThePath) {
    expect_error("{}", "$.primaryAccession: missing");
    expect_error(R"({"primaryAccession":"P1"})", "$.sequence.value: missing");
    expect_error("not json", "$: ");
    expect_error("[]", "$: expected an object");
    expect_error(R"({"primaryAccession":7,"sequence":{"value":"MA"}})",
                 "$.primaryAccession: expected a string");
    expect_error(R"({"primaryAccession":"P1","sequence":{"value":"MA"},
                    "features":[{"type":"Chain","location":{"start":{"value":"one"}}}]})",
                 "$.features[0].location.start.value: expected an integer");
    expect_error(R"({"primaryAccession":"P1","sequence":{"value":"MA"},
                    "features":[{"type":"Chain","location":{"start":{"value":4294967296}}}]})",
                 "$.features[0].location.start.value: integer is out of range");
    expect_error(R"({"primaryAccession":"P1","sequence":{"value":"MA"},"features":{}})",
                 "$.features: expected an array");
}

TEST(UniProtEntry, MinimalEntryIgnoresUnknownFields) {
    const UniProtEntry e = UniProtEntry::FromJson(
        R"({"primaryAccession":"P1","sequence":{"value":"MA","length":2},"unknown":[1,{}]})");
    EXPECT_EQ(e.GetAccession(), "P1");
    EXPECT_EQ(e.GetSequence(), "MA");
    EXPECT_EQ(e.GetEntryName(), "");
    EXPECT_EQ(e.GetEntryVersion(), 0);
    EXPECT_EQ(e.GetTaxonId(), 0);
    EXPECT_TRUE(e.GetGeneNames().empty());
    EXPECT_TRUE(e.GetFeatures().empty());
    EXPECT_TRUE(e.GetIsoforms().empty());
    EXPECT_EQ(e.DisplayedIsoform(), "");
}

TEST(UniProtEntry, UncertainLocationsKeepModifiers) {
    const UniProtEntry e = UniProtEntry::FromJson(R"({
        "primaryAccession": "P1",
        "sequence": {"value": "MAAAAAAAAA"},
        "features": [
            {"type": "Chain",
             "location": {"start": {"modifier": "UNKNOWN"},
                          "end": {"value": 10, "modifier": "OUTSIDE"}},
             "featureId": "PRO_1"},
            {"type": "Region",
             "location": {"start": {"value": 2, "modifier": "UNSURE"}, "end": {"value": 4}}}
        ]})");
    ASSERT_EQ(e.GetFeatures().size(), 2U);
    const UniProtFeature& chain = e.GetFeatures()[0];
    EXPECT_EQ(chain.begin, 0);
    EXPECT_EQ(chain.begin_modifier, "UNKNOWN");
    EXPECT_EQ(chain.end, 10);
    EXPECT_EQ(chain.end_modifier, "OUTSIDE");
    EXPECT_EQ(chain.feature_id, "PRO_1");
    const UniProtFeature& region = e.GetFeatures()[1];
    EXPECT_EQ(region.begin, 2);
    EXPECT_EQ(region.begin_modifier, "UNSURE");
    EXPECT_EQ(region.end, 4);
    EXPECT_EQ(region.end_modifier, "EXACT");
}

TEST(UniProtEntry, ReadsPlainTextFilesAndReportsUnreadableOnes) {
    const UniProtEntry gzipped = UniProtEntry::FromFile(data_path("uniprot/P00720.json.gz"));
    EXPECT_EQ(gzipped.GetAccession(), "P00720");
    EXPECT_EQ(gzipped.GetTaxonId(), 10665);

    const std::string plain_path = ::testing::TempDir() + "uniprot_entry_plain.json";
    {
        std::ofstream out(plain_path);
        out << R"({"primaryAccession":"P2","sequence":{"value":"MKV"}})";
    }
    const UniProtEntry plain = UniProtEntry::FromFile(plain_path);
    std::remove(plain_path.c_str());
    EXPECT_EQ(plain.GetAccession(), "P2");
    EXPECT_EQ(plain.GetSequence(), "MKV");

    const std::string missing = data_path("uniprot/does_not_exist.json");
    try {
        UniProtEntry::FromFile(missing);
        ADD_FAILURE() << "no error for a missing file";
    } catch (const std::runtime_error& error) {
        EXPECT_EQ(std::string(error.what()), "cannot read " + missing);
    }
    const std::string missing_gz = data_path("uniprot/does_not_exist.json.gz");
    EXPECT_THROW(UniProtEntry::FromFile(missing_gz), std::runtime_error);
}

TEST(UniProtEntry, FromFileRejectsEntriesOverTheSizeLimit) {
    constexpr std::size_t SMALL_LIMIT = 1024;
    constexpr std::size_t LARGE_LIMIT = std::size_t{1} << 20U;
    const std::string json =
        R"({"primaryAccession":"P3","sequence":{"value":")" + std::string(4000, 'A') + R"("}})";
    std::string compressed;
    ASSERT_TRUE(OEPlatform::OECompress(compressed, json));
    // The compressed file is under the limit; only its decompressed text is over it.
    ASSERT_LT(compressed.size(), SMALL_LIMIT);

    const std::string plain_path = ::testing::TempDir() + "uniprot_entry_large.json";
    const std::string gz_path = ::testing::TempDir() + "uniprot_entry_large.json.gz";
    write_file(plain_path, json);
    write_file(gz_path, compressed);

    expect_too_large(plain_path, SMALL_LIMIT);
    expect_too_large(gz_path, SMALL_LIMIT);
    EXPECT_EQ(UniProtEntry::FromFile(plain_path, LARGE_LIMIT).GetAccession(), "P3");
    EXPECT_EQ(UniProtEntry::FromFile(gz_path, LARGE_LIMIT).GetSequence().size(), 4000U);
    EXPECT_EQ(UniProtEntry::FromFile(gz_path).GetAccession(), "P3");
    // The limit is inclusive: a file of exactly max_bytes is read.
    EXPECT_EQ(UniProtEntry::FromFile(plain_path, json.size()).GetAccession(), "P3");
    expect_too_large(plain_path, json.size() - 1);
    std::remove(plain_path.c_str());
    std::remove(gz_path.c_str());
}

TEST(UniProtEntry, DeeplyNestedInputIsAnErrorNotACrash) {
    constexpr std::size_t DEPTH = 100000;
    const std::string nested = std::string(DEPTH, '[') + std::string(DEPTH, ']');
    EXPECT_THROW(UniProtEntry::FromJson(nested), std::invalid_argument);
    EXPECT_THROW(UniProtEntry::FromJson(std::string(DEPTH, '[')), std::invalid_argument);
    const std::string nested_objects = R"({"primaryAccession":"P1","sequence":{"value":"MA"},"x":)";
    std::string deep_member = nested_objects;
    for (std::size_t i = 0; i < DEPTH; ++i) {
        deep_member += R"({"a":)";
    }
    deep_member += "1" + std::string(DEPTH, '}') + "}";
    EXPECT_EQ(UniProtEntry::FromJson(deep_member).GetAccession(), "P1");
}

} // namespace vallis::bio::annotation::test
