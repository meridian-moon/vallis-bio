#include "vallis/bio/annotation/uniprot_entry.h"

#include <oeplatform.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <istream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace vallis::bio::annotation {

namespace {

// The entries are downloaded, so every field read is type-checked and every error names the
// JSON path of the offending value. nlohmann's parser and destructor are iterative, so deeply
// nested hostile input cannot exhaust the stack.
using Json = nlohmann::json;

[[noreturn]] void fail(const std::string& path, const std::string& message) {
    throw std::invalid_argument(path + ": " + message);
}

std::string type_name(const Json& value) { return value.type_name(); }

void check_object(const Json& value, const std::string& path) {
    if (!value.is_object()) {
        fail(path, "expected an object, found " + type_name(value));
    }
}

void check_array(const Json& value, const std::string& path) {
    if (!value.is_array()) {
        fail(path, "expected an array, found " + type_name(value));
    }
}

/// A member of an object, or null when it is absent or JSON null.
const Json* optional_member(const Json& object, const char* key) {
    const auto found = object.find(key);
    if (found == object.end() || found->is_null()) {
        return nullptr;
    }
    return &*found;
}

/// A member that must be an object; null when absent.
const Json* optional_object(const Json& object, const std::string& path, const char* key) {
    const Json* member = optional_member(object, key);
    if (member != nullptr) {
        check_object(*member, path + "." + key);
    }
    return member;
}

/// A member that must be an array; null when absent.
const Json* optional_array(const Json& object, const std::string& path, const char* key) {
    const Json* member = optional_member(object, key);
    if (member != nullptr) {
        check_array(*member, path + "." + key);
    }
    return member;
}

std::string as_string(const Json& value, const std::string& path) {
    if (!value.is_string()) {
        fail(path, "expected a string, found " + type_name(value));
    }
    return value.get<std::string>();
}

int as_int(const Json& value, const std::string& path) {
    if (!value.is_number_integer()) {
        fail(path, "expected an integer, found " + type_name(value));
    }
    if (value.is_number_unsigned()) {
        if (value.get<std::uint64_t>() >
            static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
            fail(path, "integer is out of range");
        }
    } else {
        const auto number = value.get<std::int64_t>();
        if (number < std::numeric_limits<int>::min() || number > std::numeric_limits<int>::max()) {
            fail(path, "integer is out of range");
        }
    }
    return value.get<int>();
}

/// The string member ``key``, or ``fallback`` when it is absent.
std::string string_member(const Json& object, const std::string& path, const char* key,
                          const std::string& fallback = "") {
    const Json* member = optional_member(object, key);
    return member == nullptr ? fallback : as_string(*member, path + "." + key);
}

/// The integer member ``key``, or 0 when it is absent.
int int_member(const Json& object, const std::string& path, const char* key) {
    const Json* member = optional_member(object, key);
    return member == nullptr ? 0 : as_int(*member, path + "." + key);
}

/// The string at ``object.key.value``, the shape UniProt gives names; empty when absent.
std::string value_member(const Json& object, const std::string& path, const char* key) {
    const Json* holder = optional_object(object, path, key);
    return holder == nullptr ? "" : string_member(*holder, path + "." + key, "value");
}

std::string required_string(const Json& object, const std::string& path, const char* key) {
    const Json* member = optional_member(object, key);
    if (member == nullptr) {
        fail(path + "." + key, "missing");
    }
    return as_string(*member, path + "." + key);
}

std::string index_path(const std::string& path, std::size_t index) {
    return path + "[" + std::to_string(index) + "]";
}

/// One end of a feature location: its value (0 when unknown) and modifier.
void read_position(const Json& location, const std::string& path, const char* key, int& value,
                   std::string& modifier) {
    const Json* position = optional_object(location, path, key);
    if (position == nullptr) {
        return;
    }
    const std::string position_path = path + "." + key;
    value = int_member(*position, position_path, "value");
    modifier = string_member(*position, position_path, "modifier", modifier);
}

UniProtEvidence read_evidence(const Json& json, const std::string& path) {
    check_object(json, path);
    UniProtEvidence evidence;
    evidence.code = string_member(json, path, "evidenceCode");
    evidence.source = string_member(json, path, "source");
    evidence.id = string_member(json, path, "id");
    return evidence;
}

UniProtFeature read_feature(const Json& json, const std::string& path) {
    check_object(json, path);
    UniProtFeature feature;
    feature.type = string_member(json, path, "type");
    if (const Json* location = optional_object(json, path, "location")) {
        const std::string location_path = path + ".location";
        read_position(*location, location_path, "start", feature.begin, feature.begin_modifier);
        read_position(*location, location_path, "end", feature.end, feature.end_modifier);
    }
    feature.description = string_member(json, path, "description");
    feature.feature_id = string_member(json, path, "featureId");
    if (const Json* evidences = optional_array(json, path, "evidences")) {
        const std::string evidences_path = path + ".evidences";
        for (std::size_t i = 0; i < evidences->size(); ++i) {
            feature.evidences.push_back(
                read_evidence((*evidences)[i], index_path(evidences_path, i)));
        }
    }
    if (const Json* ligand = optional_object(json, path, "ligand")) {
        const std::string ligand_path = path + ".ligand";
        feature.ligand_name = string_member(*ligand, ligand_path, "name");
        feature.ligand_id = string_member(*ligand, ligand_path, "id");
    }
    if (const Json* alternative = optional_object(json, path, "alternativeSequence")) {
        const std::string alternative_path = path + ".alternativeSequence";
        feature.original_sequence =
            string_member(*alternative, alternative_path, "originalSequence");
        if (const Json* sequences =
                optional_array(*alternative, alternative_path, "alternativeSequences")) {
            const std::string sequences_path = alternative_path + ".alternativeSequences";
            for (std::size_t i = 0; i < sequences->size(); ++i) {
                feature.alternative_sequences.push_back(
                    as_string((*sequences)[i], index_path(sequences_path, i)));
            }
        }
    }
    return feature;
}

UniProtIsoform read_isoform(const Json& json, const std::string& path) {
    check_object(json, path);
    UniProtIsoform isoform;
    if (const Json* ids = optional_array(json, path, "isoformIds")) {
        if (!ids->empty()) {
            isoform.id = as_string(ids->front(), path + ".isoformIds[0]");
        }
    }
    if (optional_object(json, path, "name") != nullptr) {
        isoform.names.push_back(value_member(json, path, "name"));
    }
    if (const Json* synonyms = optional_array(json, path, "synonyms")) {
        const std::string synonyms_path = path + ".synonyms";
        for (std::size_t i = 0; i < synonyms->size(); ++i) {
            const std::string synonym_path = index_path(synonyms_path, i);
            check_object((*synonyms)[i], synonym_path);
            isoform.names.push_back(string_member((*synonyms)[i], synonym_path, "value"));
        }
    }
    isoform.displayed = string_member(json, path, "isoformSequenceStatus") == "Displayed";
    return isoform;
}

constexpr std::size_t READ_CHUNK_BYTES = std::size_t{1} << 16U;

/// Append a chunk read from a file, refusing to let the text grow past max_bytes.
void append_bounded(std::string& text, const char* data, std::size_t count, std::size_t max_bytes,
                    const std::string& path) {
    // text.size() never exceeds max_bytes, so the subtraction cannot wrap.
    if (count > max_bytes - text.size()) {
        throw std::runtime_error(path + ": entry exceeds " + std::to_string(max_bytes) + " bytes");
    }
    text.append(data, count);
}

/// Read a stream OEPlatform opened, up to max_bytes of it.
std::string drain(OEPlatform::oeistream& in, std::size_t max_bytes, const std::string& path) {
    std::string text;
    std::array<char, READ_CHUNK_BYTES> buffer{};
    for (;;) {
        const std::size_t count = in.read(buffer.data(), buffer.size());
        if (count == 0) {
            break;
        }
        append_bounded(text, buffer.data(), count, max_bytes, path);
    }
    return text;
}

/// Read a standard stream, up to max_bytes of it.
std::string drain(std::istream& in, std::size_t max_bytes, const std::string& path) {
    std::string text;
    std::array<char, READ_CHUNK_BYTES> buffer{};
    while (in) {
        in.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
        append_bounded(text, buffer.data(), static_cast<std::size_t>(in.gcount()), max_bytes, path);
    }
    if (in.bad()) {
        throw std::runtime_error("cannot read " + path);
    }
    return text;
}

bool has_gz_suffix(const std::string& path) {
    constexpr std::size_t SUFFIX_LENGTH = 3;
    return path.size() >= SUFFIX_LENGTH &&
           path.compare(path.size() - SUFFIX_LENGTH, SUFFIX_LENGTH, ".gz") == 0;
}

} // namespace

UniProtEntry UniProtEntry::FromJson(const std::string& text) {
    Json root;
    try {
        root = Json::parse(text);
    } catch (const Json::parse_error& error) {
        fail("$", error.what());
    }
    const std::string path = "$";
    check_object(root, path);

    UniProtEntry entry;
    entry.accession_ = required_string(root, path, "primaryAccession");
    entry.entry_name_ = string_member(root, path, "uniProtkbId");
    if (const Json* audit = optional_object(root, path, "entryAudit")) {
        entry.entry_version_ = int_member(*audit, path + ".entryAudit", "entryVersion");
        entry.sequence_version_ = int_member(*audit, path + ".entryAudit", "sequenceVersion");
    }
    if (const Json* description = optional_object(root, path, "proteinDescription")) {
        const std::string description_path = path + ".proteinDescription";
        if (const Json* recommended =
                optional_object(*description, description_path, "recommendedName")) {
            entry.protein_name_ =
                value_member(*recommended, description_path + ".recommendedName", "fullName");
        }
    }
    if (const Json* genes = optional_array(root, path, "genes")) {
        for (std::size_t i = 0; i < genes->size(); ++i) {
            const std::string gene_path = index_path(path + ".genes", i);
            check_object((*genes)[i], gene_path);
            if (optional_object((*genes)[i], gene_path, "geneName") != nullptr) {
                entry.gene_names_.push_back(value_member((*genes)[i], gene_path, "geneName"));
            }
        }
    }
    if (const Json* organism = optional_object(root, path, "organism")) {
        entry.organism_ = string_member(*organism, path + ".organism", "scientificName");
        entry.taxon_id_ = int_member(*organism, path + ".organism", "taxonId");
    }

    const Json* sequence = optional_object(root, path, "sequence");
    if (sequence == nullptr) {
        fail(path + ".sequence.value", "missing");
    }
    entry.sequence_ = required_string(*sequence, path + ".sequence", "value");

    if (const Json* features = optional_array(root, path, "features")) {
        entry.features_.reserve(features->size());
        for (std::size_t i = 0; i < features->size(); ++i) {
            entry.features_.push_back(
                read_feature((*features)[i], index_path(path + ".features", i)));
        }
    }
    if (const Json* comments = optional_array(root, path, "comments")) {
        for (std::size_t i = 0; i < comments->size(); ++i) {
            const Json& comment = (*comments)[i];
            const std::string comment_path = index_path(path + ".comments", i);
            check_object(comment, comment_path);
            if (string_member(comment, comment_path, "commentType") != "ALTERNATIVE PRODUCTS") {
                continue;
            }
            if (const Json* isoforms = optional_array(comment, comment_path, "isoforms")) {
                for (std::size_t j = 0; j < isoforms->size(); ++j) {
                    entry.isoforms_.push_back(
                        read_isoform((*isoforms)[j], index_path(comment_path + ".isoforms", j)));
                }
            }
        }
    }
    return entry;
}

UniProtEntry UniProtEntry::FromFile(const std::string& path, std::size_t max_bytes) {
    std::string text;
    if (has_gz_suffix(path)) {
        // oeigzstream reads a truncated stream as a clean, shorter text. That is harmless
        // here: the document is a JSON object, and no proper prefix of one parses.
        auto file = std::make_unique<OEPlatform::oeifstream>(path.c_str());
        if (!*file) {
            throw std::runtime_error("cannot read " + path);
        }
        OEPlatform::oeigzstream gz(file.release(), true);
        text = drain(gz, max_bytes, path);
    } else {
        std::ifstream in(path, std::ios::binary);
        if (!in) {
            throw std::runtime_error("cannot read " + path);
        }
        text = drain(in, max_bytes, path);
    }
    return FromJson(text);
}

bool UniProtEntry::ListsIsoform(const std::string& accession) const {
    return std::any_of(isoforms_.begin(), isoforms_.end(),
                       [&](const UniProtIsoform& isoform) { return isoform.id == accession; });
}

std::string UniProtEntry::DisplayedIsoform() const {
    const auto found =
        std::find_if(isoforms_.begin(), isoforms_.end(),
                     [](const UniProtIsoform& isoform) { return isoform.displayed; });
    return found == isoforms_.end() ? "" : found->id;
}

} // namespace vallis::bio::annotation
