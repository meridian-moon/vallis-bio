# Protein toolkit roadmap: sequence, residue hierarchy, protein view, comparison and surfaces

## Goal

Give vallis-bio, with foundations in vallis-chem, the residue- and sequence-level tools that structure-based work uses every day: a residue view of a protein with fragments and chain breaks, sequence alignment of chains to each other and to reference sequences, renumbering, SEQRES resolution, mapping a site from one structure to another, bound-ligand perception, superposition and per-residue comparison, ensemble flexibility, solvent accessibility, biological assemblies and symmetry mates, secondary structure, interaction fingerprints, and metal-site repair.

The work runs in five phases. This spec designs phase 1 (foundations) in full and gives phases 2 to 5 their scope, dependencies and test references. Each later phase starts with a design checkpoint that extends this spec with that phase's full design before its plan stages are written, because its APIs depend on what phase 1 and the merged annotation module look like by then.

The capability list came from a survey of a private Python package. Every capability here is specified by its behavior and by the published methods cited, and is implemented from this spec and those references (see decision "Implementations derive from this spec and published methods").

## Prerequisites

Phase 1 starts only when all three hold. The plan's first task checks them and stops if any is missing.

1. vallis-chem's `fingerprint-integration` branch is merged into `main`: modules are `vallis::chem::io`, `health`, `fingerprint`, `descriptor`, `similarity`, with the layout and naming that branch's spec sets.
2. vallis-chem's `structure-annotations` branch is merged into `main`, renamed to `vallis::chem::annotation` under the same layout, with its private aligner (`src/.../aligner.*`, `blosum62.cpp`) and residue codes (`residue_codes.*`) in place.
3. vallis-bio is renamed to the lowercase scheme. Assumption: its health module becomes `vallis::bio::health` (Python `vallis.bio.health`, headers `vallis/bio/health/`), validate via the prerequisite check in the plan's first task; if the name differs, every `vallis::bio::health` below means the name chosen.

## Scope

In scope, by phase:

1. Foundations. vallis-chem: an internal sequence library (aligner, scoring matrices, identity, differences, residue codes, extended FASTA), a public `hierarchy` module (residue table, residue selectors, residues near atoms) and a public `geometry` module (neighbor grid). vallis-bio: a public `sequence` module that publishes the internal sequence library and adds mutation classes and identity; a public `protein` module (protein view, chain sequences, sequence-to-structure alignment, sequential renumbering).
2. Sequence-structure workflows: renumbering to a reference, SEQRES resolution, chain matching between structures, corresponding sites, bound-ligand perception, motif extraction, design-unit component helpers.
3. Comparison: weighted Kabsch superposition, a catalog of superposition methods with site definitions, per-residue RMSD, ensemble RMSF, backbone torsion differences.
4. Surfaces and crystallography: public SASA, per-residue and relative SASA, interface residues, assembly expansion, symmetry mates, metadata-consistent chain edits, metal sites across symmetry mates.
5. Extras: native DSSP, protein-ligand interaction fingerprints, metal-site repairs and empty metal site search.

Out of scope:

- Network clients (structure, sequence, gene nomenclature, ontology databases) and wrappers around external programs (BLAST, Clustal Omega). These stay in Python where they are used; the UniProtKB fetch helper from the annotation work is the one exception and already exists.
- Gene Ontology file parsing and searching.
- Electron-density fit scores (maintained in a separate project).
- Chain identification by sequence search against a protein database.
- Clustering structures by RMSD, and target-specific superposition methods.
- Moving health's private residue table onto `hierarchy::ResidueTable` (recorded in vallis-chem's `BACKLOG.md` in phase 1).

## Global constraints

- C++17, CMake 3.26 or newer, SWIG 4.4.1 or newer, Python 3.11 or newer, OpenEye Toolkits 2026.1 linked shared from the `openeye-toolkits` wheel, cmake-openeye as pinned in each repository.
- Module layout and naming follow vallis-chem's fingerprint-integration spec: `include/vallis/<pkg>/<m>.h` umbrella, `include/vallis/<pkg>/<m>/...`, `src/<m>/...`, `swig/<m>.i`, `python/vallis/<pkg>/<m>/__init__.py`, extension `_<m>_ext`, `tests/cpp/<m>/`, `tests/python/<m>/`. C++ classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case; Python PEP 8 through each `.i` file's `%rename("%(undercase)s", %$isfunction, %$ismember)`. Doxygen comments in reStructuredText-compatible form.
- Every vallis-chem module compiles into the one shared `libvallis_chem`; vallis-bio links it and `%import`s its interfaces (record "vallis-bio links a shared vallis-chem library").
- Logic is C++ with thin Python bindings (record "C++ first"). No Python-visible object borrows a molecule: public records hold copied keys and atom indices, and functions that need coordinates take the molecule as an argument (records "`StructureContext` is not exposed to Python", "Findings refer to atoms by copied identifiers, not OpenEye pointers").
- A C++ class is wrapped by exactly one SWIG extension. Types in vallis-chem's internal sequence library are wrapped only by vallis-bio's `sequence` extension; no vallis-chem public header or interface exposes them (decision "Biology code vallis-chem needs is internal there and published from vallis-bio").
- Chain identifiers are OEChem's extended chain id, trimmed (record "Chain identifiers use OEChem's extended chain id").
- Reference tables are generated by committed scripts from published machine-readable sources, and the generated files are committed (record "Reference tables are generated from `standard_geometry.cif`, not transcribed by hand").
- No committed file names, imports or contains output from the private package the capability list came from. Test references are public tools and published values, run from committed generator scripts in throwaway environments, plus hand-checked pinned values. Implementers work from this spec and the cited references.
- Tests never use the network. Structure fixtures are wwPDB files (CC0), committed under `tests/data/`.
- clang-format, clang-tidy, ruff and mypy cover all new code.
- vrzn owns version strings. Each phase ends with the next minor version in each repository it changed; vallis-bio's exact `vallis-chem==` pin (both places in `pyproject.toml`) is edited by hand to match.
- Commits follow the repository owner's git rules and pass the staged-diff leak scan. Minor review findings go to the repository's `BACKLOG.md` unless the fix is one line.

## Architecture

| Repository | Module | Visibility | Phase | Contents |
|---|---|---|---|---|
| vallis-chem | `detail/sequence` (namespace `vallis::chem::detail::sequence`) | internal; headers in the SDK, no SWIG | 1 | aligner, matrices, identity, differences, residue codes, extended FASTA |
| vallis-chem | `hierarchy` | public | 1, 2 | `ResidueKey`, `ResidueTable`, `ResidueSelector`, `residues_near`; design-unit component helpers (2) |
| vallis-chem | `geometry` | public | 1, 3, 4 | `NeighborGrid` (1), Kabsch (3), SASA (4) |
| vallis-chem | `annotation` | public (existing) | 1 | calls `detail/sequence`; `ResidueKey` becomes an alias of `hierarchy::ResidueKey` |
| vallis-chem | `health` | public (existing) | 1, 4 | uses `geometry::NeighborGrid` (1) and `geometry` SASA (4) |
| vallis-chem | `io` | public (existing) | 4 | assembly expansion, symmetry mates, chain edits |
| vallis-bio | `sequence` | public | 1 | publishes `detail/sequence`; `classify_mutation`, `pairwise_identity` |
| vallis-bio | `protein` | public | 1, 2 | `Protein`, peptide links, chain sequences, alignment to chains, renumbering, SEQRES, sites, ligands, motifs |
| vallis-bio | `health` | public (existing) | 1, 4, 5 | uses `protein` peptide links (1); metal sites across mates (4); repairs (5) |
| vallis-bio | `compare` | public | 3 | superposition catalog, per-residue RMSD, RMSF, torsion differences |
| vallis-bio | `surface` | public | 4 | per-residue and relative SASA, interfaces |
| vallis-bio | `secondary` | public | 5 | DSSP |
| vallis-bio | `interactions` | public | 5 | interaction fingerprints |

Dependencies point one way: vallis-bio modules use vallis-chem modules; within a repository, `protein` uses `sequence`, and `compare`, `surface`, `secondary`, `interactions` use `protein`. Where a result belongs to a residue and an annotation kind fits it (variants, sites, regions, interactions), the module offers a function that adds annotations to an `annotation::AnnotationSet`, so results travel with the molecule in `.oeb` and `.oedu` files.

## Phase 1: Foundations

### vallis-chem: the internal sequence library

The aligner (`aligner.*`, `blosum62.cpp`) and residue codes (`residue_codes.*`) move from annotation's private sources to `include/vallis/chem/detail/sequence/` and `src/detail/sequence/`, namespace `vallis::chem::detail::sequence`. The headers ship in the SDK because vallis-bio compiles against them; vallis-chem documents them as internal and wraps none of them in SWIG. The move happens first, unchanged, with annotation's tests passing before and after; generalization follows.

Scoring matrices:

- `enum class Matrix { BLOSUM62, BLOSUM80, PAM30, PAM70, MATCH_MISMATCH }`.
- BLOSUM62, BLOSUM80, PAM30 and PAM70 are generated by `scripts/generate_sequence_matrices.py` from NCBI's matrix files (`https://ftp.ncbi.nih.gov/blast/matrices/`, public domain), which the script downloads once and records by SHA-256 in the generated file's header. Letters are the 24 NCBI symbols (20 standard, `B`, `Z`, `X`, `*`); a letter outside them scores as `X`. The generated BLOSUM62 replaces annotation's hand-written `blosum62.cpp`, and annotation's tests confirm the values are the same.
- `MATCH_MISMATCH` scores `match` for identical letters and `mismatch` otherwise.

Alignment:

```cpp
enum class AlignMode { GLOBAL, LOCAL };
struct GapCost { double open = 10.0; double extend = 1.0; };   // a gap of length n costs open + (n - 1) * extend
struct EndGapCosts { GapCost a_leading, a_trailing, b_leading, b_trailing; };
struct AlignOptions {
    AlignMode mode = AlignMode::GLOBAL;
    Matrix matrix = Matrix::BLOSUM62;
    double match = 1.0, mismatch = -1.0;          // MATCH_MISMATCH only
    GapCost internal;
    std::optional<EndGapCosts> end_gaps;          // unset: ends cost as internal gaps
    std::optional<char> wildcard;                 // scores 0 against any letter, as Biopython's wildcard does
    std::size_t max_alignments = 1;
};
enum class RunKind { MATCH, A_ONLY, B_ONLY };
struct Run { RunKind kind; std::size_t length; };
struct Alignment {
    double score;
    std::size_t a_begin, a_end, b_begin, b_end;   // 0-based, half-open spans of the aligned region
    std::vector<Run> runs;                        // cover [a_begin, a_end) and [b_begin, b_end)
};
std::vector<Alignment> align(std::string_view a, std::string_view b, const AlignOptions& options);
```

- Gap costs are positive and subtracted from the score; this is annotation's convention. Biopython's `open_gap_score` equals `-open` and its `extend_gap_score` equals `-extend` under the same length rule. An end-gap cost of zero makes that end free, so annotation's semi-global alignment is `GLOBAL` with `a_leading` and `a_trailing` (the reference ends) set to `{0, 0}`.
- In `LOCAL` mode end-gap costs are ignored and the alignment covers the highest-scoring local region; scores never fall below zero (Smith-Waterman with Gotoh's affine gaps).
- `MATCH` runs hold aligned columns whether the letters are identical or not; identity is computed from the letters.
- Ties: among co-optimal tracebacks the first alignment returned prefers, at each step from the end, match, then a gap in `b`, then a gap in `a`, which is annotation's rule. With `max_alignments = N > 1`, up to N co-optimal alignments (equal score) are returned in the order of that same preference applied lexicographically; suboptimal alignments are never returned, as in Biopython.
- An empty `a` or `b` returns an empty vector. A negative gap cost or a non-finite option throws `std::invalid_argument`.
- Memory is O(len(a) × len(b)) for the traceback; a 5,000 × 5,000 alignment needs about 75 MB. The header documents this.

Identity and differences:

```cpp
struct IdentityOptions {
    bool include_end_gaps = true;     // false: leading and trailing columns up to the first identical column are not counted
    std::string ignore;               // letters whose columns are left out of numerator and denominator
    std::optional<char> wildcard;     // a column with the wildcard counts as identical
};
double identity(const Alignment&, std::string_view a, std::string_view b, const IdentityOptions&);

enum class DifferenceKind { SUBSTITUTION, INSERTION, DELETION, DELINS };
struct Difference {
    DifferenceKind kind;
    std::size_t a_begin, a_end;       // replaced positions in a (empty for an insertion: the point between a_begin - 1 and a_begin)
    std::size_t b_begin, b_end;       // observed positions in b (empty for a deletion)
};
std::vector<Difference> differences(const Alignment&, std::string_view a, std::string_view b);
```

- `identity` divides identical columns by counted columns, where a column is any `MATCH` column or gap column inside the alignment's span, minus ignored columns, minus (when `include_end_gaps` is false) the leading and trailing columns before the first and after the last identical column. Zero counted columns gives 0.0.
- `differences` reports only inside the aligned span: each non-identical `MATCH` column is a `SUBSTITUTION`; each internal `B_ONLY` run an `INSERTION`; each internal `A_ONLY` run a `DELETION`; an `A_ONLY` run adjacent to a `B_ONLY` run is one `DELINS`. `a` is the reference side by convention.
- annotation's `annotate_sequence_differences` is rewritten to call `differences`, and its tests confirm unchanged output. annotation's public headers keep their own types (`AlignmentOptions`, the sequence map's run kinds) and convert.

Residue codes and extended FASTA:

- `one_letter_code(name, modres_parents)` keeps annotation's behavior (standard residue, then MODRES parent, then the `MODIFIED_RESIDUE_PARENTS` table, else `X`).
- `standard_residue_name(name)` maps force-field and protonation variants to the standard name: HID, HIE, HIP, HSD, HSE, HSP to HIS; CYX, CYM to CYS; ASH, AS4 to ASP; GLH, GL4 to GLU; LYN to LYS; TYM to TYR; and leaves other names unchanged. `one_letter_code` applies it first.
- `three_letter_code(char)` for the 20 standard letters; `std::nullopt` otherwise.
- `tokenize_extended_fasta(text)` splits a sequence into tokens, where `[NAME]` is one token and every other character is one token; an unclosed `[` throws `std::invalid_argument` with its offset. `format_extended_fasta(tokens)` writes single letters as they are and longer tokens in brackets.

### vallis-chem: the hierarchy module

`vallis::chem::hierarchy`, Python `vallis.chem.hierarchy`.

- `ResidueKey` moves here from annotation (fields `chain`, `number`, `insertion_code`, `name`, `component`, unchanged), and annotation keeps `using ResidueKey = hierarchy::ResidueKey;`. Its Python class is the hierarchy extension's, and annotation's interface `%import`s it.
- `ResidueTable(const OEChem::OEMolBase& mol)`:
  - `Residues()` returns `Residue` records in the order of each residue's first atom index (file order for PDB and mmCIF input). A `Residue` holds its `ResidueKey` (component empty), `atom_indices` (every atom of the residue, including alternate-location atoms, in atom index order), `alt_locs` (the distinct non-blank alternate-location ids of its atoms, sorted) and `alternate_residues` (indices of residues with the same chain, number and insertion code but another name: microheterogeneity, such as crambin's PRO/SER 22).
  - Residues are grouped by OEChem residue data: chain, number, insertion code and name.
  - `Chains()` returns chain ids in order of first appearance; `ResiduesInChain(chain)` the residue indices of that chain in table order.
  - `Find(const ResidueKey&)` returns the index or `std::nullopt`; `FindAtom(residue_index, atom_name, alt_loc = ' ')` returns the atom index of that name with that alternate location or a blank one.
  - The table holds no pointer to the molecule. A caller that changes the molecule's atoms or residue data builds a new table.
- `ResidueSelector`:
  - `ResidueSelector::Parse(text)` reads Spruce's `NAME:NUMBER:ICODE:CHAIN`. Exactly four colon-separated fields, otherwise `std::invalid_argument`. An empty field matches anything; a single space in `ICODE` means no insertion code; `NUMBER` is trimmed and must parse as an integer when present.
  - `ToString()` writes the four fields; `ResidueSelector::FromKey(key)` makes the exact selector for a residue (blank insertion code written as a space, as Spruce does).
  - `Matches(const ResidueKey&)`; `select(table, selectors)` returns matching residue indices in table order.
- `residues_near(table, mol, atom_indices, radius, NearOptions)` returns indices of residues with at least one atom within `radius` (inclusive) of any given atom, using `geometry::NeighborGrid`. `NearOptions`: `heavy_atoms_only` (default true), `exclude_residues_of_query` (default true). A non-finite or negative radius throws `std::invalid_argument`.

### vallis-chem: the geometry module

`vallis::chem::geometry`, Python `vallis.chem.geometry`. `NeighborGrid` moves from `health/detail/neighbor_grid.h` unchanged in behavior; health's call sites include the new header, and health's tests pass unchanged. Python exposes it with points as a sequence of 3-tuples or an `(n, 3)` numpy array. Phases 3 and 4 add Kabsch and SASA.

### vallis-bio: the sequence module

`vallis::bio::sequence`, Python `vallis.bio.sequence`.

- `include/vallis/bio/sequence.h` brings every public name of `vallis::chem::detail::sequence` into `vallis::bio::sequence` with `using` declarations, and `swig/sequence.i` wraps those vallis-chem headers. This is the documented home of the aligner and residue codes.
- `classify_mutation(from, to)` takes one-letter or three-letter codes (three-letter names pass through `standard_residue_name`) and `classify_mutation(text)` takes `F49A`-style text. Classes: nonpolar (A, V, L, I, M, P, G), aromatic (F, W, Y), polar (S, T, C, N, Q, H), positive (K, R), negative (D, E). The result is `"<from>-><to>"`, or `"<class>->same"` when both classes are equal, or `"unknown"` when either residue is not one of the 20.
- `pairwise_identity(a, b, AlignOptions, IdentityOptions)` aligns and returns the identity of the first alignment, 0.0 when either sequence is empty.

### vallis-bio: the protein module

`vallis::bio::protein`, Python `vallis.bio.protein`.

Peptide links:

- `PEPTIDE_BOND_CUTOFF` (2.5 Å) moves from `health/detail/peptide.h` to `protein`, with `peptide_bonded(mol, c_atom_index, n_atom_index)`, true when both atoms exist and their distance is under the cutoff. health's `peptide_successor` and `peptide_predecessor` stay in health on health's own residue table and call `peptide_bonded`, keeping their restriction to the 20 standard amino acids; health's tests pass unchanged.
- `peptide_linked(table, mol, i, j)` is true when residues i and j of a `ResidueTable` are in the same chain and `peptide_bonded` holds for C(i) and N(j) (decision "Protein fragments split on the peptide distance cutoff").

`Protein(const OEChem::OEMolBase& mol, ProteinOptions options = {})`:

- `ProteinOptions`: `caps` (default `{"ACE", "NME", "NMA"}`), `include_caps_in_sequences` (default false).
- A polymer residue is a residue with atoms named N, CA and C, or a cap. Every other residue (ligands, ions, waters) is a heterogen, listed by `Heterogens()`.
- `Chains()` returns `Chain` records in order of first appearance. A `Chain` holds its id and its `Fragment`s; a `Fragment` holds residue indices into the protein's `ResidueTable` (`Table()`), consecutive in table order and joined pairwise by `peptide_linked`. A cap joins the fragment it is linked to.
- `ChainBreaks(chain)` returns `ChainBreak` records for each pair of adjacent fragments in the chain where the residue number does not decrease from the last residue of one to the first of the next: `before`, `after` (residue indices), `distance` (C-N, or unset), and `judged` (false when C of `before` or N of `after` is missing).
- `Sequence(chain, SequenceOptions)` returns a `ChainSequence`: `tokens` (one-letter codes from `one_letter_code`; `[NAME]` for residues whose code is `X` unless `SequenceOptions::unknown_as_x` is true), `text` (the extended FASTA string) and `residues` (the residue index for each token). Caps are left out unless `include_caps_in_sequences`. `Helm(chain)` returns `PEPTIDE1{A.C.[MSE]...}$$$$` with one monomer per polymer residue in order.

Alignment to chains:

```cpp
struct ChainAlignOptions {
    std::vector<std::string> chains;               // empty: every chain
    detail::sequence::AlignOptions align;          // default: GLOBAL, MATCH_MISMATCH 1/-1, internal {2, 0}, free end gaps
    bool exact = false;                            // keep only alignments with identity 1.0 over the query
    bool gapless = false;                          // keep only alignments with no gap inside the span
    std::size_t max_per_chain = 1;
    std::optional<std::size_t> max_total;          // across chains, by score
};
struct ChainAlignment {
    std::string chain;
    Alignment alignment;                           // a = the query sequence, b = the chain sequence
    std::vector<std::optional<std::size_t>> residue_for_query;  // per query position: residue index, or none
    double identity;
};
std::vector<ChainAlignment> Protein::Align(std::string_view sequence, const ChainAlignOptions&) const;
std::vector<ChainAlignment> Protein::Subalign(std::string_view sequence, const ChainAlignOptions&) const;
```

- `Subalign` uses `LOCAL` mode with internal gaps `{5, 0.5}` and `exact = true` by default, for finding a subsequence.
- Results are sorted by score, then chain id, then position; `max_total` cuts after sorting.

Renumbering (free functions that edit a mutable molecule; callers build a new `ResidueTable` or `Protein` afterwards):

- `renumber_sequential(mol, chains, start = 1)` numbers each chain's polymer residues from `start` in table order and clears insertion codes; heterogens keep their numbers.
- `renumber_spruce_caps(mol)` gives an NME cap that Spruce numbered with its predecessor's number and an insertion code the next number and no insertion code, shifting every later residue of that chain by one per cap.

### Phase 1 testing

C++ tests use GoogleTest and Python tests pytest, in each repository's layout.

- Matrices: generated values spot-checked against the NCBI files; annotation's tests pass on the generated BLOSUM62.
- Aligner: annotation's aligner tests unchanged; reference scores and alignments from Biopython's `PairwiseAligner` for every mode, matrix and end-gap setting, written by `scripts/generate_alignment_reference.py` (run in a throwaway environment with Biopython) to `tests/data/sequence/alignment_reference.tsv`, compared exactly for score and runs where Biopython's first alignment follows the same tie rule, and for score only otherwise; co-optimal enumeration on a case with known alternatives; empty input; invalid options.
- Identity and differences: hand-checked cases for each option and difference kind, including terminal mismatches with `include_end_gaps = false`; annotation's difference tests unchanged.
- Residue codes and FASTA: each variant name; tokenizer round trips and the unclosed-bracket error.
- Hierarchy: residue order and grouping on crambin (1CRN); alternate locations and microheterogeneity on 1CBN; a multi-character chain id from an mmCIF file; selector parse, format and errors; `residues_near` against a brute-force scan.
- Geometry: health's tests unchanged after the move; Python numpy input.
- Sequence (bio): mutation classes for every class pair and the text form; identity.
- Protein: fragments and chain breaks on a structure with a removed loop and on one numbered straight through a gap; a judged and an unjudged break; caps on a Spruce-prepared design unit fixture; MSE as a polymer residue and `[MSE]` in sequences; HELM; `Align` placing a short fragment in a long chain, `exact` and `gapless` filters, per-chain and total limits; `Subalign`; both renumbering functions; health's results unchanged after `PEPTIDE_BOND_CUTOFF` moves and `peptide_successor` calls `peptide_bonded`.
- Python: every public record is readable by value after its molecule is deleted; mypy over both packages.

### Phase 1 acceptance

Phase 1 is done when, built from clean build directories, every test in both repositories passes, `structure_doctor check` reports match the previous release on the golden tests, both READMEs and CHANGELOGs describe the new modules, vallis-chem's `BACKLOG.md` lists the health residue-table migration, and both repositories carry their next minor version with vallis-bio pinned to the vallis-chem version built.

## Phase 2: Sequence-structure workflows

Design checkpoint before it. Scope:

- `renumber_to_reference(mol, chain_to_reference, options)`: renumbers each listed chain so residue numbers equal reference positions, from a reference sequence (aligned with `Protein::Align`) or an annotation `SequenceMap`. Residues inserted relative to the reference take the preceding reference number with insertion codes A, B, ... Chains below `min_identity` (default 0.75) are left unchanged. Returns a per-chain report (identity, renumbered or skipped and why).
- `resolve_seqres(protein, chain_to_reference, options)`: merges the observed chain with a reference into a full sequence, with options for terminal overhangs from the reference, insertions only at chain breaks or forced, deletions of residues absent from the reference, and replacing mismatches with reference residues. Writes the result to the entity sequence of an `io::Structure` and returns per-chain results.
- `match_chains(a, b, options)`: pairs chains of two structures by sequence identity, one to one, best first.
- Corresponding sites: maps residue selectors in a reference structure to the equivalent residues in a target through `match_chains` and alignment; reports unmapped residues.
- `find_bound_ligands(mol, options)`: ligands from OEChem's complex splitting, each with its residue selector and the chains with an atom within a padding distance (default 5 Å) found by `residues_near`.
- `extract_motif(mol, pattern, padding)`: the residues annotation's `find_motifs` matches in a chain, extended by `padding` residues each side within the fragment, returned as a submolecule with the match recorded.
- vallis-chem `hierarchy`: tag, get and update design-unit components so that atoms keep their identity across `GetComponents` and `OEUpdateDesignUnit`.
- References: hand-built structures with known renumbering; wwPDB entries with SEQRES gaps and engineered mutations; annotation's fixtures (6LU7, 2RH1).

## Phase 3: Comparison

Design checkpoint before it. Scope:

- vallis-chem `geometry`: weighted Kabsch superposition returning rotation, translation and RMSD. vallis-bio's metal code's `svd3` moves here and the metal tests pass unchanged.
- vallis-bio `compare::superpose(reference, mobile, method, options)`: a catalog over Spruce's superposition methods (global C-alpha, difference distance matrix, weighted difference distance matrix, secondary structure elements, site), accepting molecules and design units, with an RMSD threshold for coordinate methods and a Tanimoto threshold for the shape method. `SiteDefinition` from residue selectors, or around a ligand with the radius grown in steps until it holds a minimum number of residues. The result carries a transformed copy and a transform that can be applied to a molecule or a design unit. Neither input is modified.
- Per-residue comparison: C-alpha RMSD, heavy-atom RMSD and shape Tanimoto per residue between two structures; correspondence by sequence, by sequence refined in 3D (greedy one-to-one within a cutoff), or provided; automatic chain mapping through `match_chains`; optional superposition refitted during refinement. Results are records per residue and can be written to the molecule (B-factor or a property).
- Ensemble flexibility: RMSF per atom, C-alpha and residue across a set of structures with residue correspondence, with z-scores, writable to a molecule.
- Backbone torsion differences (phi, psi, omega) between two structures with residue correspondence.
- References: synthetic transforms with known answers; numpy computations in the Python tests; Spruce outputs pinned after a hand check.

## Phase 4: Surfaces and crystallography

Design checkpoint before it. Scope:

- vallis-chem `geometry`: public Shrake-Rupley SASA moved from `health/detail/sasa.h`, with health's radius rules (record "Standard residues use ProtOr radii; other atoms use Bondi radii") as the default; health's tests pass unchanged.
- vallis-bio `surface`: per-residue SASA, backbone-only SASA, relative SASA normalized by the theoretical maximum values of Tien et al. (2013), and interface residues by area buried between chain groups or between protein and a ligand. FreeSASA is the reference, as for health.
- vallis-chem `io`: assembly expansion from `Assembly` and `Operator` records, including operator ranges and products, with a documented chain-naming rule for copies; symmetry mates within a distance of the asymmetric unit, from `Crystal` and gemmi's space-group tables (vallis-chem already links gemmi); chain removal and renaming that keep entities, SEQRES, DBREF and assemblies consistent. wwPDB assembly files and gemmi's own symmetry functions are the references.
- vallis-bio `health`: metal sites whose ligands lie in symmetry mates. This reverses the metal coordination spec's exclusion of symmetry mates and gets its own decision record at the checkpoint.

## Phase 5: Extras

Design checkpoint before each item. Scope:

- vallis-bio `secondary`: DSSP after Kabsch and Sander (1983), backbone hydrogen-bond energies to helices, strands, turns and bends, with per-chain strings and an option to set OEChem's secondary-structure data. mkdssp output on committed fixtures is the reference.
- vallis-bio `interactions`: per ligand and residue interaction types (hydrogen bond with health's HBPLUS criteria, salt bridge, metal coordination from health's metal sites, pi stacking, cation-pi, hydrophobic contact), exported as a vallis-chem fingerprint and as annotation `InteractionAnnotation`s. ProLIF output on committed fixtures is the reference.
- vallis-bio `health` repairs: a repair counterpart to assessments (move a metal to its ideal polyhedron centre, rotate a donor side chain's chi1, place a missing metal) and a search for empty metal sites (clusters of Cys and His donors with no metal). This needs a full design at its checkpoint because the repair framework is new.

## Stages

One plan, in stages, each ending with its tests passing and committed before the next starts.

1. Prerequisite check.
2. vallis-chem: matrix generator and generated matrices.
3. vallis-chem: move the aligner and residue codes to `detail/sequence`, unchanged.
4. vallis-chem: generalized aligner, identity, differences, and annotation's switch to `differences`; the Biopython reference.
5. vallis-chem: residue code and extended FASTA additions.
6. vallis-chem: `geometry` with `NeighborGrid`; health switched.
7. vallis-chem: `hierarchy` (`ResidueKey` move, `ResidueTable`, selectors, `residues_near`) with SWIG and Python.
8. vallis-chem: README, CHANGELOG, `BACKLOG.md`, minor version.
9. vallis-bio: `sequence` module.
10. vallis-bio: `protein` peptide links and health's switch; `Protein`, sequences and HELM.
11. vallis-bio: `Align`, `Subalign` and renumbering.
12. vallis-bio: README, CHANGELOG, pin, minor version.
13. Design checkpoint for phase 2, then its stages; likewise for phases 3, 4 and 5.

## Decisions

- **The roadmap starts after vallis-chem's fingerprint-integration and structure-annotations branches merge and vallis-bio is renamed.** New modules are born with lowercase names and build on the merged annotation module, so nothing is renamed twice and there is one aligner. Rejected: making the vallis-bio rename phase 0 of this roadmap (the owner does it separately); starting now on PascalCase names with a private aligner (every module renamed later, and two aligners until reconciled).
- **Biology code vallis-chem needs is internal there and published from vallis-bio.** The aligner, matrices, identity, differences and residue codes live in `vallis::chem::detail::sequence`, used by annotation, and vallis-bio's `sequence` module is their documented home in C++ (`using` declarations) and Python (the only SWIG wrapping). One implementation, found where users look for sequence tools. Rejected: a public vallis-chem `sequence` module (two public names for one thing once vallis-bio re-exports it, or sequence tools found in the chemistry package); a public API inside annotation (callers import annotation for an alignment); a second aligner in vallis-bio (two aligners that disagree on ties and gaps). Recorded in `decisions/2026-12-17-biology-code-vallis-chem-needs-is-internal-and-published-from-vallis-bio.md` in both repositories.
- **The residue hierarchy is in vallis-chem and the protein view in vallis-bio.** `ResidueTable`, selectors and neighbor queries are foundational structure; peptide links, fragments, caps and codes are protein knowledge. Rejected: everything in a vallis-bio protein module (three residue tables, and nothing for nucleic acids or generic polymers later); everything in vallis-chem (protein knowledge in the chemistry library).
- **Protein fragments split on the peptide distance cutoff.** Residues are linked when C(i)-N(j) is under 2.5 Å, the rule health's chain-break check uses, so the protein view and health agree and neither depends on how bonds were perceived. Rejected: splitting where the C-N bond is absent (disagrees with health on files whose bonds were perceived differently; annotation's `annotate_chain_breaks` keeps its bond rule, recorded in vallis-chem's `BACKLOG.md` as a difference to reconcile). Recorded in `decisions/2026-12-17-protein-fragments-split-on-the-peptide-distance-cutoff.md`.
- **Implementations derive from this spec and published methods.** The capability list came from a survey of a private package; to keep these public repositories free of its code and outputs, no committed file names or imports it, and test references are public tools and hand-checked values. Rejected: parity fixtures generated by running the private package (they would put its outputs in a public repository). Recorded in `decisions/2026-12-17-implementations-derive-from-the-spec-and-published-methods.md`.
- **Layers by dependency, one release per phase.** Each phase builds only on finished ones and ends in a release of each repository it changed. Rejected: workflow slices (foundations designed piecemeal and revised); repository by repository (nothing usable from vallis-bio until the end, and vallis-chem APIs designed without their callers).
- **Later phases are designed at checkpoints.** Phases 2 to 5 are scoped here and designed in full when reached. Rejected: designing all five now (their APIs depend on phase 1 and the merged annotation module, and the design would be revised before use).
- **Only co-optimal alignments are enumerated.** `max_alignments` returns alignments with the best score only, as Biopython does. Rejected: k-best suboptimal alignments (a different algorithm with no caller that needs it).

## Assumptions

- Assumption: vallis-bio's health module is named `vallis::bio::health` after its rename, validate via the plan's prerequisite check.
- Assumption: after the merge, annotation's aligner and residue codes are still private sources with the behavior its spec describes (semi-global Gotoh, BLOSUM62, the stated tie rule, `MODIFIED_RESIDUE_PARENTS`), validate via the prerequisite check reading the merged sources and running annotation's tests.
- Assumption: Biopython's first alignment among co-optimal ones follows the same tie preference for most reference cases, validate via the reference generator, which marks each row where it does not so that the test compares score only.
- Assumption: SWIG can wrap vallis-chem's `detail/sequence` headers from vallis-bio's interface while annotation's interface `%import`s nothing from them, validate via the vallis-bio `sequence` stage's first build.
