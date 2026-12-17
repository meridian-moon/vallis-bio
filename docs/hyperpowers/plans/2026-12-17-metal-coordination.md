# Metal Coordination Checks Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md

**Goal:** Add two StructureHealth checks, `metal_coordination` and `metal_ligand_residues`, that name each metal site's motif, judge its coordination number, polyhedron and distances against MetalCoord-derived data, and judge each coordinating residue's geometry and chemical state.

**Architecture:** A shared internal module `src/StructureHealth/metal/` (3×3 SVD, Procrustes fit, MetalCoord's ligand finder, motif table) feeds two `Vallis::MolHealth::Assessment` subclasses appended to `protein_health`. Reference data (ideal polyhedra, distance modes, generic expectations, covalent radii) is generated from MetalCoord 0.2.7's data by a script run under CCP4's `ccp4-python`; MetalCoord's own `stats` output on eight PDB fixtures is the test reference.

**Tech Stack:** C++17, OpenEye OEChem, GoogleTest, SWIG 4.5.1, Python 3.12 with pytest, CCP4 9 (`ccp4-python` with `metalCoord` 0.2.7, `gemmi`, `scipy`, `sklearn`) for generation only.

## Global Constraints

- Scoped metals: Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn. Sites are single-atom residues of those metals, or those metals inside HEM, HEC, HEA, HEB (heme) or SF4, FES, F3S (Fe-S). Other multi-atom groups holding a scoped metal are counted in `n_skipped_cofactor` and not assessed.
- Ligand finder defaults: `ligand_distance_threshold = 0.5` (alpha = 1.5), `alpha1 = 1.1`, pruning angle 60°, beta steps from `{0.8, 0.9, ..., 2.0}` (MetalCoord's list, structures.py:898; corrected 2026-12-17 from `{1.2, ..., 2.0}`, which gives the same steps at the default threshold) strictly between alpha1 and alpha, largest first; metal neighbors within `1.3 × (r_cov + r_cov)`; candidates closer than 0.1 Å to the metal are excluded (MetalCoord's `find_neighbors(min_dist=0.1)`).
- `max_procrustes_distance = 0.3`, `max_distance_z = 4.0`; classes for CN 2 to 9 only, sandwich classes excluded.
- Correction (2026-12-17), from the user's answers after Stage 1: the site finder keeps MetalCoord's ligand set, carbon atoms included (MetalCoord lists a bidentate Glu's CD), but carbon ligands are left out of the coordination number, the polyhedron fit, the distance checks and the motif signature in `metal_coordination`, and are not donors in `metal_ligand_residues`; they stay CONTEXT atoms of the site's findings. Distance z-scores use `max(std_dev, min_distance_std_dev)` with `min_distance_std_dev = 0.05` Å, an option of `MetalCoordinationOptions` (finite, positive), because 9 MetalCoord modes have std_dev below 0.01 Å.
- Correction (2026-12-17), from the user's answers after the Task 9 fixture hand-check (spec Decisions "The axial Met of a type 1 Cu site is not distance-checked" and "A far second carboxylate oxygen does not coordinate"): (1) at a site whose motif is "type 1 (blue) Cu", Met SD ligands get no `metal_ligand_distance`; (2) a shared helper in `src/StructureHealth/metal/` returns a site's counted ligands: non-carbon ligands minus every far second carboxylate oxygen. When both CARBOXYLATE_O atoms of one residue are ligands, the farther is dropped when (d − mean) / max(std_dev, min_distance_std_dev) > max_distance_z for the nearest mode by |d − mean| among the (metal symbol, "", O) rows of `distance_modes()`, with d > mean; with no such row nothing is dropped. The helper takes max_distance_z and min_distance_std_dev as parameters (`metal_coordination` passes its options; `metal_ligand_residues` passes the `MetalCoordinationOptions` defaults 4.0 and 0.05). Counted ligands feed the CN, the fit points, the distance checks, n_waters, the motif signature's denticity and the residue donors; dropped atoms stay CONTEXT atoms. 1CLL CA 152 reads CN 7 and has no `metal_ligand_distance` on Asp131 OD2.
- Generic expectations: classes and coordination numbers at or above 5% of a metal's COD sites; distance groups need at least 30 distances.
- Residue geometry defaults: His out of plane 25°, His off axis 20°, Cys CB-SG-M 90° to 125°, carboxylate out of plane 45°, Met CG-SD-M and CE-SD-M 90° to 130°; each finding's severity defaults to INFO.
- Limits are exclusive: a finding needs the value strictly beyond its limit (Procrustes distance > `max_procrustes_distance`, z > `max_distance_z`, angle > a maximum or < a minimum); a CN equal to either end of a range is inside it.
- Default severities: `metal_site` INFO; `metal_undercoordinated`, `metal_overcoordinated`, `metal_geometry_irregular`, `metal_ligand_distance` WARNING; `metal_geometry_unexpected` INFO; `metal_ligand_disulfide`, `metal_ligand_modified` ERROR; `metal_ligand_protonated`, `metal_ligand_implausible` WARNING. Every severity is an option validated with `validate_severity`.
- Heme and Fe-S sites get no CN, polyhedron, or porphyrin-N / cluster-S distance findings.
- Header guards: `VALLIS_STRUCTUREHEALTH_SRC_METAL_<FILE>_H` for internals, `VALLIS_STRUCTUREHEALTH_ASSESSMENTS_<FILE>_H` for public headers, `VALLIS_STRUCTUREHEALTH_DATA_<FILE>_H` for data.
- C++ naming: classes and methods PascalCase, free functions lower_snake_case, enums and constants CAPITAL_SNAKE_CASE.
- `src/StructureHealth/data/metalcoord_reference.cpp` carries an MPL-2.0 notice; nothing else in the repository changes license.
- No commit carries a Co-Authored-By line or any AI attribution. Before each commit: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` reports `hits: 0`.
- Build and test commands: `cmake --build --preset local`; `ctest --test-dir build/debug --output-on-failure`; `.venv/bin/python -m pytest tests/python -q`; `bash scripts/lint_cpp.sh build/debug`; `ruff check .`; `mypy --python-executable .venv/bin/python`.
- **Merge-expected files:** `CMakeLists.txt`, `tests/cpp/StructureHealth/CMakeLists.txt`, `CHANGELOG.md`

## Review Focus

- A metal in a molecule without PDB residue data (an SDF Zn complex run through `protein_health`): its residue holds several heavy atoms, so it is a skipped multi-atom group; `metal_coordination` reports NOT_APPLICABLE without throwing. Test in Task 7.
- An atom closer than 0.1 Å to the metal (a water modeled on top of an ion): never a candidate, as in MetalCoord, so no zero-length vector reaches the angle or Procrustes code. Test in Task 4.
- Explicit hydrogens near the metal (His HD1, water H): never ligands, so hydrogenated and stripped copies of a site give the same ligand set. Test in Task 4.
- Two alternate-location copies of one metal (Zn A and Zn B): two sites, each seeing only compatible ligands, and never each other as metal neighbors. Test in Task 4.
- Many metals in one structure (a ferritin-like shell of hundreds of Fe): ligand search goes through `NeighborGrid`, never all-pairs over the molecule. Invariant in Task 4; a 200-ion molecule test checks counts.

## Grounding

- Assessment class, options struct and validation: `include/vallis/bio/StructureHealth/assessments/buried_unsatisfied_hbonds.h:1-61` and `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:36-50` (`require_positive`, `require_angle`), `:122-147` (constructor validation with `validate_severity`).
- Assess shape, NOT_APPLICABLE message, metrics, finding construction: `src/StructureHealth/assessments/ca_chirality.cpp:21-81`.
- Framework helpers: `../vallis-chem/include/vallis/chem/MolHealth/detail/common.h:13-83` (`make_atom_ref`, `residue_label`, `format_fixed`, `status_from_findings`, `validate_severity`, `altlocs_compatible`, `alternate_location`), `../vallis-chem/include/vallis/chem/MolHealth/detail/measure.h:16-66` (`coordinates`, `distance`, `angle_degrees`), `../vallis-chem/include/vallis/chem/MolHealth/detail/neighbor_grid.h:17-30` (`Vallis::MolHealth::geometry::NeighborGrid`).
- Conformer views: `src/StructureHealth/hbond/criteria.h:28-37` (`hbond::conformer_views`).
- Cyclic Jacobi diagonalization of a symmetric 3×3 matrix: `../vallis-chem/src/MolHealth/geometry/plane_fit.cpp:17-90` (private to vallis-chem; imitate, do not include).
- Generated data header and table shape: `src/StructureHealth/data/engh_huber_2001.h:1-75`, `src/StructureHealth/data/engh_huber_2001.cpp:1-30` (header comment with `// Source SHA-256:` and command block, `constexpr std::array` tables in `clang-format off`), `RowSpan` in `../vallis-chem/include/vallis/chem/MolHealth/detail/row_span.h`.
- Generator script: `scripts/generate_engh_huber.py:1-60` (docstring with usage, argparse, `GeneratorError`).
- Regeneration test with environment override and skip: `tests/python/StructureHealth/test_generate_engh_huber.py:200-235`.
- C++ test helpers and test shape: `tests/cpp/test_helpers.h` (`read_test_molecule`, `add_atom`, `find_atom`, `set_x_nan`, `delete_atom`), `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp:93-180` (defaults test, `RejectsInvalidOptions` with member pointers).
- Test target: `tests/cpp/StructureHealth/CMakeLists.txt:1-41` (source list; nlohmann_json is linked).
- Library source list: `CMakeLists.txt:133-153` (`VALLIS_BIO_SOURCES`).
- Suite wiring and tests: `src/StructureHealth/suites.cpp:35-55`, `tests/cpp/StructureHealth/test_protein_suite.cpp:84-120`.
- SWIG: `swig/StructureHealth.i:69-117` (`%shared_ptr`, `notabstract`, `STRUCTUREHEALTH_RETURN_COPY`, `%include` order).
- Python exports and tests: `python/vallis/bio/StructureHealth/__init__.py:11-55`, `tests/python/StructureHealth/test_protein_health.py:181-190` (`SUITE_CHILDREN`).
- Golden comparison: `tests/python/StructureHealth/test_cli_golden.py:43-58` (`DEFAULT_LEAVES`), `:195-222` (`assert_matches_golden`, `leaves`).
- MetalCoord sources ported: `<ccp4>/metalCoord/analysis/structures.py:895-1150` (`get_ligands`, `find_min_angle_and_update`), `<ccp4>/metalCoord/correspondense/procrustes.py:225-330` (`norm`, `preshape`, `frobenius_distance`, `procrustes_fit`), `<ccp4>/metalCoord/analysis/cluster.py` (`modes`), where `<ccp4>` is `/Users/johnss51/Applications/ccp4-9/Frameworks/Python.framework/Versions/3.9/lib/python3.9/site-packages`.
- none: no existing pattern for a 3×3 SVD in vallis-bio.

---

## Stage 1: Reference data and fixtures

### Task 1: PDB fixtures and the MetalCoord reference TSV

**Risk tier:** high — a new script whose output (the reference TSV) later tests trust.

**Depends on:** none

**Files:**
- Create: `tests/data/3KS3.pdb`, `tests/data/1AAY.pdb`, `tests/data/1IRO.pdb`, `tests/data/1CLL.pdb`, `tests/data/1PLC.pdb`, `tests/data/5P21.pdb`, `tests/data/2FDN.pdb`
- Create: `scripts/generate_metalcoord_fixtures.py`
- Create: `tests/data/metalcoord_reference.tsv`
- Create: `tests/python/StructureHealth/test_generate_metalcoord_fixtures.py`

**Interfaces:**
- Produces: `tests/data/metalcoord_reference.tsv`, tab-separated, `#` header comment lines first, then a header row `fixture	chain	residue_name	residue_number	insert_code	alt_loc	metal_atom	ligands	coordination	initial_coordination	best_class	procrustes	cleaned`, then one row per MetalCoord site. `ligands` is a `;`-joined list of `chain:residue_name:residue_number:insert_code:atom_name:alt_loc` sorted lexicographically; `insert_code` and `alt_loc` are empty strings when blank; `initial_coordination` is the candidate count MetalCoord logged before `clean_the_farthest`; `cleaned` is `1` when `coordination` is below `initial_coordination`, else `0`.
- Header comment lines: `# MetalCoord version: 0.2.7`, `# Command: metalCoord --no-progress stats -l <residue> -p <fixture> -o <json> -d 0.5 -t 0.3`, and one `# SHA-256 <fixture file name>: <hex>` line per fixture, in fixture-name order.
- Produces: script CLI `ccp4-python scripts/generate_metalcoord_fixtures.py <tests/data dir> <output tsv>`.

**Mirror:** `scripts/generate_engh_huber.py:1-60` (docstring with usage, argparse, `GeneratorError`)

Assumption: each fixture holds the site named in the spec (3KS3 Zn His3, 1AAY Zn Cys2His2, 1IRO Fe Cys4, 1CLL EF-hand Ca, 1PLC type 1 Cu, 5P21 Mg, 2FDN Fe4S4), validate via Step 2 of this task, before Task 5.

- [ ] **Step 1: Download the seven fixtures**

Download each from `https://files.rcsb.org/download/<ID>.pdb` into `tests/data/` (the sandbox may need `files.rcsb.org` allowed). Keep the files unmodified.

- [ ] **Step 2: Validate the fixture assumption**

Run MetalCoord once per distinct metal residue name in the fixture (ZN, FE, CA, CU, MG, HEM, SF4; `-l` selects every residue of that name) with `/Users/johnss51/Applications/ccp4-9/bin/ccp4-python -c "import sys; sys.argv=['metalCoord','--no-progress','stats','-l','<RES>','-p','tests/data/<ID>.pdb','-o','$TMPDIR/<ID>-<RES>.json','-d','0.5','-t','0.3']; from metalCoord.run import main_func; main_func()"`.
Expected: each fixture reports at least one site of its motif's metal with the protein donors the spec names (for example 3KS3 ZN with three HIS NE2/ND1 plus a water O). If an entry fails, replace it with another PDB entry of the same motif, record the replacement as a correction paragraph under this task, and use the new ID everywhere below.

- [ ] **Step 3: Write the failing tests in `test_generate_metalcoord_fixtures.py`**

```python
def test_header_records_version_command_and_digests() -> None:
    lines = header_lines(TSV)                      # leading '#' lines
    assert "# MetalCoord version: 0.2.7" in lines
    assert any(line.startswith("# Command: metalCoord --no-progress stats") and "-d 0.5 -t 0.3" in line for line in lines)
    for fixture in FIXTURES:                       # the eight file names incl. 1A6M.pdb
        assert f"# SHA-256 {fixture}: {sha256(DATA / fixture)}" in lines

def test_every_fixture_has_a_site() -> None:
    rows = read_rows(TSV)
    assert {row["fixture"] for row in rows} == set(FIXTURES)

def test_1a6m_heme_site_matches_the_design_run() -> None:
    row = only(read_rows(TSV), fixture="1A6M.pdb", residue_name="HEM")
    assert row["coordination"] == "6"
    assert row["best_class"] == "octahedral"
    assert abs(float(row["procrustes"]) - 0.044) <= 0.001
    assert "A:HIS:93::NE2:" in row["ligands"].split(";")

def test_regeneration_reproduces_the_committed_tsv(tmp_path: Path) -> None:
    python = ccp4_python()   # VALLIS_STRUCTUREHEALTH_CCP4_PYTHON, else ~/Applications/ccp4-9/bin/ccp4-python, else skip
    ...  # run the script into tmp_path; assert the output equals TSV byte for byte
```

`ccp4_python()` fails (does not skip) when `VALLIS_STRUCTUREHEALTH_CCP4_PYTHON` names a missing file, as `test_generate_engh_huber.py:200-215` does for its CIF.

- [ ] **Step 4: Run the tests to verify they fail**

Run: `.venv/bin/python -m pytest tests/python/StructureHealth/test_generate_metalcoord_fixtures.py -v`
Expected: FAIL (the TSV does not exist).

- [ ] **Step 5: Implement `scripts/generate_metalcoord_fixtures.py`**

For each fixture in sorted order and each distinct name of a residue holding a scoped metal (found by reading the file with `gemmi`), run MetalCoord's `main_func` in-process once with the Step 2 arguments (`-l` selects every residue of that name), read the JSON, and for each reported metal site, identified by chain, residue number, insertion code, metal atom name and alt_loc and emitted exactly once, take the `ligands` entry with the smallest `procrustes` (ties: first in the report). Ligand atoms are the entry's `base` atoms plus any `pdb` or extra-ligand atoms the entry lists. `initial_coordination` is the count MetalCoord logs for that metal before cleaning (capture its logger output; when no cleaning happened it equals `coordination`), and `cleaned` follows from the two. Write rows sorted by fixture, chain, residue number, metal atom, alt_loc.

- [ ] **Step 6: Generate the TSV and run the tests**

Run: `/Users/johnss51/Applications/ccp4-9/bin/ccp4-python scripts/generate_metalcoord_fixtures.py tests/data tests/data/metalcoord_reference.tsv` then the Step 4 command.
Expected: PASS (regeneration test passes here because CCP4 is installed).

- [ ] **Step 7: Commit**

```bash
git add tests/data/*.pdb tests/data/metalcoord_reference.tsv scripts/generate_metalcoord_fixtures.py tests/python/StructureHealth/test_generate_metalcoord_fixtures.py
git commit -m "test: add metal-site fixtures and MetalCoord reference results"
```

### Task 2: Generated MetalCoord reference table

**Risk tier:** high — a new generator whose output (the reference table) every later check trusts.

**Depends on:** none

**Files:**
- Create: `scripts/generate_metal_coordination.py`
- Create: `src/StructureHealth/data/metalcoord_reference.h`
- Create (generated): `src/StructureHealth/data/metalcoord_reference.cpp`
- Create: `tests/cpp/StructureHealth/test_metalcoord_reference.cpp`
- Create: `tests/python/StructureHealth/test_generate_metal_coordination.py`
- Modify: `CMakeLists.txt:133-153` (add the .cpp to `VALLIS_BIO_SOURCES`)
- Modify: `tests/cpp/StructureHealth/CMakeLists.txt:1-20`
- Modify: `README.md` (license section: this one file is MPL-2.0, the rest MIT)

**Interfaces:**
- Produces, in `namespace Vallis::StructureHealth::data` (header includes `row_span.h`, `using Vallis::MolHealth::data::RowSpan;` as `engh_huber_2001.h` does):

```cpp
struct IdealClassPoint { const char* class_name; int coordination; int index; double x; double y; double z; };
// index 0 is the metal; rows in ideal.csv order; CN 2-9, no sandwich classes.
struct DistanceMode { const char* metal; const char* class_name; const char* ligand_element;
                      int mode; double mean; double std_dev; int count; };
// class_name "" for the (metal, element) level; ligand elements N, O, S, Cl, Br, I; modes in increasing mean; count = distances in the group.
struct GenericClass { const char* metal; const char* class_name; int coordination; double fraction; };
// classes with fraction >= 0.05 of the metal's COD sites; scoped metals; CN 2-9 and no sandwich classes.
struct GenericCoordination { const char* metal; int coordination; double fraction; };
// coordination numbers with fraction >= 0.05 of the metal's COD sites, judged independently of classes; CN 2-9 only.
struct CovalentRadius { const char* element; double radius; };   // every element gemmi defines: any non-H atom can be a candidate
RowSpan<IdealClassPoint> ideal_class_points();
RowSpan<DistanceMode> distance_modes();
RowSpan<GenericClass> generic_classes();
RowSpan<GenericCoordination> generic_coordinations();
RowSpan<CovalentRadius> covalent_radii();
const char* metalcoord_version();   // "0.2.7"
```

- Element symbols use MetalCoord's capitalization ("Zn", "N").
- Script CLI: `ccp4-python scripts/generate_metal_coordination.py <metalCoord data dir> <output .cpp>`.

**Mirror:** `scripts/generate_engh_huber.py:1-60` and `src/StructureHealth/data/engh_huber_2001.cpp:1-30` (header comment, command block, tables)

- [ ] **Step 1: Write the failing C++ test `test_metalcoord_reference.cpp`**

```cpp
TEST(MetalCoordReference, VersionIs027) { EXPECT_STREQ(data::metalcoord_version(), "0.2.7"); }
TEST(MetalCoordReference, IdealClassesCoverCn2To9WithoutSandwiches) {
    // every class: points with index 0..coordination, index 0 at the origin within 1e-9
    // coordinations seen == {2,...,9}; no class_name starts with "sandwich"
    // "tetrahedral" has coordination 4, "pentagonal-bipyramid" 7, "tricapped-trigonal-prismatic" 9
}
TEST(MetalCoordReference, GemmiRadii) {
    // Zn 1.22, N 0.71, O 0.66, S 1.05, Fe 1.32, Cu 1.32, Ca 1.76, Na 1.66, K 2.03, Mg 1.41, C 0.76 (each within 1e-6)
}
TEST(MetalCoordReference, ZincGenericClassesAtOrAboveFivePercent) {
    // Zn rows are exactly {tetrahedral, octahedral, trigonal-bipyramid, square-pyramid}; trigonal-pyramid absent; every fraction >= 0.05
}
TEST(MetalCoordReference, GenericExpectationsStayInsideCn2To9) {
    // every generic_classes() row: class_name does not start with "sandwich", coordination in 2..9
    // every generic_coordinations() row: coordination in 2..9, fraction >= 0.05
    // every scoped metal (Na K Mg Ca Mn Fe Co Ni Cu Zn) has at least one row in each table
    // Fe: generic classes {octahedral, tetrahedral} (sandwich_5_5 at 27% excluded); coordinations {4, 5, 6} (CN 10 excluded)
}
TEST(MetalCoordReference, GenericCoordinationsAreIndependentOfClasses) {
    // Mg coordinations == {4, 5, 6} although no Mg CN 5 class reaches 5%; Zn coordinations == {4, 5, 6}
}
TEST(MetalCoordReference, DistanceModesAreOrderedAndCounted) {
    // every row: count >= 30, std_dev > 0, mean in (1.0, 3.5); within one (metal, class, element) group modes are 0..n-1 with increasing mean
    // a Zn / "" / N row and a Zn / "tetrahedral" / S row exist
}
```

Add `test_metalcoord_reference.cpp` to the test target.

- [ ] **Step 2: Write the failing Python test `test_generate_metal_coordination.py`**

```python
def test_header_lines() -> None:
    text = TABLE.read_text(encoding="utf-8")
    assert "Generated by scripts/generate_metal_coordination.py. Do not edit by hand." in text
    assert "This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0." in text
    assert re.search(r"^// MetalCoord version: 0\.2\.7$", text, re.MULTILINE)
    assert re.search(r"^// gemmi version: \S+$", text, re.MULTILINE)
    assert re.search(r"^// Source SHA-256 ideal\.csv: [0-9a-f]{64}$", text, re.MULTILINE)
    assert re.search(r"^// Source SHA-256 classes\.zip: [0-9a-f]{64}$", text, re.MULTILINE)

def test_table_fits_the_column_limit() -> None:
    assert [l for l in TABLE.read_text(encoding="utf-8").splitlines() if len(l) > 100] == []

def test_regeneration_reproduces_the_committed_table(tmp_path: Path) -> None:
    # ccp4_python() as in Task 1; skip also when the installed data's digests differ from the header
    ...  # generate into tmp_path and compare byte for byte
```

- [ ] **Step 3: Run both tests to verify they fail**

Run: `cmake --build --preset local` (expected: link or compile failure for the missing table) and `.venv/bin/python -m pytest tests/python/StructureHealth/test_generate_metal_coordination.py -v` (expected: FAIL, file missing).

- [ ] **Step 4: Write `metalcoord_reference.h` and implement the generator**

The generator reads `ideal.csv` and `classes.zip` (member `classes.csv`). Ideal points: one row per class point, in file order, skipping classes whose name starts with `sandwich` or whose point count minus one is outside 2..9. Sites in `classes.csv` are keyed by (`Metal`, `File`); a site's class and coordination come from its rows. Distance groups: for each scoped metal and each ligand element in N, O, S, Cl, Br, I, for each (`Class`, `Ligand`) and each `Ligand` alone, the `Distance` values; groups under 30 are dropped; `metalCoord.analysis.cluster.modes(np.array(dists))` gives means and standard deviations. Generic classes: per scoped metal, the fraction of its sites (all its sites as denominator) in each class, kept at >= 0.05, then dropping sandwich classes and classes with CN outside 2..9. Generic coordinations: per scoped metal, the fraction of its sites with each `Coordination`, kept at >= 0.05, then dropping CN outside 2..9. Radii: `gemmi.Element(symbol).covalent_r` for every element gemmi defines (atomic numbers 1-118). Floats written with `repr`-stable formatting (`f"{value:.6f}"`) so output is byte-stable. Header: description line, the MPL-2.0 notice (`// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.`, wrapped to 100 columns), the version and digest lines from Step 2, the reference `Babai, K. et al. (2024). MetalCoord. Acta Cryst. D80.` (wrap to 100 columns), and a command block. Tables are `constexpr std::array` in `clang-format off` regions.

- [ ] **Step 5: Generate the table**

Run: `/Users/johnss51/Applications/ccp4-9/bin/ccp4-python scripts/generate_metal_coordination.py /Users/johnss51/Applications/ccp4-9/Frameworks/Python.framework/Versions/3.9/lib/python3.9/site-packages/metalCoord/data src/StructureHealth/data/metalcoord_reference.cpp`
Expected: exit 0; file written.

- [ ] **Step 6: Add the source to `VALLIS_BIO_SOURCES`, build, and run the tests**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalCoordReference` and the Step 3 pytest command.
Expected: PASS.

- [ ] **Step 7: Add the README license note**

In README's license section: `src/StructureHealth/data/metalcoord_reference.cpp` is generated from MetalCoord's data and gemmi's radii and is licensed under MPL-2.0; everything else is MIT.

- [ ] **Step 8: Commit**

```bash
git add scripts/generate_metal_coordination.py src/StructureHealth/data/metalcoord_reference.h src/StructureHealth/data/metalcoord_reference.cpp tests/cpp/StructureHealth/test_metalcoord_reference.cpp tests/python/StructureHealth/test_generate_metal_coordination.py CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt README.md
git commit -m "feat: generate metal coordination reference data from MetalCoord"
```

### Task 3: Stage 1 verification

**Risk tier:** low — runs the existing suites; no code.

**Depends on:** Task 1, Task 2

- [ ] **Step 1: Run every check**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure && .venv/bin/python -m pytest tests/python -q && ruff check . && mypy --python-executable .venv/bin/python && bash scripts/lint_cpp.sh build/debug`
Expected: all pass; no new skips other than those that need absent tools.

---

## Stage 2: Site finding and polyhedra

### Task 4: Metal site finder and donor typing

**Risk tier:** standard — new module that ports MetalCoord's ligand finder.

**Depends on:** Task 2, Task 3

**Files:**
- Create: `src/StructureHealth/metal/sites.h`, `src/StructureHealth/metal/sites.cpp`
- Create: `tests/cpp/StructureHealth/test_metal_sites.cpp`
- Modify: `CMakeLists.txt:133-153`, `tests/cpp/StructureHealth/CMakeLists.txt:1-20`

**Interfaces:**
- Consumes: `data::covalent_radii()` (Task 2); `hbond::conformer_views`; `Vallis::MolHealth::geometry::NeighborGrid` (`neighbor_grid.h`); `alternate_location`, `altlocs_compatible`, `trimmed_atom_name`, `is_standard_amino_acid` from `common.h`.
- Produces, in `namespace Vallis::StructureHealth::metal`:

```cpp
enum class DonorType { CYS_S, HIS_N, CARBOXYLATE_O, AMIDE_O, HYDROXYL_O, BACKBONE_O, BACKBONE_N,
                       MET_S, PORPHYRIN_N, CLUSTER_S, WATER_O, IMPLAUSIBLE, OTHER };
enum class SiteKind { ION, HEME, IRON_SULFUR };
struct Ligand { const OEChem::OEAtomBase* atom; DonorType type; double distance; double k; };
struct MetalSite {
    const OEChem::OEAtomBase* metal;
    char view;                                   // ' ' for the blank view
    SiteKind kind;
    std::vector<Ligand> ligands;                 // ascending distance, ties by atom index
    std::vector<const OEChem::OEAtomBase*> metal_neighbors;
};
struct SiteSearch { std::vector<MetalSite> sites; std::size_t n_metals = 0; std::size_t n_skipped_cofactor = 0; };
bool is_scoped_metal(unsigned int atomic_number);
double covalent_radius(unsigned int atomic_number);          // throws std::out_of_range when absent
DonorType donor_type(const OEChem::OEAtomBase* atom, unsigned int metal_atomic_number);
SiteSearch find_sites(const OEChem::OEMolBase& mol, double ligand_distance_threshold);
```

- Sites are ordered by metal atom index, then view.
- `find_sites` uses one `MolHealth::geometry::NeighborGrid` over all non-hydrogen atoms with finite coordinates; no all-pairs loop over the molecule.

**Mirror:** `src/StructureHealth/hbond/polar_atoms.cpp` (typing atoms by residue and atom name), `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:220-240` (grid of partners)

- [ ] **Step 1: Write the failing tests in `test_metal_sites.cpp`**

Build molecules with `add_atom` (a ZN residue with one atom, plus ligands placed along axes at chosen k values; r_cov Zn 1.22, O 0.66, so k = d / 1.88 for Zn-O).

```cpp
TEST(MetalSites, DefiniteLigandAtExactlyAlpha1)        // O at d = 1.1*1.88: in ligands
TEST(MetalSites, CandidateAtAlphaIsExcluded)          // O at d = 1.5*1.88: not a ligand
TEST(MetalSites, CloseAtomUnderPointOneAngstromIsExcluded)   // O at 0.05 A: not a ligand, no throw
TEST(MetalSites, TentativeWithin60DegreesOfCloserLigandIsPruned)
    // O1 at k=1.0 on +x; O2 at k=1.35, 45 deg from O1: ligands == {O1}
TEST(MetalSites, TentativeBeyond60DegreesIsKept)
    // O2 at k=1.35, 90 deg from O1: ligands == {O1, O2}
TEST(MetalSites, DefinitePairWithin60StillTriggersTentativeCheck)
    // O1,O2 definite (k=1.0) 50 deg apart; O3 tentative k=1.35 at 70 deg from both: O3 removed (MetalCoord order)
TEST(MetalSites, HydrogensAreNeverLigands)            // H at 1.0 A and a stripped copy give the same ligand set
TEST(MetalSites, SurvivingCarbonIsTypedOther)
TEST(MetalSites, OtherMetalsAreNeighborsNotLigands)   // Fe at 2.7 A from Fe in an SF4 residue: in metal_neighbors only
TEST(MetalSites, DonorTypes)                          // one EXPECT per row of the spec's donor table, incl. OXT -> CARBOXYLATE_O,
                                                      // Lys NZ -> IMPLAUSIBLE, backbone N -> BACKBONE_N for Cu and Ni, IMPLAUSIBLE for Zn
TEST(MetalSites, AlternateLocationsAreNeverMixed)     // His NE2 altloc A and B: two sites, each with one of them
TEST(MetalSites, AltlocCopiesOfOneMetalAreSeparateSites)  // Zn A and Zn B 0.5 A apart: two sites; neither in the other's metal_neighbors
TEST(MetalSites, NonFiniteCoordinatesSkipped)         // NaN ligand not a ligand; NaN metal not a site and not in n_metals
TEST(MetalSites, ExplicitMetalBondDoesNotChangeTheSite)   // same ligands with and without mol.NewBond(zn, ne2)
TEST(MetalSites, KindsAndSkippedCofactors)            // ZN ion -> ION; FE in HEM -> HEME; FE in SF4 -> IRON_SULFUR; CO in B12 -> n_skipped_cofactor 1
TEST(MetalSites, ManyIons)                            // 200 Zn ions each with 4 waters: 200 sites, each 4 ligands
TEST(MetalSites, Myoglobin)                           // 1A6M: one HEME site, ligands NA NB NC ND (PORPHYRIN_N), HIS 93 NE2 (HIS_N), OXY O1
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local`
Expected: compile failure (`metal/sites.h` missing).

- [ ] **Step 3: Implement `sites.h` / `sites.cpp`**

Port `get_ligands` normal mode exactly as the spec's Site finding section states (steps 1-4, including step 3 a-d). `alpha = floor((1 + threshold) * 10) / 10`; `alpha1 = 1.1`, lowered to `round(alpha - 0.2, 1)` when `1.1 > alpha - 0.1`. Views: `hbond::conformer_views({metal}, candidates_within_alpha)`; in a view, a candidate is used when `altlocs_compatible(view, its code)`. Angles at the metal via `MolHealth::geometry::angle_degrees`. Single-atom residue = the metal is the residue's only non-hydrogen atom.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalSites`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/StructureHealth/metal/sites.h src/StructureHealth/metal/sites.cpp tests/cpp/StructureHealth/test_metal_sites.cpp CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt
git commit -m "feat: find metal sites with MetalCoord's ligand finder"
```

### Task 5: Procrustes fit against ideal polyhedra

**Risk tier:** standard — numerical port whose output decides findings.

**Depends on:** Task 2, Task 3

**Files:**
- Create: `src/StructureHealth/metal/linalg.h`, `src/StructureHealth/metal/linalg.cpp`
- Create: `src/StructureHealth/metal/polyhedra.h`, `src/StructureHealth/metal/polyhedra.cpp`
- Create: `tests/cpp/StructureHealth/test_metal_polyhedra.cpp`
- Modify: `CMakeLists.txt:133-153`, `tests/cpp/StructureHealth/CMakeLists.txt:1-20`

**Interfaces:**
- Consumes: `data::ideal_class_points()` (Task 2).
- Produces, in `namespace Vallis::StructureHealth::metal`:

```cpp
using Point = std::array<double, 3>;
using Matrix3 = std::array<std::array<double, 3>, 3>;
struct Svd3 { Matrix3 u; std::array<double, 3> s; Matrix3 v; };   // m = u * diag(s) * v^T, s descending, u and v orthogonal
Svd3 svd3(const Matrix3& m);
double procrustes_distance(const std::vector<Point>& ideal, const std::vector<Point>& observed);
struct ClassFit { std::string class_name; double distance; };
std::optional<ClassFit> best_fit(const std::vector<Point>& observed);   // observed[0] is the metal
```

- `procrustes_distance` is MetalCoord's `procrustes_fit` + `frobenius_distance` for one assignment, both inputs metal first and already metal-centered: with A = ideal, B = observed, M = AᵀB = U S Vᵀ, R = U Vᵀ (no reflection correction, as numpy's `v @ wt`), c = tr(Rᵀ AᵀB) / tr(AᵀA), approx = c·A·R, result = ‖preshape(approx) − preshape(B)‖_F, where preshape(X) = H·X / ‖H·X‖_F and H is `scipy.linalg.helmert(n)` (rows k = 0..n−2: entries 0..k equal 1/√((k+1)(k+2)), entry k+1 equals −(k+1)/√((k+1)(k+2)), rest 0).
- `best_fit` centers both point sets on their first point, tries every class with coordination equal to `observed.size() - 1`, minimizes over all permutations of observed ligands onto ideal positions 1..n with the metal fixed, and returns the smallest distance; ties go to the class earlier in `ideal_class_points()`. Returns `std::nullopt` when the ligand count is below 2 or above 9.
- `svd3` via cyclic Jacobi on MᵀM for V and s² (descending); u columns = M·vᵢ / sᵢ for sᵢ > 1e-12, completed to an orthonormal right-handed basis by Gram-Schmidt / cross product otherwise.

**Mirror:** `../vallis-chem/src/MolHealth/geometry/plane_fit.cpp:17-90` (cyclic Jacobi)

Assumption: when MᵀM is rank-deficient (planar or linear sites), the completed singular vectors give the same distance as numpy within the reference tolerance, validate via `test_metal_reference.cpp` in Task 6, before Task 8.

- [ ] **Step 1: Write the failing tests in `test_metal_polyhedra.cpp`**

```cpp
TEST(Svd3, ReconstructsRandomMatrices)        // 20 fixed-seed matrices: |u diag(s) v^T - m| < 1e-10; u,v orthogonal; s descending >= 0
TEST(Svd3, RankDeficientMatrix)               // m with a zero row: reconstruction < 1e-10, s[2] < 1e-12
TEST(Procrustes, IdealClassFitsItself)        // every class in ideal_class_points(): procrustes_distance(c, c) < 1e-9
TEST(Procrustes, RotatedPermutedScaledCopy)   // tetrahedral and octahedral, rotated 37 deg about (1,2,3), ligands shuffled, scaled 2.1:
                                              // best_fit gives that class with distance < 1e-6
TEST(Procrustes, NoiseKeepsTheClass)          // octahedral with fixed 0.05 A perturbations: best class octahedral, distance < 0.1
TEST(Procrustes, TetrahedronIsNotSquarePlanar)
TEST(Procrustes, NoFitOutsideCn2To9)          // 0, 1 and 10 ligands: nullopt
TEST(Procrustes, MatchesMetalCoordOnMyoglobinHeme)
    // 1A6M FE with NA NB NC ND, HIS 93 NE2, OXY O1 (coordinates read from the file): best class octahedral, |distance - 0.044| <= 0.005
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local`
Expected: compile failure.

- [ ] **Step 3: Implement `linalg` and `polyhedra`**

Permutations via `std::next_permutation` over ligand indices 1..n.

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R "Svd3|Procrustes"`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/StructureHealth/metal/linalg.* src/StructureHealth/metal/polyhedra.* tests/cpp/StructureHealth/test_metal_polyhedra.cpp CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt
git commit -m "feat: fit metal sites to MetalCoord's ideal polyhedra"
```

### Task 6: Reference comparison with MetalCoord

**Risk tier:** standard — may require fixes in Tasks 4 and 5 code to reach parity.

**Depends on:** Task 1, Task 4, Task 5

**Files:**
- Create: `tests/cpp/StructureHealth/test_metal_reference.cpp`
- Modify: `tests/cpp/StructureHealth/CMakeLists.txt:1-20`
- Modify, only if a parity bug is found: `src/StructureHealth/metal/sites.cpp`, `src/StructureHealth/metal/polyhedra.cpp`

**Interfaces:**
- Consumes: `tests/data/metalcoord_reference.tsv` (Task 1), `metal::find_sites` (Task 4), `metal::best_fit` (Task 5).

- [ ] **Step 1: Write the test**

```cpp
TEST(MetalReference, AgreesWithMetalCoord) {
    // for each TSV row (skip '#' lines and the header): read the fixture, find_sites(mol, 0.5),
    // pick the site whose metal matches chain/residue/number/insert/atom and whose view matches alt_loc;
    // cleaned == 0: EXPECT the sorted ligand keys equal the row's ligands; EXPECT ligands.size() == coordination;
    //   when best_class is non-empty: best_fit(metal + every finder ligand, carbons included, as MetalCoord fits them)
    //   has class_name == best_class and distance in [procrustes - 0.02, procrustes + 0.005];
    //   an empty best_class (procrustes -1.000) means MetalCoord listed no non-sandwich class: check ligands and CN only
    //   (1CLL CA 149 and CA 152). Never assert which side of 0.3 a distance falls (1CLL CA 150 is 0.299)
    // cleaned == 1: EXPECT ligands.size() == initial_coordination and best_fit has a value with distance > 0.3
    //   (the metal_geometry_irregular condition; Task 9's MetricsOnFixtures checks the finding itself)
    // SCOPED_TRACE with fixture and metal on every row
}
```

- [ ] **Step 2: Run it**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalReference`
Expected: PASS. A failure is a parity bug: compare the failing site with MetalCoord's JSON (regenerate with the Task 1 Step 2 command), fix `sites.cpp` or `polyhedra.cpp` against the cited MetalCoord source, and add a unit test to Task 4's or Task 5's test file that reproduces the case. If the difference comes from rank-deficient SVD completion (the Task 5 Assumption), stop and surface it to your human partner.

- [ ] **Step 3: Commit**

```bash
git add tests/cpp/StructureHealth/test_metal_reference.cpp tests/cpp/StructureHealth/CMakeLists.txt src/StructureHealth/metal
git commit -m "test: compare metal sites and polyhedra with MetalCoord"
```

### Task 7: Stage 2 verification

**Risk tier:** low — runs the existing suites; no code.

**Depends on:** Task 6

- [ ] **Step 1: Run every check**

Run: the Task 3 Step 1 command.
Expected: all pass.

---

## Stage 3: Motifs and `metal_coordination`

### Task 8: Motif table and expectations

**Risk tier:** standard — categorical rules that decide which expectations apply.

**Depends on:** Task 4, Task 7

**Files:**
- Create: `src/StructureHealth/metal/motifs.h`, `src/StructureHealth/metal/motifs.cpp`
- Create: `tests/cpp/StructureHealth/test_metal_motifs.cpp`
- Modify: `CMakeLists.txt:133-153`, `tests/cpp/StructureHealth/CMakeLists.txt:1-20`

**Interfaces:**
- Consumes: `metal::MetalSite`, `metal::DonorType` (Task 4); `data::generic_classes()`, `data::generic_coordinations()` (Task 2); `MolHealth::StructureContext::GetResidues()`.
- Produces, in `namespace Vallis::StructureHealth::metal`:

```cpp
struct SignatureEntry { const OEChem::OEAtomBase* first_atom; DonorType type; int denticity; };
std::vector<SignatureEntry> signature(const MetalSite& site);   // one entry per distinct (residue, donor type); excludes WATER_O and OTHER
struct Expectation {
    std::string motif;                 // table name, or "" when generic
    int min_cn;                        // generic with no data: 0
    int max_cn;                        // generic with no data: std::numeric_limits<int>::max()
    std::vector<std::string> classes;  // empty means no class expectation
};
Expectation expectation_for(const MetalSite& site, const MolHealth::StructureContext& ctx);
```

- Motif names, metals, signatures, CN ranges and classes are exactly the spec's motif table rows (including "rubredoxin Fe Cys4"), tried in table order, each row's source cited in a comment; "optionally +" rows allow only the listed extra entries; every other row requires the signature exactly. A signature with an `IMPLAUSIBLE` entry matches no row.
- EF-hand: residues from `ctx.GetResidues()` order; all protein donor residues in one chain within 12 consecutive residues of that chain's order; at least four protein O ligand atoms; the last donor residue in that order is Asp or Glu with `CARBOXYLATE_O` denticity 2.
- Generic: `min_cn`/`max_cn` are the smallest/largest coordination among the metal's `generic_coordinations()` rows; `classes` are the class names of its `generic_classes()` rows.

- [ ] **Step 1: Write the failing tests in `test_metal_motifs.cpp`**

Build `MetalSite` values directly (synthetic atoms from small molecules) or from fixtures:

```cpp
TEST(MetalMotifs, OneTestPerRow)                  // for each of the 17 rows: a matching site gives that motif name, CN range, classes
TEST(MetalMotifs, FirstMatchOrder)                // Fe porphyrin + His -> "heme, proximal His", not generic
TEST(MetalMotifs, WatersNotInSignature)           // Zn His3 + water and Zn His3 alone both -> "Zn catalytic His3"
TEST(MetalMotifs, BidentateAspCountsOnce)         // OD1+OD2 of one Asp: one CARBOXYLATE_O entry with denticity 2
TEST(MetalMotifs, SideChainAndBackboneOfOneResidue)   // Asp OD1 + Asp O: two entries
TEST(MetalMotifs, ImplausibleMatchesNoRow)        // Zn Cys3 + Lys NZ -> motif ""
TEST(MetalMotifs, OptionalExtrasOnlyFromTheList)  // Cu His2 Cys Met -> type 1; Cu His2 Cys Ser OG -> ""
TEST(MetalMotifs, EfHandWindow)                   // donors spanning 12 residues -> EF-hand; spanning 13 -> "";
                                                  // an insertion-code residue inside the window counts as one residue
TEST(MetalMotifs, EfHandNeedsBidentateLastResidue)
TEST(MetalMotifs, GenericFallback)                // Zn His Cys Ser: motif "", min_cn 4, max_cn 6, classes == Zn generic set;
                                                  // a Mg site: min_cn 4, max_cn 6 (from generic_coordinations, not from classes)
TEST(MetalMotifs, Fixtures)                       // 3KS3 Zn -> "Zn catalytic His3"; 1AAY Zn -> "Zn finger Cys2His2"; 1IRO Fe -> "rubredoxin Fe Cys4";
                                                  // 1CLL Ca (each) -> "EF-hand Ca"; 1PLC Cu -> "type 1 (blue) Cu"; 2FDN Fe -> "Fe-S cluster, Cys"; 1A6M -> "heme, proximal His"
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local`
Expected: compile failure.

- [ ] **Step 3: Implement `motifs.h` / `motifs.cpp`**

- [ ] **Step 4: Run the tests to verify they pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalMotifs`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add src/StructureHealth/metal/motifs.* tests/cpp/StructureHealth/test_metal_motifs.cpp CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt
git commit -m "feat: classify metal sites by coordination motif"
```

### Task 9: `MetalCoordinationAssessment`

**Risk tier:** standard — new public assessment.

**Depends on:** Task 5, Task 8

**Files:**
- Create: `include/vallis/bio/StructureHealth/assessments/metal_coordination.h`
- Create: `src/StructureHealth/assessments/metal_coordination.cpp`
- Create: `tests/cpp/StructureHealth/test_metal_coordination.cpp`
- Modify: `CMakeLists.txt:133-153`, `tests/cpp/StructureHealth/CMakeLists.txt:1-20`

**Interfaces:**
- Consumes: `metal::find_sites`, `metal::best_fit`, `metal::expectation_for`, `data::distance_modes()`.
- Produces, in `namespace Vallis::StructureHealth`: `struct MetalCoordinationOptions` exactly as in the spec (`ligand_distance_threshold = 0.5`, `max_procrustes_distance = 0.3`, `max_distance_z = 4.0`, `min_distance_std_dev = 0.05` (per the Global Constraints correction), `coordination_number_severity`, `geometry_irregular_severity`, `geometry_unexpected_severity`, `distance_severity`), and `class MetalCoordinationAssessment : public Vallis::MolHealth::Assessment` with `explicit MetalCoordinationAssessment(const MetalCoordinationOptions& = {})`, `const MetalCoordinationOptions& GetOptions() const`, `GetName()` returning `"metal_coordination"`, `GetDescription()` returning `"Names metal-site coordination motifs and reports coordination numbers, polyhedra, and metal-ligand distances that depart from MetalCoord's reference data."`, and `Assess(const StructureContext&)`.
- Finding messages, with `L` = `residue_label(make_atom_ref(metal)) + " " + metal atom name`, `M` = motif name or `no recognized motif`:
  - `metal_site`: `L + ": " + M + ", CN " + n + ", " + class + " (Procrustes " + format_fixed(d, 3) + ")"`, or `L + ": " + M + ", CN " + n + ", no polyhedron fitted"`.
  - `metal_undercoordinated` / `metal_overcoordinated`: `L + ": CN " + n + " is below|above the expected " + min + "-" + max + " for " + (M or the metal symbol + " (generic)")`; a metal with no ligands reads `L + ": no ligands found"`.
  - `metal_geometry_irregular`: `L + ": no polyhedron for CN " + n + " fits within Procrustes " + format_fixed(max, 2) + " (best " + class + ", " + format_fixed(d, 3) + ")"`.
  - `metal_geometry_unexpected`: `L + ": " + class + " is not expected for " + M`.
  - `metal_ligand_distance`: `L + "-" + atom_path({make_atom_ref(ligand)}) + " distance " + format_fixed(d, 2) + " A is " + format_fixed(z, 1) + " sigma from " + format_fixed(mean, 2) + " A"`; `observed` = distance, `expected` = nearest mode mean, `deviation` = z.
- Every finding is `FindingKind::GROUP`; the metal is SUBJECT and the ligands CONTEXT, and in `metal_ligand_distance` the ligand at fault is SUBJECT as well. `n_undercoordinated` to `n_geometry_unexpected` count sites with that finding; `n_distance_outliers` counts findings.
- Metrics in this order: `n_metals`, `n_sites`, `n_skipped_cofactor`, `n_motif_matched`, `n_undercoordinated`, `n_overcoordinated`, `n_geometry_irregular`, `n_geometry_unexpected`, `n_distance_outliers`.

**Mirror:** `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:122-147` (option validation), `src/StructureHealth/assessments/ca_chirality.cpp:21-81` (Assess), `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp:93-180` (option tests)

- [ ] **Step 1: Write the failing tests in `test_metal_coordination.cpp`**

```cpp
TEST(MetalCoordinationAssessment, DefaultsAndName)          // each default value; GetName() == "metal_coordination"
TEST(MetalCoordinationAssessment, RejectsInvalidOptions)    // threshold NaN, inf, 0, -0.1, 1.01; max_procrustes_distance and max_distance_z NaN, inf, 0, -1;
                                                            // each severity static_cast<Severity>(7)
TEST(MetalCoordinationAssessment, AcceptsBoundaryOptions)   // threshold 1.0
TEST(MetalCoordinationAssessment, NotApplicableWithoutMetals)   // crambin: NOT_APPLICABLE, message "no metal sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn"
TEST(MetalCoordinationAssessment, SmallMoleculeZincComplexIsNotApplicable)   // SMILES-built Zn complex in one residue: NOT_APPLICABLE, n_skipped_cofactor 1
TEST(MetalCoordinationAssessment, SiteSummary)              // 3KS3: one metal_site INFO per site, message starts "A ZN 262 ZN: Zn catalytic His3, CN 5, trigonal-bipyramid (Procrustes "
                                                            // (the TSV row: three His and two waters), details coordination_number 5, procrustes_distance, n_waters 2
TEST(MetalCoordinationAssessment, CarbonLigandsAreNotCounted)
    // 1CLL: every Ca site's metal_site message reads CN 7 except CA 152 (CN 8: Asp131 is bidentate); no metal_overcoordinated
    // on any Ca; each Glu CD is a CONTEXT atom of its site's metal_site finding; no metal_ligand_distance names a carbon
TEST(MetalCoordinationAssessment, NarrowModesUseTheStdDevFloor)
    // a Cu site whose S distance sits 0.1 A from a mode with std_dev < 0.05 (Cu square-planar S, 0.007): no metal_ligand_distance
    // with the default min_distance_std_dev 0.05; with min_distance_std_dev set to 0.001: the finding appears
TEST(MetalCoordinationAssessment, SummaryWithoutFit)        // Na ion with one water: "...: no recognized motif, CN 1, no polyhedron fitted"; no procrustes_distance detail;
                                                            // metal_undercoordinated present; no geometry findings
TEST(MetalCoordinationAssessment, NoLigands)                // lone Zn: metal_undercoordinated, message ends "no ligands found"
TEST(MetalCoordinationAssessment, Overcoordinated)          // Zn with 7 waters at 2.1 A (spread over 7 directions): metal_overcoordinated
TEST(MetalCoordinationAssessment, IrregularGeometry)        // Zn His3 + water with ligands squeezed into one hemisphere: metal_geometry_irregular
TEST(MetalCoordinationAssessment, UnexpectedGeometry)       // Zn Cys4 square planar: metal_geometry_unexpected INFO, status PASS
TEST(MetalCoordinationAssessment, DistanceOutlier)          // 3KS3 Zn moved 0.8 A toward one His: metal_ligand_distance with that NE2 as SUBJECT
TEST(MetalCoordinationAssessment, CofactorSitesSkipCnAndGeometry)
    // 1A6M with O1 of OXY deleted: no metal_undercoordinated/overcoordinated/irregular/unexpected for the heme Fe; no distance finding on NA..ND;
    // a heme Fe with its axial His moved 1 A away still gets metal_ligand_distance on NE2
TEST(MetalCoordinationAssessment, ProcrustesLimitIsExclusive)
    // 3KS3 Zn site with best-fit distance d: max_procrustes_distance = d gives no metal_geometry_irregular; d - 1e-6 gives one
TEST(MetalCoordinationAssessment, DistanceZLimitIsExclusive)
    // the moved-Zn copy with z of its outlier ligand: max_distance_z = z gives no metal_ligand_distance for it; z - 1e-6 gives one
TEST(MetalCoordinationAssessment, CoordinationRangeEndsAreInside)
    // Zn catalytic His3 + one water (CN 4) and + two waters (CN 5): no CN finding; + three waters (CN 6): metal_overcoordinated
TEST(MetalCoordinationAssessment, ConfiguredSeveritiesApply)
TEST(MetalCoordinationAssessment, MetricsOnFixtures)        // pinned counts per fixture, set after hand-checking each finding (Step 4)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local`
Expected: compile failure.

- [ ] **Step 3: Implement the assessment**

Expectations from `expectation_for`; best class from `best_fit` over the site's points (metal then ligands); distance modes: rows of `distance_modes()` for (metal symbol, best class, ligand element), else (metal symbol, "", ligand element) when that row is missing or no class fitted; no row at either level means the distance is not judged; z = |d − mean| / max(std_dev, min_distance_std_dev) to the nearest mode by |d − mean|. Carbon ligands are left out of the CN, the fit points, the distance checks and n_waters as the Global Constraints correction says; RejectsInvalidOptions also covers min_distance_std_dev (NaN, inf, 0, -1). Heme and Fe-S rules as in Global Constraints.

- [ ] **Step 4: Hand-check fixture findings and pin counts**

Run the assessment on every fixture (a temporary test printing findings is fine; do not commit it), check each WARNING finding against the structure, and write the observed per-code counts into `MetricsOnFixtures`. Record any finding judged wrong as a bug, not a pinned count.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalCoordinationAssessment`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add include/vallis/bio/StructureHealth/assessments/metal_coordination.h src/StructureHealth/assessments/metal_coordination.cpp tests/cpp/StructureHealth/test_metal_coordination.cpp CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt
git commit -m "feat: add the metal_coordination assessment"
```

### Task 10: Stage 3 verification

**Risk tier:** low — runs the existing suites; no code.

**Depends on:** Task 9

- [ ] **Step 1: Run every check**

Run: the Task 3 Step 1 command.
Expected: all pass.

---

## Stage 4: `metal_ligand_residues`

### Task 11: `MetalLigandResidueAssessment`

**Risk tier:** standard — new public assessment.

**Depends on:** Task 4, Task 5, Task 10

**Files:**
- Create: `include/vallis/bio/StructureHealth/assessments/metal_ligand_residues.h`
- Create: `src/StructureHealth/assessments/metal_ligand_residues.cpp`
- Create: `tests/cpp/StructureHealth/test_metal_ligand_residues.cpp`
- Modify: `CMakeLists.txt:133-153`, `tests/cpp/StructureHealth/CMakeLists.txt:1-20`

**Interfaces:**
- Consumes: `metal::find_sites`, `metal::DonorType` (Task 4); `metal::svd3` (Task 5); `data::residue_bonds()` (Engh & Huber table, `src/StructureHealth/data/engh_huber_2001.h:65`); `MolHealth::geometry::angle_degrees`.
- Produces, in `namespace Vallis::StructureHealth`: `struct MetalLigandResidueOptions` exactly as in the spec (fields and defaults listed there, including the five per-finding geometry severities), and `class MetalLigandResidueAssessment : public Vallis::MolHealth::Assessment` with the same member set as Task 9's class, `GetName()` returning `"metal_ligand_residues"`, `GetDescription()` returning `"Reports metal-coordinating residues in a state that cannot coordinate (disulfide, covalent modification, protonation, implausible donor) or with unusual donor-side geometry."`.
- Finding messages, with `D` = `atom_path({make_atom_ref(donor)})` and `L` = metal label as in Task 9:
  - `metal_ligand_disulfide`: `D + " coordinates " + L + " but is in a disulfide with " + atom_path({make_atom_ref(other_sg)})`.
  - `metal_ligand_modified`: `D + " coordinates " + L + " but is bonded to " + atom_path({make_atom_ref(neighbor)})`.
  - `metal_ligand_protonated`: `D + " coordinates " + L + " but carries hydrogen " + H atom name`.
  - `metal_ligand_implausible`: `D + " is not a plausible ligand of " + L`.
  - geometry codes: `D + " to " + L + ": " + measurement name + " " + format_fixed(observed, 1) + " deg, limit " + limit text`.
- Every finding is `FindingKind::GROUP` with the donor SUBJECT, the metal PARTNER, and the measurement atoms CONTEXT; geometry findings put the angle in `observed` and the limit in `expected`; carboxylate findings carry a `denticity` detail (1 or 2).
- Measurements: His out of plane = angle between the N-to-metal vector and the least-squares plane of CG, ND1, CD2, CE1, NE2; His off axis = |angle(M, N, C_a) - angle(M, N, C_b)| with C_a, C_b = CG, CE1 for ND1 and CD2, CE1 for NE2; Cys = CB-SG-M; carboxylate = angle between the O-to-metal vector and the least-squares plane of the carboxyl C (CG or CD), its two O and the preceding C (CB or CG); Met = CG-SD-M and CE-SD-M, each judged.
- Carbon ligand atoms are not donors (Global Constraints correction). `n_donors` counts (site, donor atom) pairs from standard residues; `n_residues` distinct (chain, number, insertion code, name).
- Metrics in this order: `n_donors`, `n_residues`, `n_geometry_skipped`, `n_disulfide`, `n_modified`, `n_protonated`, `n_implausible`, `n_his_out_of_plane`, `n_his_off_axis`, `n_cys_angle`, `n_carboxylate_out_of_plane`, `n_met_angle`.

**Mirror:** as Task 9.

Assumption: the five geometry limits match Harding (1999; 2000), validate via reading those papers' tables, before any change of a geometry severity default to WARNING (outside this plan; the defaults stay INFO here).

- [ ] **Step 1: Write the failing tests in `test_metal_ligand_residues.cpp`**

```cpp
TEST(MetalLigandResidueAssessment, DefaultsAndName)
TEST(MetalLigandResidueAssessment, RejectsInvalidOptions)   // threshold as Task 9; each angle NaN, inf, 0, 181; cys/met min >= max; each severity 7
TEST(MetalLigandResidueAssessment, NotApplicableWithoutProteinDonors)  // Zn with waters only: message "no standard amino-acid residues coordinate a metal"
TEST(MetalLigandResidueAssessment, Disulfide)               // 1IRO with two coordinating SG bonded to each other (mol.NewBond): one metal_ligand_disulfide ERROR per SG, status FAIL
TEST(MetalLigandResidueAssessment, Modified)                // a coordinating SG bonded to a ligand carbon: metal_ligand_modified ERROR
TEST(MetalLigandResidueAssessment, MetalBondIsNotAModification)   // 1A6M as read (CONECT bonds Fe-NE2): no metal_ligand_modified
TEST(MetalLigandResidueAssessment, PeptideBondIsNotAModification) // Cu with a backbone N donor bonded to C(i-1): no metal_ligand_modified
TEST(MetalLigandResidueAssessment, Protonated)              // 3KS3 with HE2 added on a coordinating NE2: metal_ligand_protonated WARNING;
                                                            // the same H on a structure without other hydrogens still counts (file has hydrogens)
TEST(MetalLigandResidueAssessment, HydroxylNotChecked)      // 5P21 Ser OG with HG added: no metal_ligand_protonated
TEST(MetalLigandResidueAssessment, Implausible)             // Zn with Lys NZ at 2.1 A: metal_ligand_implausible WARNING
TEST(MetalLigandResidueAssessment, HisOutOfPlane)           // 3KS3 His side chain rotated so the metal is 40 deg out of the ring plane: INFO finding, status unchanged
TEST(MetalLigandResidueAssessment, HisOffAxis)
TEST(MetalLigandResidueAssessment, CysAngle)                // CB-SG-M 140 deg: finding; 110 deg: none
TEST(MetalLigandResidueAssessment, CarboxylateOutOfPlaneAndDenticity)   // denticity detail 2 for a bidentate Glu in 1CLL
TEST(MetalLigandResidueAssessment, MetAngle)
TEST(MetalLigandResidueAssessment, MissingRingAtomSkipsHisMeasurements)   // CD2 deleted: no His geometry finding; n_geometry_skipped 2
TEST(MetalLigandResidueAssessment, GeometryLimitsAreExclusive)
    // for each of his_max_out_of_plane, his_max_angle_difference, carboxylate_max_out_of_plane: set the option to the measured angle a
    // on a fixture donor -> no finding; a - 1e-6 -> finding. For cys and met ranges: min = a -> none, min = a + 1e-6 -> finding;
    // max = a -> none, max = a - 1e-6 -> finding (both ends of both ranges)
TEST(MetalLigandResidueAssessment, ConfiguredSeveritiesApply)   // his_out_of_plane_severity WARNING turns the HisOutOfPlane case into WARN
TEST(MetalLigandResidueAssessment, MetricsOnFixtures)       // pinned per-code counts per fixture after hand-checking (Step 4)
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local`
Expected: compile failure.

- [ ] **Step 3: Implement the assessment**

Explained bonds as in the spec's list. Geometry atoms come from the site's view (`altlocs_compatible`); a missing or non-finite atom skips that measurement and increments `n_geometry_skipped`. Least-squares planes: the normal is the singular vector of the smallest singular value of the centered coordinates' covariance, from `metal::svd3` (Task 5); the out-of-plane angle is |90° - angle(normal, donor-to-metal vector)|.

- [ ] **Step 4: Hand-check fixture findings and pin counts**

As Task 9 Step 4.

- [ ] **Step 5: Run the tests to verify they pass**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R MetalLigandResidueAssessment`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add include/vallis/bio/StructureHealth/assessments/metal_ligand_residues.h src/StructureHealth/assessments/metal_ligand_residues.cpp tests/cpp/StructureHealth/test_metal_ligand_residues.cpp CMakeLists.txt tests/cpp/StructureHealth/CMakeLists.txt
git commit -m "feat: add the metal_ligand_residues assessment"
```

### Task 12: Stage 4 verification

**Risk tier:** low — runs the existing suites; no code.

**Depends on:** Task 11

- [ ] **Step 1: Run every check**

Run: the Task 3 Step 1 command.
Expected: all pass.

---

## Stage 5: Integration

### Task 13: Suite, bindings, golden tests and documentation

**Risk tier:** standard — changes the default suite, the Python API, and a migration-parity test.

**Depends on:** Task 9, Task 11, Task 12

**Files:**
- Modify: `src/StructureHealth/suites.cpp:35-55`, `include/vallis/bio/StructureHealth/suites.h` (comment for `make_protein_health_suite`)
- Modify: `include/vallis/bio/StructureHealth/StructureHealth.h`
- Modify: `swig/StructureHealth.i:69-117`
- Modify: `python/vallis/bio/StructureHealth/__init__.py`
- Modify: `tests/cpp/StructureHealth/test_protein_suite.cpp:84-120`
- Modify: `tests/python/StructureHealth/test_protein_health.py`
- Modify: `tests/python/StructureHealth/test_cli_golden.py`
- Modify: `README.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: `MetalCoordinationAssessment`, `MetalCoordinationOptions` (Task 9); `MetalLigandResidueAssessment`, `MetalLigandResidueOptions` (Task 11).
- Produces: `protein_health` children in order: `protein_geometry`, `missing_atoms`, `atom_integrity`, `chain_breaks`, `peptide_omega`, `ca_chirality`, `cbeta_deviation`, `buried_unsatisfied_hbonds`, `metal_coordination`, `metal_ligand_residues`. Python names `vallis.bio.StructureHealth.MetalCoordinationAssessment`, `MetalCoordinationOptions`, `MetalLigandResidueAssessment`, `MetalLigandResidueOptions`.

**Mirror:** `swig/StructureHealth.i:69-117`, `tests/python/StructureHealth/test_protein_health.py:181-190`

- [ ] **Step 1: Update the failing tests**

- `test_protein_suite.cpp`: rename `NestsGeometryThenTheSevenHealthChecks` to `NestsGeometryThenTheNineHealthChecks`, expect 10 children with the names above in order. In `CrambinHealthChecksPass`: `ASSERT_EQ(result.children.size(), 10U)`; the PASS loop runs over indices 1 to 6 only (`missing_atoms` to `cbeta_deviation`); `child_named(result, "buried_unsatisfied_hbonds").status == Status::WARN` stays; add `child_named(result, "metal_coordination").status == Status::NOT_APPLICABLE` and the same for `metal_ligand_residues`; the two `result.status` assertions stay.
- `test_protein_suite.cpp`, new test `SmallMoleculeZincComplexRunsThroughProteinHealth`: build a ZnCl4(2-) tetrahedron (Zn-Cl 2.29 A) with `mol.NewAtom`, `mol.SetCoords` and `mol.SetDimension(3)` (`Assessment::Run` rejects a molecule whose dimension is not 3) and no residue data, as an SDF read gives, run `make_protein_health_suite()->Run(mol)` and assert it does not throw, `child_named(result, "metal_coordination").status == Status::NOT_APPLICABLE` with metric `n_skipped_cofactor` equal to 1, and `metal_ligand_residues` NOT_APPLICABLE.
- `test_protein_health.py`: `SUITE_CHILDREN` gains the two names after `buried_unsatisfied_hbonds`. In `test_run_on_crambin`: the PASS assertion covers `result.children[1:7]`; `result.children[7].status == MolHealth.Status_WARN` (buried_unsatisfied_hbonds); `result.children[8].status` and `result.children[9].status == MolHealth.Status_NOT_APPLICABLE`; `len(data["children"]) == 10`. Add:

```python
def test_metal_checks_on_myoglobin(myoglobin):     # fixture reading tests/data/1A6M.pdb
    result = StructureHealth.MetalCoordinationAssessment().Run(myoglobin)
    assert result.assessment == "metal_coordination"
    assert [f.code for f in result.findings].count("metal_site") == 1
    residues = StructureHealth.MetalLigandResidueAssessment().Run(myoglobin)
    assert residues.assessment == "metal_ligand_residues"
    assert "metal_ligand_modified" not in [f.code for f in residues.findings]

def test_metal_options_round_trip_and_validate():
    options = StructureHealth.MetalCoordinationOptions()
    options.max_procrustes_distance = 0.25
    assert StructureHealth.MetalCoordinationAssessment(options).GetOptions().max_procrustes_distance == 0.25
    bad = StructureHealth.MetalLigandResidueOptions(); bad.cys_min_angle = 130.0
    with pytest.raises(ValueError): StructureHealth.MetalLigandResidueAssessment(bad)
```

- `test_cli_golden.py`: add `NEW_CHECKS = frozenset({"metal_coordination", "metal_ligand_residues"})` and a function `without_new_checks(node: dict) -> dict` returning a copy with every child whose `assessment` is in `NEW_CHECKS` removed, recursively; `assert_matches_golden` compares `without_new_checks` of each molecule's `result`; `DEFAULT_LEAVES` gains the two names after `"buried_unsatisfied_hbonds"`; the module docstring says the two nodes are removed because oehealth 0.4.0 never produced them and the baseline must stay oehealth's output (decision record `2026-12-17-golden-tests-drop-checks-oehealth-never-had.md`).

- [ ] **Step 2: Run the tests to verify they fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure -R ProteinHealthSuite && .venv/bin/python -m pytest tests/python/StructureHealth/test_protein_health.py tests/python/StructureHealth/test_cli_golden.py -q`
Expected: FAIL (8 children; names missing from Python).

- [ ] **Step 3: Wire the suite, headers, SWIG and exports**

`suites.cpp` appends `std::make_shared<MetalCoordinationAssessment>()` and `std::make_shared<MetalLigandResidueAssessment>()`; the suite description becomes `"Protein structure health: protein_geometry plus completeness, atom integrity, backbone checks, buried polar atoms without hydrogen bonds, and metal coordination."`; the `suites.h` comment lists metal coordination and metal ligand residues. Umbrella header includes both new headers. SWIG: `%shared_ptr` and `%feature("notabstract")` for `MetalCoordinationAssessment` and `MetalLigandResidueAssessment`; `STRUCTUREHEALTH_RETURN_COPY` for `MetalCoordinationOptions` and `MetalLigandResidueOptions`; `%include` both headers before `suites.h`. `__init__.py` imports and lists the four names in `__all__`, sorted.

- [ ] **Step 4: Run the tests to verify they pass**

Run: the Step 2 command, then `uv pip install --config-settings editable_mode=compat -e python/` if the extension moved, then the full Task 3 Step 1 command.
Expected: all pass; the golden tests pass with the baseline files unchanged (`git status` shows no change under `../vallis-chem/docs/migration/golden`).

- [ ] **Step 5: Documentation**

README: the StructureHealth paragraph names the two metal checks; a short section says what they report, that MetalCoord 0.2.7 data (CCP4 9) is the reference, and how to regenerate the table and TSV. CHANGELOG: an Unreleased entry for both checks.

- [ ] **Step 6: Commit**

```bash
git add src/StructureHealth/suites.cpp include/vallis/bio/StructureHealth/suites.h include/vallis/bio/StructureHealth/StructureHealth.h swig/StructureHealth.i python/vallis/bio/StructureHealth/__init__.py tests/cpp/StructureHealth/test_protein_suite.cpp tests/python/StructureHealth/test_protein_health.py tests/python/StructureHealth/test_cli_golden.py README.md CHANGELOG.md
git commit -m "feat: run the metal coordination checks in protein_health"
```

### Task 14: Stage 5 verification

**Risk tier:** low — runs the existing suites; no code.

**Depends on:** Task 13

- [ ] **Step 1: Run every check and the CLI**

Run: the Task 3 Step 1 command, then `.venv/bin/structure_doctor check tests/data/3KS3.pdb`.
Expected: all pass; the report shows `metal_coordination` with a `metal_site` finding naming "Zn catalytic His3".
