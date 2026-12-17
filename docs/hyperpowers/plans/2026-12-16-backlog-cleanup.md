# vallis-bio Backlog Cleanup Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** none. The source is `BACKLOG.md` at commit 0473959, plus two decisions the user made on 2026-12-16: the shared items go into both repositories, with vallis-chem's half done by the session working on vallis-chem; and the Linux build-tree RPATH item stays in the backlog.

**Goal:** Resolve every vallis-bio backlog item except the Linux RPATH one, keeping vallis-bio in step with vallis-chem where the two share code.

**Architecture:** Four stages. (1) The buried hydrogen-bond assessment: a correctness fix, then early exit, then pinned findings. (2) Python tests of the command line. (3) Build and CMake hygiene. (4) The tooling vallis-bio shares with vallis-chem: the golden test, the CI OpenEye index, `check_wheel.py` and `build_python.py`. Each task deletes its own `BACKLOG.md` entry in its commit.

**Tech Stack:** C++17, GoogleTest, OpenEye toolkits, CMake 3.x with cmake-openeye, SWIG 4.4.1+, Python 3.11+, pytest, click, scikit-build-core.

## Global Constraints

- Work only inside vallis-bio. The vallis-chem session ("Vallis-chem BACKLOG.md", reachable with SendMessage) owns every vallis-chem file, `docs/migration/disposition.tsv` included. Ask that session for any vallis-chem change.
- `scripts/build_python.py` must stay byte-identical to vallis-chem's copy. Edit it only by copying vallis-chem's committed file (Task 16).
- Shared behaviour agreed with the vallis-chem session: golden floor `max(MAX_ULPS * math.ulp(expected), ABS_FLOOR)` with `ABS_FLOOR = 1e-12`; drop the golden root `description` branch; CI installs openeye-toolkits with `--index-url https://pypi.anaconda.org/openeye/simple`; README uses `pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`.
- Naming (C++): classes and methods `PascalCase`, free functions `lower_snake_case`, constants `CAPITAL_SNAKE_CASE`. Python docstrings in reStructuredText.
- No emojis, no AI attribution in commits or files, no `Co-Authored-By`.
- Before each commit, run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`.
- Build and test commands (from the repository root):
  - Build: `cmake --build --preset local`
  - C++ tests: `ctest --test-dir build/debug --output-on-failure` (baseline: 178 pass)
  - Python tests: `.venv/bin/python -m pytest -q tests/python` (baseline: 118 passed, 1 skipped)
- Leave the Linux build-tree RPATH entry in `BACKLOG.md`.
- SDD lanes: serial (every task builds and tests through the one `build/debug` tree and the checkout's editable `.venv`, which a second worktree does not have)
- **Merge-expected files:** `BACKLOG.md`, `CHANGELOG.md`

## Review Focus

- A buried HIS ring nitrogen whose own roles differ between conformers: the per-view candidate check must use the assessed atom's per-view roles as well as the partner's (Task 1's test covers the partner side; Task 1 Step 1 adds the atom side).
- Early exit must not change the reported nearest partner of any atom that still gets a finding (Task 2 pins sampled partners before Task 3 changes the loop, and Task 3 compares full JSON snapshots before and after).
- A chain-break finding at `--completeness-severity info` must not also produce `missing_atoms` findings when only `chain_breaks` is selected (Task 4's test selects `--assessment chain_breaks` alone).
- Under SKBUILD nothing may be written into `python/vallis/bio/` (Task 10's verification compares hashes before and after a wheel build).
- Removing `codesign`'s signature before `install_name_tool` must still leave a validly signed copy that dyld loads (Task 9 runs `codesign -v` and the cross-repository import test).

## Grounding

- C++ assessment loop and tie-breaking: `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:208-295`
- Per-view role helpers: `src/StructureHealth/hbond/criteria.cpp:79-106` (`conformer_views`), `src/StructureHealth/hbond/polar_atoms.cpp:273-311` (`roles_in_view`, `role_dependencies`), and `hbond_strength`'s per-view role test at `src/StructureHealth/hbond/criteria.cpp:133-138`
- C++ fragment test shape, with conformer-dependent HIS hydrogens: `tests/cpp/StructureHealth/test_hbond_criteria.cpp:222-243`. Assessment tests and helpers: `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp:19-91, 277-289`
- Hand-checked pinned findings, with the reasoning in a comment: `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp:307-332`
- CLI tests (`run`, `trimmed_crambin`, `all_findings`): `tests/python/StructureHealth/test_cli.py:54-98, 146-160`
- CLI tables: `python/vallis/bio/StructureHealth/cli/__init__.py:21-65`
- Golden float comparison: `tests/python/StructureHealth/test_cli_golden.py:60-64, 120-165`
- Workflow consistency test shape: `tests/python/test_packaging.py:13-27`
- check_wheel tests on synthetic wheels: `tests/python/test_check_wheel.py:17-97`
- CMake probe: `CMakeLists.txt:70-81`. Checks selector: `CMakeLists.txt:125-198`. Test definitions: `tests/cpp/StructureHealth/CMakeLists.txt:30-44`
- Editable copy steps: `swig/CMakeLists.txt:63-102`. cmake-openeye's copies to `PYTHON_OUTPUT_DIR`: `build/debug/_deps/cmake_openeye-src/OpenEyeSWIG.cmake:238-258, 279-315, 410-415`
- Generator output path: `scripts/generate_engh_huber.py:10, 309`, committed header `src/StructureHealth/data/engh_huber_2001.cpp:10`, byte comparison in `tests/python/StructureHealth/test_generate_engh_huber.py:18`
- Error handling in scripts (problem strings, exit codes): `scripts/check_wheel.py:98-119, 238-264`

---

## Stage 1: Buried unsatisfied hydrogen bonds

### Task 1: Check candidate roles per shared conformer view

**Risk tier:** standard (changes a reported value in one assessment)

**Depends on:** none

**Files:**
- Modify: `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:69-76, 219-264`
- Test: `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp`
- Modify: `CHANGELOG.md`, `BACKLOG.md`

**Interfaces:**
- Produces, in the anonymous namespace: `bool roles_complement_in_shared_view(const OEChem::OEAtomBase* atom, const hbond::PolarType& type, const OEChem::OEAtomBase* partner, const hbond::PolarType& partner_type)`. It returns true when some view in `hbond::conformer_views({atom, partner}, deps)` gives the atom DONOR and the partner ACCEPTOR, or the atom ACCEPTOR and the partner DONOR, using `hbond::roles_in_view` for both. `deps` is `role_dependencies(atom, type)` followed by `role_dependencies(partner, partner_type)`.
- Produces: `bool accepts_in_view_with(const OEChem::OEAtomBase* atom, const hbond::PolarType& type, const OEChem::OEAtomBase* metal)`. It returns true when the atom has ACCEPTOR in some view of `hbond::conformer_views({atom, metal}, role_dependencies(atom, type))`. This replaces `(roles & hbond::ACCEPTOR) != 0U` in the metal branch's nearest-distance test.
- `all_roles` stays, used only for the message's `role_text(roles)`.

**Mirror:** `src/StructureHealth/hbond/criteria.cpp:133-138` (the per-view role test inside `hbond_strength`)

- [ ] **Step 1: Write the failing tests**

Add `TEST(BuriedUnsatisfiedHBondAssessment, ConformerDependentHistidineRolesSetTheNearestPartnerPerView)`. Build the molecule in the test, without the `Carbonyl` fixture:
- GLY 1 `C` at (-1.23, 0, 0) and `O` at the origin, double-bonded. Leave C's code blank.
- HIS 2 `NE2` (0, 3.0, 0), `CE1` (0, 4.3, 0), `ND1` (0, 5.6, 0), with bonds NE2-CE1 and CE1-ND1.
- `HE2` (0.87, 3.5, 0) bonded to NE2, code 'A'. `HD1` (0.87, 6.1, 0) bonded to ND1, code 'B'. NE2 donates in view A and accepts in view B. HE2...O is about 3.6 A, past the relaxed 3.0 A, so no bond forms in either view.
- Find the finding whose `atoms[0].atom_idx == oxygen->GetIdx()`. The HIS nitrogens are assessed too, and give findings of their own.

Assertions, using `everything_buried()`:
```cpp
set_altloc(oxygen, 'B');            // O accepts; NE2 only accepts in view B
// finding for O:
EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
EXPECT_TRUE(finding.details.empty());
EXPECT_EQ(finding.atoms.size(), 1U);

set_altloc(oxygen, 'A');            // NE2 donates in view A
// finding for O:
EXPECT_EQ(finding.code, "buried_highly_unsatisfied");
ASSERT_EQ(finding.details.size(), 1U);
EXPECT_NEAR(finding.details[0].value, 3.0, 1e-6);
ASSERT_EQ(finding.atoms.size(), 2U);
EXPECT_EQ(finding.atoms[1].atom_idx, ne2->GetIdx());
```

Add `TEST(BuriedUnsatisfiedHBondAssessment, AssessedHistidineRolesAreCheckedPerView)`, which covers the assessed atom's side. The assessed atom is HIS 1 NE2 with code 'B'; HE2 on NE2 has code 'A' and HD1 on ND1 has code 'B', so NE2 donates in A and accepts in B. The partner is a GLY 2 carbonyl O (acceptor only, blank code) 3.0 A from NE2, with its C bonded. Place HE2 pointing away from the O, so no bond forms. NE2 is fixed to B, where it only accepts, so the O is not a candidate. Expect NE2's finding to have `details.empty()`. Then set NE2's code to 'A' and expect `details.size() == 1U` with the value near 3.0.

- [ ] **Step 2: Run them to see them fail**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "ConformerDependentHistidine|AssessedHistidineRoles" --output-on-failure`
Expected: FAIL. The code-'B' cases report a `nearest_partner_distance`, because the union of roles includes DONOR.

- [ ] **Step 3: Implement `roles_complement_in_shared_view` and `accepts_in_view_with`, and use them in the partner loop**

`roles` (the union) stays for the message only. Leave the rest of the loop unchanged: the `hbond_strength` calls, `metal_satisfies` and the tie-break.

- [ ] **Step 4: Run the full C++ suite**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure`
Expected: all pass, including the unchanged pinned tests (`CrambinPinned`, `CrambinPartnersSitAtTheNearestDistance`, `MyoglobinPinned*`, `AntibodyPinned*`). If a pinned count changes, stop and report it. Do not repin.

- [ ] **Step 5: Record and commit**

Add `## Unreleased` above `## 0.1.0` in `CHANGELOG.md`, with the entry: "`buried_unsatisfied_hbonds` checks a nearest-partner candidate's roles in each conformer view the two atoms share, so `nearest_partner_distance` no longer names an atom that takes the complementary role only in another conformer." Delete the "nearest-partner distance ignores which conformer" entry from `BACKLOG.md`.

```bash
git add src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp CHANGELOG.md BACKLOG.md
git commit -m "fix: check nearest-partner roles per shared conformer view"
```

### Task 2: Pin sampled findings for 1A6M and 1IGT

**Risk tier:** low (test-only)

**Depends on:** Task 1

**Files:**
- Test: `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp` (`MyoglobinPinnedWithAndWithoutWaters`, `AntibodyPinnedWithAndWithoutHydrogens`)
- Modify: `BACKLOG.md`

**Mirror:** `tests/cpp/StructureHealth/test_buried_unsatisfied_hbonds.cpp:317-361`: the hand-check comment, `finding_labels`, nearest distances formatted with `format_fixed(..., 2)`, and partner labels taken from `atoms[1]`.

This task runs before Task 3's loop optimisation, so the values it pins come from the unoptimised loop. Task 3 must then reproduce them exactly.

- [ ] **Step 1: Hand-check the findings**

Use a throwaway probe: a scratch gtest or a Python script with `vallis.bio.StructureHealth` that is not committed. For 1A6M, take all 8 with-water findings and both highly unsatisfied dry findings. For 1IGT with hydrogens, take three findings: two `buried_highly_unsatisfied` and one `buried_unsatisfied`, from different chains. For each one, confirm that:
- SASA is at most 1.0 A^2
- every polar partner within 3.9 A is either within three bonds or fails the H...A / angle limits (2.5 A / 90 deg for a standard bond, 3.0 A / 60 deg relaxed), which fits the tier
- the reported nearest partner is the closest atom that takes the complementary role in a conformer view the two atoms share (Task 1's rule); a metal counts when the atom accepts

If a finding fails the hand-check, stop and report it as a defect. Do not pin it.

- [ ] **Step 2: Add the assertions**

1A6M with waters: `EXPECT_EQ(finding_labels(with_waters), (std::vector<std::string>{...8 labels...}))`, plus, for each finding in order, the nearest distance (`format_fixed(value, 2)`, or `"none"`) and the partner label (`residue_label(atoms[1]) + " " + atoms[1].atom_name`, or `"none"`), each as one vector. Dry: for the two `buried_highly_unsatisfied` findings, assert the label, code, severity (`Severity::WARNING`), nearest distance and partner label. 1IGT: find each of the three sampled findings by label, then assert its `code`, `severity`, nearest distance and partner label. Write the values from Step 1 into the test, with a hand-check comment in the style of the crambin one.

- [ ] **Step 3: Run**

Run: `cmake --build --preset local && ctest --test-dir build/debug -R "Myoglobin|Antibody" --output-on-failure`
Expected: PASS.

- [ ] **Step 4: Commit**

Delete the "Pin sampled findings for 1A6M and 1IGT" entry from `BACKLOG.md`.
```bash
git commit -am "test: pin hand-checked buried findings in 1A6M and 1IGT"
```

### Task 3: Stop the partner loop at the first satisfying bond

**Risk tier:** standard (performance change to an assessment's inner loop; behaviour must not change)

**Depends on:** Task 2

**Files:**
- Modify: `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp` (the partner loop)
- Modify: `BACKLOG.md`

**Invariants:**
- Every finding's code, severity, observed area, message, nearest distance and partner atom are unchanged. An atom with `satisfied` true or `strength == STANDARD` gets no finding, so its nearest partner is never read, and the loop can `break` at that point.
- Each `hbond_strength` direction is called at most once per pair, and the second direction is skipped when the first returned `STANDARD` (replace the `std::max({...})` initializer-list call, which evaluates both).
- The assessed atom's `role_dependencies` are computed once per assessed atom, before the partner loop, not once per partner. Pass them into `roles_complement_in_shared_view`: add a `const std::vector<const OEChem::OEAtomBase*>& atom_dependencies` parameter and update its Task 1 signature.

- [ ] **Step 1: Snapshot the current output**

Before changing anything, write a throwaway program (not committed, for example a scratch Python script using `vallis.bio.StructureHealth` and `vallis.chem.MolHealth.to_json`) that runs `BuriedUnsatisfiedHBondAssessment` with default options on 1crn, on 1A6M with and without waters, on 1A6M read with the ALTLOC flavor, and on 1IGT with and without hydrogens. It writes each result's JSON to `$TMPDIR/buried-before/<name>.json`. Record the run time of `ctest --test-dir build/debug -R "Antibody|Myoglobin"` too.

- [ ] **Step 2: Make the change**

- [ ] **Step 3: Compare**

Rebuild (`cmake --build --preset local`, which also refreshes the editable extension), re-run the snapshot program into `$TMPDIR/buried-after/`, and run `diff -r "$TMPDIR/buried-before" "$TMPDIR/buried-after"`. Expected: no output. Then run `ctest --test-dir build/debug --output-on-failure`. Expected: all pass. Report the before and after times. No threshold applies.

- [ ] **Step 4: Commit**

Delete the "buried hydrogen-bond partner loop does duplicate work" entry from `BACKLOG.md`.
```bash
git commit -am "perf: stop the buried partner loop at the first satisfying bond"
```

## Stage 2: Command line tests

### Task 4: Test chain_breaks under --completeness-severity

**Risk tier:** low (test-only)

**Depends on:** none

**Files:**
- Test: `tests/python/StructureHealth/test_cli.py` (class `TestRoot`)
- Modify: `BACKLOG.md`

**Mirror:** `tests/python/StructureHealth/test_cli.py:92-98, 146-160`

- [ ] **Step 1: Write the test**

Add a helper `gapped_crambin(tmp_path)` that deletes every atom of crambin residue 20 and writes `gapped.pdb` with `write_molecules`. Then add `TestRoot.test_completeness_severity_reaches_chain_breaks`:
```python
path = gapped_crambin(tmp_path)
for flag, severity in [("warning", "WARNING"), ("info", "INFO")]:
    result = run("check", path, "--format", "json",
                 "--assessment", "chain_breaks", "--completeness-severity", flag)
    assert result.exit_code == 0, result.output
    root = json.loads(result.stdout)["molecules"][0]["result"]
    findings = list(all_findings(root))
    assert [f["severity"] for f in findings] == [severity]
    assert findings[0]["code"] == <the chain-break code chain_breaks emits>
```
Read the finding code from `src/StructureHealth/assessments/chain_breaks.cpp`. If removing residue 20 gives more than one finding, or none, report it, and use the residue number that gives exactly one break.

- [ ] **Step 2: Run**

Run: `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_cli.py -k chain_breaks`
Expected: PASS. The flag is already wired (`cli/__init__.py:27-30`), so this test pins existing behaviour.

- [ ] **Step 3: Commit**

Delete the "Test `chain_breaks` under `--completeness-severity`" entry from `BACKLOG.md`.
```bash
git commit -am "test: cover chain_breaks under --completeness-severity"
```

- [ ] **Step 4: Ask for the disposition row**

The controller sends the vallis-chem session the landed test id, `tests/python/StructureHealth/test_cli.py::TestRoot::test_completeness_severity_reaches_chain_breaks`, so that session can append it to the `missing_atoms` row of `docs/migration/disposition.tsv`.

### Task 5: Test the command line's entry points, and give call_line a clear failure

**Risk tier:** low (test-only)

**Depends on:** Task 4

**Files:**
- Test: `tests/python/StructureHealth/test_cli.py` (new class `TestEntryPoints`)
- Modify: `tests/python/test_dll_directory.py:68-75`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Write the tests**

- `TestEntryPoints.test_module_runs_list`: `subprocess.run([sys.executable, "-m", "vallis.bio.StructureHealth.cli", "list"], capture_output=True, text=True, check=False)` must give returncode 0, and `"protein_health"` and `"buried_unsatisfied_hbonds"` must appear in stdout.
- `TestEntryPoints.test_table_keys_are_the_built_names`, parametrized over `[*SUITES.items(), *ASSESSMENTS.items()]` with the key as the id: `assert factory(MolHealth.Severity_WARNING).GetName() == key`. If a key fails, report it. Do not rename anything in this task.
- In `test_dll_directory.py`, make `call_line` collect the matching line numbers into a list and `assert lines, f"no top-level {name}() call in {vallis.bio.__file__}"` before it returns `lines[0]`.

- [ ] **Step 2: Run**

Run: `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_cli.py tests/python/test_dll_directory.py`
Expected: PASS.

- [ ] **Step 3: Commit**

Delete the "Test the bio command line's entry points" and "`tests/python/test_dll_directory.py`: `call_line`" entries from `BACKLOG.md`.
```bash
git commit -am "test: run the CLI module and check its table keys against built names"
```

## Stage 3: Build and CMake hygiene

### Task 6: Name the new generator output path

**Risk tier:** low (mechanical path fix)

**Depends on:** none

**Files:**
- Modify: `scripts/generate_engh_huber.py:10, 309`
- Modify: `src/StructureHealth/data/engh_huber_2001.cpp:10`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Replace `src/data/engh_huber_2001.cpp` with `src/StructureHealth/data/engh_huber_2001.cpp`** in all three places. The `#include "data/engh_huber_2001.h"` line stays, because it resolves against `src/StructureHealth`.
- [ ] **Step 2: Run** `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_generate_engh_huber.py`. Expected: PASS, with the byte comparison matching.
- [ ] **Step 3: Commit.** Delete the `generate_engh_huber.py` entry from `BACKLOG.md`. Commit message: `fix: name the moved Engh-Huber table path in the generator`

### Task 7: Show the vallis.chem import error at configure time

**Risk tier:** low (message text only)

**Depends on:** none

**Files:**
- Modify: `CMakeLists.txt:70-81`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Capture stderr**

Replace `ERROR_QUIET` with `ERROR_VARIABLE _VALLIS_CHEM_IMPORT_ERROR` and `ERROR_STRIP_TRAILING_WHITESPACE`. The FATAL_ERROR text becomes: `vallis.chem could not be imported by ${Python3_EXECUTABLE}:\n${_VALLIS_CHEM_IMPORT_ERROR}\nInstall vallis-chem there (uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python), or fix the error above.`

- [ ] **Step 2: Verify with an interpreter that lacks vallis.chem**

Configure a scratch tree with an interpreter that has no vallis-chem, for example `/usr/bin/python3`: `cmake -S . -B "$TMPDIR/probe" -DPython3_EXECUTABLE=/usr/bin/python3 -DVALLIS_BIO_BUILD_PYTHON=OFF -DVALLIS_BIO_BUILD_TESTS=OFF -DOPENEYE_ROOT=/Users/johnss51/Support/openeye/openeye/toolkits -DFETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=$PWD/build/debug/_deps/cmake_openeye-src`. Add `FETCHCONTENT_SOURCE_DIR_<NAME>` for any other fetched dependency configure reaches first. Expected: configure fails, and the message contains `ModuleNotFoundError`. Then delete `$TMPDIR/probe`. Run `cmake --build --preset local` to confirm the normal configure still passes.

- [ ] **Step 3: Commit.** Delete the "configure probe for `vallis.chem`" entry from `BACKLOG.md`. Commit message: `build: show why vallis.chem failed to import at configure time`

### Task 8: Remove the VALLIS_BIO_CHECKS selector

**Risk tier:** low (mechanical build-list flattening; the full suite verifies it)

**Depends on:** Task 7

**Files:**
- Modify: `CMakeLists.txt:125-196`
- Modify: `tests/cpp/StructureHealth/CMakeLists.txt:30-44`
- Modify: `tests/cpp/StructureHealth/test_chain_breaks.cpp:6, 116-118` and the matching `#endif`s
- Modify: `BACKLOG.md`

- [ ] **Step 1: Flatten**

Replace `VALLIS_BIO_CHECKS`, `VALLIS_BIO_COMMON_SOURCES`, the per-check `_SOURCES` lists and the foreach with one alphabetically sorted, duplicate-free `set(VALLIS_BIO_SOURCES ...)` holding the same 19 distinct files. Its comment says that the protein suites nest every check, so the library always builds all of them. Delete the `VALLIS_BIO_CHECK_<CHECK>` definitions block and its comment from the tests' CMakeLists. Delete both `#ifdef VALLIS_BIO_CHECK_MISSING_ATOMS` guards, their `#endif`s, and the comment above the second one in `test_chain_breaks.cpp`.

- [ ] **Step 2: Verify**

Run: `cmake --build --preset local && ctest --test-dir build/debug --output-on-failure && ctest --test-dir build/debug -R MissingNitrogenIsNotABreak -N`
Expected: everything passes, with the same number of tests as before, and `MissingNitrogenIsNotABreak` listed.

- [ ] **Step 3: Commit.** Delete the `VALLIS_BIO_CHECKS` entry from `BACKLOG.md`. Commit message: `build: drop the vestigial VALLIS_BIO_CHECKS selector`

### Task 9: Quiet the post-build code-signature warnings

**Risk tier:** high (code signing of the binaries Python loads)

**Depends on:** none

**Files:**
- Modify: `swig/CMakeLists.txt:85-94`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Record the warnings before the change**

Run: `touch src/StructureHealth/suites.cpp && cmake --build --preset local 2>&1 | grep -c "invalidate the code signature"`. Record the count.

- [ ] **Step 2: Strip the signature first**

In the Apple branch, add `COMMAND codesign --remove-signature "${_copy}"` before the `install_name_tool -add_rpath` command. Keep the `codesign -f -s -` after it, and update the comment to explain why removing the signature first silences install_name_tool's warning.

- [ ] **Step 3: Verify**

Re-run Step 1's command. Expected: the count drops by 2, the warnings from vallis-bio's two copies. A remaining warning comes from cmake-openeye's own step for the extension. Report it, and do not change cmake-openeye. Then run `codesign -v python/vallis/bio/_StructureHealth_ext*.so python/vallis/bio/libvallis_bio.dylib` (expected: no output, exit 0) and `.venv/bin/python -m pytest -q tests/python/test_cross_repository.py` (expected: PASS).

- [ ] **Step 4: Commit.** Delete the `install_name_tool -add_rpath` warnings entry from `BACKLOG.md`. Commit message: `build: remove the signature before adding the editable RPATH`

### Task 10: Keep wheel builds out of the checkout's editable copies

**Risk tier:** high (dynamic-library search paths and the binaries a wheel build writes)

**Depends on:** Task 9

**Files:**
- Modify: `swig/CMakeLists.txt:7-11, 63-102`
- Modify: `CHANGELOG.md`, `BACKLOG.md`

**Invariants:** under `SKBUILD`, `VALLIS_BIO_PYTHON_OUTPUT_DIR` is `${CMAKE_CURRENT_BINARY_DIR}/editable`. cmake-openeye's post-build copies (extension, primary library, proxy, `_build_info.py`, its own RPATH step) then land in the build tree, and vallis-bio's RPATH loop is skipped entirely. Non-SKBUILD builds are unchanged. The install rules already take everything from the build tree and need no change.

- [ ] **Step 1: Record the checkout's state**

Run: `shasum -a 256 python/vallis/bio/_StructureHealth_ext*.so python/vallis/bio/libvallis_bio.dylib python/vallis/bio/_build_info.py python/vallis/bio/_StructureHealth.py > "$TMPDIR/editable.sha"`

- [ ] **Step 2: Make the change**, with a comment saying why: a wheel build must not overwrite the checkout's editable copies with build-environment RPATHs.

- [ ] **Step 3: Build a wheel and compare**

Run: `.venv/bin/python scripts/build_python.py --python .venv/bin/python --openeye-root /Users/johnss51/Support/openeye/openeye/toolkits`, then `shasum -a 256 -c "$TMPDIR/editable.sha"`. Expected: every line `OK`. Then run `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_bio-*.whl` (expected: `ok`) and `.venv/bin/python -m pytest -q tests/python/test_cross_repository.py` (expected: PASS, with no relink).

- [ ] **Step 4: Commit**

Add this under `## Unreleased` in `CHANGELOG.md`: "A wheel build no longer overwrites the checkout's editable extension, `libvallis_bio` and `_build_info.py`." Delete the SKBUILD entry from `BACKLOG.md`.
```bash
git commit -am "build: send wheel builds' editable copies to the build tree"
```

### Task 11: Depend on vallis-chem's view extra for development

**Risk tier:** standard (changes dependency resolution of the dev extra)

**Depends on:** none

**Files:**
- Modify: `pyproject.toml:34-35`
- Modify: `BACKLOG.md`

- [ ] **Step 1:** Change the extra to `dev = ["pytest>=7.0", "vrzn>=0.1.0", "vallis-chem[view]"]`. The version pin stays in `dependencies`, which `tests/python/test_packaging.py` checks. Update the comment above it so it says the view extra brings cnotebook for the viewer tests.
- [ ] **Step 2:** Run `.venv/bin/python -m pytest -q tests/python/test_packaging.py` (expected: PASS), and confirm with `uv pip install --dry-run -e ".[dev]" --python .venv/bin/python --no-build-isolation` (or `uv pip compile`) that the extra resolves. If the dry run cannot run offline, say so in the report.
- [ ] **Step 3: Commit.** Delete the `dev` extra entry from `BACKLOG.md`. Commit message: `build: take cnotebook through vallis-chem's view extra`

## Stage 4: Tooling shared with vallis-chem

### Task 12: Golden floats: an absolute floor, and no description branch

**Risk tier:** low (test-only)

**Depends on:** none

**Files:**
- Modify: `tests/python/StructureHealth/test_cli_golden.py:60-64, 118-147`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Write the failing test**

```python
def test_float_tolerance_has_an_absolute_floor():
    assert differences(1e-13, 0.0) == []
    assert differences(1e-9, 0.0) != []
    assert differences(1.0 + 100 * math.ulp(1.0), 1.0) == []
```
Correction (2026-12-16): the name and the three assertions match vallis-chem's identical test (commit 3427ce0), so both repositories carry the same test.

Run: `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_cli_golden.py -k absolute_floor`. Expected: FAIL on the first assert.

- [ ] **Step 2: Implement**

Add `ABS_FLOOR = 1e-12` below `MAX_ULPS`, with a one-line comment: near-zero values such as cis-proline omega torsions drift by harmless absolute amounts that are many ulps of a tiny number. Use `abs(actual - expected) <= max(MAX_ULPS * math.ulp(expected), ABS_FLOOR)`, and update the `differences` docstring. Delete the `if "description" in root:` branch in `normalized_golden`, since no golden root has a description (vallis-chem's session confirmed the same for its four files).

- [ ] **Step 3: Run** `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_cli_golden.py`. Expected: PASS.
- [ ] **Step 4: Commit.** Delete the golden float comparison and `test_cli_golden.py` description entries from `BACKLOG.md`. Commit message: `test: give golden float comparison an absolute floor`. The controller tells the vallis-chem session the test name.

### Task 13: Install openeye-toolkits from OpenEye's index alone

**Risk tier:** high (package-index supply-chain boundary in CI; verified only on the next CI run)

**Depends on:** none

**Files:**
- Modify: `.github/workflows/build-wheels.yml` (every `--extra-index-url https://pypi.anaconda.org/openeye/simple`)
- Modify: `README.md:33`
- Test: `tests/python/test_packaging.py`
- Modify: `BACKLOG.md`

- [ ] **Step 1: Write the failing test**

```python
def test_openeye_index_is_the_only_index_for_openeye_installs() -> None:
    text = WORKFLOW.read_text(encoding="utf-8")
    assert "--extra-index-url" not in text
    assert text.count("--index-url https://pypi.anaconda.org/openeye/simple") == 7
```
Before using 7, confirm it is the number of openeye-toolkits install commands with `grep -c "pypi.anaconda.org/openeye" .github/workflows/build-wheels.yml`.

- [ ] **Step 2: Run it.** Expected: FAIL.
- [ ] **Step 3: Implement**

Replace each `--extra-index-url` with `--index-url`. Check each of those pip commands: if one installs anything besides openeye-toolkits, split it so the other packages still come from PyPI. In `README.md` "Install from PyPI", the first command becomes `pip install --upgrade "openeye-toolkits>=2026.1" --index-url https://pypi.anaconda.org/openeye/simple`. In the sentence above it, say that `--upgrade` keeps an older openeye-toolkits already in the venv from making the command a no-op.

- [ ] **Step 4: Run** `.venv/bin/python -m pytest -q tests/python/test_packaging.py`. Expected: PASS.
- [ ] **Step 5: Commit.** Delete the CI `--extra-index-url` and README "Install from PyPI" entries from `BACKLOG.md`. Commit message: `ci: install openeye-toolkits from OpenEye's index alone`

### Task 14: check_wheel.py manifest: entry module, case-insensitive openeye, clear errors

**Risk tier:** high (CI trusts this script's verdict)

**Depends on:** none

**Prerequisite (external):** vallis-chem's `check_wheel.py` commit. **Unknown:** the helper names and problem strings vallis-chem's session chooses for the shared manifest changes (`_platform_tag`, the missing- or corrupt-wheel message, the malformed entry-points message). Validate them by reading vallis-chem's `scripts/check_wheel.py` and `tests/python/test_check_wheel.py` at the commit hash that session sends, before this task starts. Mirror those names and strings. Where vallis-chem's choice does not fit vallis-bio's package, keep the behaviour below and report the difference.

Correction (2026-12-16): the unknown is resolved by the shared spec vallis-chem's session sent before either side committed. Both repositories build to it in parallel, and Task 17 checks vallis-chem's commit against it. `_platform_tag(wheel: Path) -> str` takes a `Path` (so the test is `_platform_tag(Path("vallis_bio-0.1.0-cp311-abi3-macosx_11_0_arm64.whl")) == "macosx_11_0_arm64"`). `check_manifest(wheel: Path) -> list[str]` keeps its signature. A missing wheel gives exactly `wheel: <path>: not found`, a file that is not a zip gives exactly `wheel: <path>: not a zip file`, and a malformed `entry_points.txt` gives exactly `entry-point: entry_points.txt is malformed: <configparser message>`. Each makes `main` exit 1 with no traceback.

**Files:**
- Modify: `scripts/check_wheel.py` (`_NON_BINARY`, `forbidden_paths`, `_declares_entry_point`, `check_manifest`, `main`'s manifest branch)
- Test: `tests/python/test_check_wheel.py`
- Modify: `BACKLOG.md`

**Interfaces:**
- Produces: `_platform_tag(wheel_name: str) -> str`, used by `check_manifest` and `main`. Task 15 does not use it.

**Behaviour (agreed with the vallis-chem session):**
1. `_NON_BINARY` includes `StructureHealth/cli/__main__.py`.
2. A missing file, or a file that is not a zip, given to `manifest` gives one problem line and exit 1, not a traceback.
3. A malformed `entry_points.txt` (one `configparser` cannot parse) is reported as one `entry-point:` problem.
4. The `openeye` directory rule matches case-insensitively (`OpenEye/` is forbidden too). `openeye_notes.py` stays allowed.

- [ ] **Step 1: Write the failing tests** (names mirror vallis-chem's where they exist):
  - a complete wheel lacking `vallis/bio/StructureHealth/cli/__main__.py` → `["missing: vallis/bio/StructureHealth/cli/__main__.py"]`. Add the file to `COMPLETE`.
  - `main(["manifest", str(tmp_path / "absent.whl")]) == 1`, and the same for a file of junk bytes named `*.whl`. Use `capsys` to check that exactly one problem line is printed and no `Traceback` appears.
  - a complete wheel whose `entry_points.txt` is `"[console_scripts\nbroken"` → `check_manifest` returns exactly one problem starting with `entry-point:`, and `main` returns 1 with no traceback.
  - `vallis/bio/OpenEye/libs/x.dylib` is forbidden.
  - `_platform_tag("vallis_bio-0.1.0-cp311-abi3-macosx_11_0_arm64.whl") == "macosx_11_0_arm64"`.
- [ ] **Step 2: Run them.** Run `.venv/bin/python -m pytest -q tests/python/test_check_wheel.py`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `.venv/bin/python -m pytest -q tests/python/test_check_wheel.py`. Expected: PASS. If `dist/` holds a vallis-bio wheel from Task 10, also run `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_bio-*.whl`. Expected: `ok`, or a `missing: .../cli/__main__.py` line if that wheel predates the source file; report which.
- [ ] **Step 5: Commit.** Delete the manifest parts of both `scripts/check_wheel.py` entries from `BACKLOG.md` (the `__main__.py` requirement, missing or corrupt wheel, case-sensitive match). Commit message: `fix: check_wheel.py manifest requires the CLI module and reports bad wheels cleanly`

### Task 15: check_wheel.py linking: bare origin, editable note, tested tool parsing

**Risk tier:** high (CI trusts this script's verdict)

**Depends on:** Task 14

**Prerequisite (external):** the same vallis-chem commit as Task 14. **Unknown:** the bare-origin problem string, the editable note text and the way the linking total is counted. Validate them from that commit before this task starts, and mirror them.

Correction (2026-12-16): the unknown is resolved by the same shared spec as Task 14.
- `rpath_problems(entries: list[str], origin: str) -> list[str]` keeps its per-entry results and appends `no bare {origin} entry` when `origin` is not itself one of the entries: `rpath_problems(["$ORIGIN/../lib"], "$ORIGIN") == ["no bare $ORIGIN entry"]` and `rpath_problems(["$ORIGIN", "/abs"], "$ORIGIN") == ["/abs"]`, with the same pair of cases for `@loader_path`.
- `check_linking(package: str) -> LinkingReport` returns `@dataclass class LinkingReport` with fields `problems: list[str]`, `checks: int` and `notes: list[str]`. `checks` counts one per module import attempted, plus one per binary search-path check and one per dependency check actually performed.
- The editable branch appends the note `editable install: search-path checks skipped`. `main` prints each note as `note: <text>`, then the problems, then `ok: <checks> checks` or the existing failure line.
- The test module registers the script in `sys.modules` before `exec_module`, which `@dataclass` needs under `from __future__ import annotations`.

**Files:**
- Modify: `scripts/check_wheel.py` (`rpath_problems` or a new helper, `check_linking`, `main`'s linking branch)
- Test: `tests/python/test_check_wheel.py`
- Modify: `BACKLOG.md`

**Behaviour (agreed with the vallis-chem session):**
1. `linking` reports a binary whose search path holds no entry exactly equal to `$ORIGIN` (Linux) or `@loader_path` (macOS), in addition to the existing starts-with check.
2. When the editable exemption skips the search-path checks, `linking` prints a note saying so (to stdout, before `ok`).
3. The `ok: <n> checks` total counts the checks actually run, not a hard-coded 1.

- [ ] **Step 1: Write the failing tests:**
  - the bare-origin check reports `["$ORIGIN/../chem"]` with `$ORIGIN`, and passes `["$ORIGIN", "$ORIGIN/../chem"]`. Do the same for `@loader_path`.
  - non-editable linking with `_run` monkeypatched to return canned `readelf -d` and `ldd` output (with `sys.platform` set to `"linux"`), and canned `otool -l` and `otool -L` output (with `"darwin"`). Use a tmp package directory with no `pyproject.toml` two levels up, holding a good `libgood.so` and a bad `libbad.so` (absolute RPATH entry, no bare origin, one `not found` dependency). Assert the exact problem list for each platform. Point `importlib.import_module` at the tmp package by monkeypatching it, or put the tmp root on `sys.path` with a namespace package.
  - `main(["linking", "vallis.bio"])` against the checkout prints the editable note and an `ok:` total equal to the number of checks the run performed (assert the number the implementation documents, for example one per extension import plus one per binary inspected).
- [ ] **Step 2: Run them.** Expected: the new tests FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `.venv/bin/python -m pytest -q tests/python/test_check_wheel.py`. Expected: PASS.
- [ ] **Step 5: Commit.** Delete what is left of the two `scripts/check_wheel.py` entries in `BACKLOG.md`. Commit message: `fix: check_wheel.py linking asserts a bare origin and tests tool parsing`

### Task 16: Copy the shared build_python.py and its version check

**Risk tier:** standard (build script; copied verbatim)

**Depends on:** Task 10

**Prerequisite (external):** the vallis-chem commit hash holding `check_build_requirement_versions(project_dir, python_exe) -> bool` and the `{"type","value"}` preset fix. **Unknown:** that hash; validate by getting it from the vallis-chem session before this task starts.

Correction (2026-12-16): the unknown is resolved. The hash is vallis-chem `4d78f3b` (backlog-sweep), which that session's Codex round 2 approved. Copy `tests/python/test_build_python.py` from the same hash verbatim (`cmp` as in Step 1), not just the four version-check tests. Every test in it works on `tmp_path` fixtures and the script alone, and it holds the four agreed tests by name. vallis-bio's `scripts/build_python.py` before this task is byte-identical to vallis-chem's before its change (`6eef531~1`). The script's `dist_to_import` entry `'vallis-chem': 'vallis.chem'` also applies to vallis-bio, whose build requirements include vallis-chem. In Step 4, run the wheel build with `SKBUILD_CMAKE_DEFINE="FETCHCONTENT_SOURCE_DIR_CMAKE_OPENEYE=$PWD/build/debug/_deps/cmake_openeye-src"` prefixed, as in Task 10, because the sandbox blocks FetchContent's git clone.

**Files:**
- Modify: `scripts/build_python.py` (verbatim copy)
- Create: `tests/python/test_build_python.py` (vallis-chem's four version-check tests: `test_version_check_rejects_an_installed_mismatch`, `test_version_check_accepts_satisfied_requirements`, `test_version_check_reports_missing_distribution`, `test_version_check_skips_false_markers`), loading the script the way `tests/python/test_check_wheel.py:11-15` does
- Modify: `BACKLOG.md`

- [ ] **Step 1: Copy** with `git -C ../vallis-chem show <hash>:scripts/build_python.py > scripts/build_python.py`, then check with `cmp scripts/build_python.py <(git -C ../vallis-chem show <hash>:scripts/build_python.py)`.
- [ ] **Step 2: Copy the four tests.** If vallis-chem's test file holds other tests that depend on vallis-chem, copy only the four.
- [ ] **Step 3: Run** `.venv/bin/python -m pytest -q tests/python/test_build_python.py`. Expected: PASS.
- [ ] **Step 4: Build with the copied driver and re-check wheel isolation.** First record fresh checkout hashes: `shasum -a 256 python/vallis/bio/_StructureHealth_ext*.so python/vallis/bio/libvallis_bio.dylib python/vallis/bio/_build_info.py python/vallis/bio/_StructureHealth.py > "$TMPDIR/editable-16.sha"`. Then run `.venv/bin/python scripts/build_python.py --python .venv/bin/python --openeye-root /Users/johnss51/Support/openeye/openeye/toolkits`. Expected: the version check passes (the venv holds vallis-chem 0.1.0 in editable form; if its reported version is not 0.1.0, report it) and the wheel builds. Then run `shasum -a 256 -c "$TMPDIR/editable-16.sha"`. Expected: every line `OK`. Finally run `.venv/bin/python -m pytest -q tests/python/test_cross_repository.py`. Expected: PASS.
- [ ] **Step 5: Commit.** Delete the `scripts/build_python.py` entry from `BACKLOG.md`. Commit message: `build: check build requirement versions before a no-isolation build`

### Task 17: Final verification and cross-repository confirmation

**Risk tier:** low (verification only)

**Depends on:** Task 1, Task 2, Task 3, Task 4, Task 5, Task 6, Task 7, Task 8, Task 9, Task 10, Task 11, Task 12, Task 13, Task 14, Task 15, Task 16

- [ ] Run `cmake --build --preset local`, `ctest --test-dir build/debug --output-on-failure` and `.venv/bin/python -m pytest -q tests/python`. All must pass.
- [ ] Run `ruff check scripts tests python` and `mypy` as configured in `pyproject.toml`.
- [ ] Wheel isolation, unconditionally: record checkout hashes as in Task 16 Step 4, build a wheel with `scripts/build_python.py`, re-check the hashes (every line `OK`), and run `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_bio-*.whl` (expected: `ok`).
- [ ] Cross-repository confirmation: get vallis-chem commit hashes from the vallis-chem session for (a) the golden floor and the dropped description branch, (b) the CI `--index-url` and README `--upgrade` change, (c) `check_wheel.py`, (d) `build_python.py`, (e) the SKBUILD editable-copy fix, and (f) the disposition row for `tests/python/StructureHealth/test_cli.py::TestRoot::test_completeness_severity_reaches_chain_breaks`. Check each against the commit's content, not a diffstat, as one pass/fail line per item in the task report:
  - (a) `git -C ../vallis-chem show <hash>:tests/python/MolHealth/test_cli_golden.py | grep -n "ABS_FLOOR = 1e-12\|max(MAX_ULPS \* math.ulp(expected), ABS_FLOOR)"` finds both lines, and `grep -c '"description" in root'` on the same blob prints 0.
  - (b) `git -C ../vallis-chem show <hash>:.github/workflows/build-wheels.yml | grep -c -- "--extra-index-url"` prints 0, and `git -C ../vallis-chem show <hash>:README.md | grep -n -- '--upgrade "openeye-toolkits>=2026.1" --index-url'` finds the line.
  - (c) `git -C ../vallis-chem show <hash> -- scripts/check_wheel.py tests/python/test_check_wheel.py`: read the patch, and confirm the cli `__main__.py` requirement, the bare-origin check, the editable note, the clean missing or corrupt wheel error, the case-insensitive openeye match and the mocked-tool tests.
  - (d) `cmp scripts/build_python.py <(git -C ../vallis-chem show <hash>:scripts/build_python.py)` prints nothing and exits 0.
  - (e) `git -C ../vallis-chem show <hash> -- CMakeLists.txt swig/CMakeLists.txt`: read the patch, and confirm that under SKBUILD nothing is written into `python/vallis/chem/`.
  - (f) `git -C ../vallis-chem show <hash>:docs/migration/disposition.tsv | grep -c "test_completeness_severity_reaches_chain_breaks"` prints 1.
  Report any item that session has not committed, or that fails its check, as open, and do not delete or mark it here.
- [ ] Confirm `BACKLOG.md` holds only the Linux RPATH entry, plus any Minor review findings recorded during execution.
