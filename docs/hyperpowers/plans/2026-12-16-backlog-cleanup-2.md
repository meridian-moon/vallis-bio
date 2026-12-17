# Backlog Cleanup, Round 2, Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** none. The requirements are the six entries of `BACKLOG.md` at `cd1cba2`, the decisions below, and the strings agreed with the vallis-chem session for the shared files.

**Goal:** Clear all six `BACKLOG.md` entries, leaving one Linux verification note in their place.

**Architecture:** There are five independent fixes plus a final verification task. Two fixes take vallis-chem's commit `0a722de` or match strings agreed with that repository. The other three are local: a C++ refactor, a generator header change, and a Linux-only CMake link option.

**Tech Stack:** C++17, OpenEye toolkits, CMake 3.x with GoogleTest, Python 3.11 with pytest.

## Decisions

1. **Shared strings (agreed with vallis-chem).**
   - `check_manifest` reports an `OSError` raised while opening or reading the wheel as the single problem `f"wheel: {wheel}: {error.strerror or error}"`.
   - A `UnicodeDecodeError` from decoding `entry_points.txt` appends `f"entry-point: entry_points.txt is not UTF-8: {error}"`. The other rules still run, and the not-declared check is skipped, as in the existing malformed case.
   - The tests are named `test_manifest_reports_unreadable_wheel` and `test_manifest_reports_non_utf8_entry_points`.
2. **build_python.py stays verbatim.** `scripts/build_python.py` and `tests/python/test_build_python.py` are copied byte-for-byte from vallis-chem commit `0a722de` and are not edited here.
3. **The Windows editable-note test is skipped, and the script is unchanged.** Windows has no search-path checks, so the note does not apply there. The marker is `@pytest.mark.skipif(sys.platform == "win32", reason="Windows has no search-path checks to skip")`, the same as in vallis-chem `0a722de`.
4. **No backslash in the Engh-Huber header.** A trailing `\` in a `//` comment splices the next line into the comment, and GCC warns about that under `-Wall` (`-Wcomment`). The command block becomes three comment lines with no continuation character:
   ```
   // Command (one command, run from the repository root):
   //   python3 scripts/generate_engh_huber.py <source_name>
   //       src/StructureHealth/data/engh_huber_2001.cpp
   ```
5. **Linux RPATH: a defensive fix, chosen by the user.** It is untested here, because no Linux machine is available. On Linux only, `vallis_bio_tests` links with `LINKER:--no-as-needed`, so the libvallis_chem and OpenEye libraries stay in its NEEDED list and its own build RUNPATH loads them. libvallis_bio's `$ORIGIN`-only RUNPATH is left unchanged, because the wheel ships that binary as built.

## Global Constraints

- Never include a `Co-Authored-By` line or any attribution in commits or files.
- C++ naming: free functions `lower_snake_case`. Python docstrings use reST. Comments explain why, not what.
- Do not hand-edit `scripts/build_python.py` or `tests/python/test_build_python.py` (decision 2).
- Before each commit, run the leak scan: `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` must print `hits: 0`.
- Build: `cmake --build --preset local`. C++ tests: `ctest --test-dir build/debug --output-on-failure`. Python tests: `.venv/bin/python -m pytest -q tests/python`. Type checks: `mypy --python-executable .venv/bin/python <files>`.
- **Merge-expected files:** `CHANGELOG.md`, `BACKLOG.md`

## Review Focus

- An unreadable wheel file (permission denied) should print one `wheel:` problem line and exit 1, with no traceback. This is Task 3's `test_manifest_reports_unreadable_wheel`.
- A wheel whose `entry_points.txt` is not UTF-8 should still report missing files, and should report the encoding problem once rather than also saying "not declared". This is Task 3's `test_manifest_reports_non_utf8_entry_points`.
- The buried-unsatisfied results must be byte-identical before and after the refactor, on every test structure. The existing golden and C++ tests check this in Task 1.
- The generated and committed tables must agree line for line in their command block now that the full-source regeneration test is skipped locally. This is Task 2's `test_committed_command_block_matches_the_generator`.
- The new link option must not reach macOS or Windows link lines. Task 5 checks this with a configure-time inspection.

## Grounding

- `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:69-76` (`all_roles`) and `:80-100` (`roles_complement_in_shared_view`, which already takes `atom_dependencies` as a const reference): the naming and parameter style to follow.
- `scripts/check_wheel.py:115-146` (`check_manifest`): the `BadZipFile` single-problem return, and the malformed `entry_points.txt` append-and-skip pattern.
- `tests/python/test_check_wheel.py:98-137`: the test shape for a single problem, with `check.main` exit 1, the captured stdout lines, and no `Traceback`.
- `tests/python/StructureHealth/test_generate_engh_huber.py:36-41` (`generate_excerpt`) and `:167-169`: how tests generate from the excerpt and read `COMMITTED_TABLE`.
- `tests/cpp/StructureHealth/CMakeLists.txt:36-43`: the test target's link block.
- `CMakeLists.txt:157-162`: the RPATH rationale comment that Task 5 updates.

---

### Task 1: Pass the assessed atom's role dependencies into all_roles

**Risk tier:** low. This is a mechanical refactor with unchanged results, and the existing tests cover it.

**Depends on:** none

**Files:**
- Modify: `src/StructureHealth/assessments/buried_unsatisfied_hbonds.cpp:69-76, 102-112, 256-258` and the metal branch that calls `accepts_in_view_with`

**Interfaces:**
- Produces: `unsigned all_roles(const OEChem::OEAtomBase* atom, const hbond::PolarType& type, const std::vector<const OEChem::OEAtomBase*>& atom_dependencies)` and `bool accepts_in_view_with(const OEChem::OEAtomBase* atom, const hbond::PolarType& type, const std::vector<const OEChem::OEAtomBase*>& atom_dependencies, const OEChem::OEAtomBase* metal)`. Both are in the anonymous namespace.

- [ ] **Step 1:** Record a baseline. Run `ctest --test-dir build/debug --output-on-failure` and `.venv/bin/python -m pytest -q tests/python/StructureHealth`. Both should pass.
- [ ] **Step 2:** In the assessment loop, compute `atom_dependencies` once, before `roles`. Pass it to `all_roles` and to `accepts_in_view_with`, which recomputes the same vector for every metal candidate. Neither function calls `hbond::role_dependencies` any more. Update the comment on `roles_complement_in_shared_view` ("The atom's dependencies are passed in because they are fixed per assessed atom") so it covers all three helpers, or move it to the call site.
- [ ] **Step 3:** Build, then rerun both commands from Step 1. Both should pass with no test changes. The golden CLI tests pin the JSON output byte for byte.
- [ ] **Step 4:** Commit with `refactor: compute an assessed atom's role dependencies once`.

### Task 2: Fit the Engh-Huber command header within 100 columns

**Risk tier:** low. It changes generator output text and a comment in the committed table, and the tests cover it.

**Depends on:** none

**Files:**
- Modify: `scripts/generate_engh_huber.py:308-310`
- Modify: `src/StructureHealth/data/engh_huber_2001.cpp:9-10`
- Test: `tests/python/StructureHealth/test_generate_engh_huber.py`

- [ ] **Step 1: Write the failing tests** in `test_generate_engh_huber.py`.

```python
COLUMN_LIMIT = 100  # .clang-format ColumnLimit


def command_block(text: str) -> list[str]:
    """Return the header lines from ``// Command`` up to the first blank line."""
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("// Command"))
    return lines[start : lines.index("", start)]


def test_output_fits_the_column_limit(tmp_path: Path) -> None:
    text = generate_excerpt(tmp_path)
    assert [line for line in text.splitlines() if len(line) > COLUMN_LIMIT] == []


def test_committed_table_fits_the_column_limit() -> None:
    text = COMMITTED_TABLE.read_text(encoding="utf-8")
    assert [line for line in text.splitlines() if len(line) > COLUMN_LIMIT] == []


def test_committed_command_block_matches_the_generator(tmp_path: Path) -> None:
    generated = command_block(generate_excerpt(tmp_path))
    expected = [line.replace("standard_geometry_excerpt.cif", "standard_geometry.cif") for line in generated]
    assert command_block(COMMITTED_TABLE.read_text(encoding="utf-8")) == expected
    assert not any(line.endswith("\\") for line in generated)
```

- [ ] **Step 2:** Run `.venv/bin/python -m pytest -q tests/python/StructureHealth/test_generate_engh_huber.py`. Expect the two column-limit tests to FAIL on the 110-column command line. The block test passes until Step 3 changes only the generator.
- [ ] **Step 3:** In the generator, replace the `"// Command:"` line and the long command line with the three lines from decision 4. The `{source_name}` goes on the second line. Drop the `# noqa: E501`. Update the module docstring's claim ("The output is already clang-format clean") only if it no longer holds.
- [ ] **Step 4:** Edit lines 9-10 of the committed table to the same three lines, with `standard_geometry.cif` as the source name. Do not regenerate the table; the full source is not installed. Do not touch any other line.
- [ ] **Step 5:** Run the test file again. All tests should pass, apart from the existing skip of `test_regeneration_reproduces_the_committed_table`. Then rebuild and run `ctest`. Both should pass, since the change is comment only.
- [ ] **Step 6:** Commit with `fix: keep the Engh-Huber command header within the column limit`.

### Task 3: check_wheel.py manifest: report unreadable wheels and non-UTF-8 entry points

**Risk tier:** high. It changes the error handling in `check_wheel.py`, whose exit status gates CI's wheel jobs.

**Depends on:** none

**Files:**
- Modify: `scripts/check_wheel.py:115-146` (`check_manifest`) and the module docstring line about which wheels are reported cleanly, if it lists cases
- Test: `tests/python/test_check_wheel.py`

**Mirror:** `tests/python/test_check_wheel.py:115-137` for the test shape, and `scripts/check_wheel.py:131-132` and `:139-144` for the two problem patterns.

- [ ] **Step 1: Write the failing tests.**

```python
def test_manifest_reports_unreadable_wheel(tmp_path, monkeypatch, capsys):
    wheel = make(tmp_path, MAC, COMPLETE)

    def refuse(*args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(check.zipfile, "ZipFile", refuse)
    assert check.main(["manifest", str(wheel)]) == 1
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [f"wheel: {wheel}: Permission denied", "failed: 1 problems"]
    assert "Traceback" not in captured.out + captured.err


def test_manifest_reports_non_utf8_entry_points(tmp_path):
    wheel = tmp_path / MAC
    with zipfile.ZipFile(wheel, "w") as archive:
        for file in COMPLETE[1:]:  # drop vallis/bio/__init__.py
            archive.writestr(file, "")
        archive.writestr("vallis_bio-0.1.0.dist-info/entry_points.txt", b"\xff")
    with pytest.raises(UnicodeDecodeError) as error:
        b"\xff".decode("utf-8")
    assert check.check_manifest(wheel) == [
        "missing: vallis/bio/__init__.py",
        f"entry-point: entry_points.txt is not UTF-8: {error.value}",
    ]
```

The second test depends on `check_manifest` listing problems in the order `missing:`, forbidden, then `entry-point:`. That is the current order. If the exact `missing:` string for `__init__.py` differs (check `required_paths`), use the one the function reports.

- [ ] **Step 2:** Run `.venv/bin/python -m pytest -q tests/python/test_check_wheel.py -k "unreadable or non_utf8"`. Expect FAIL, because both currently raise.
- [ ] **Step 3: Implement.** Make two changes in `check_manifest`:
  - Catch `OSError` around the `ZipFile` block and return `[f"wheel: {wheel}: {error.strerror or error}"]`. Keep the existing `BadZipFile` handler, which is not an `OSError` subclass.
  - Decode `entry_points.txt` so that a `UnicodeDecodeError` is recorded rather than raised. After the path rules, append `f"entry-point: entry_points.txt is not UTF-8: {error}"` and skip the declared check, mirroring the `configparser.Error` branch.
  - Update the docstring's `:returns:` to say that an unreadable wheel also yields a single problem.
- [ ] **Step 4:** Run the whole test file. Then run `mypy --python-executable .venv/bin/python scripts/check_wheel.py tests/python/test_check_wheel.py`. Expect all tests to pass and mypy to report no errors.
- [ ] **Step 5:** Commit with `fix: report an unreadable wheel and a non-UTF-8 entry_points.txt without a traceback`.

### Task 4: Take vallis-chem 0a722de: str project_dir in build_python.py, and skip the editable-note test on Windows

**Risk tier:** low. It is a verbatim copy of reviewed upstream files plus a one-line test marker.

**Depends on:** Task 3 (both edit `tests/python/test_check_wheel.py`)

**Files:**
- Replace: `scripts/build_python.py` and `tests/python/test_build_python.py`, copied from `git -C ../vallis-chem show 0a722de:<path>`
- Modify: `tests/python/test_check_wheel.py`, the `test_editable_install_prints_a_note` decorators

- [ ] **Step 1:** Copy both files from `0a722de` with `git -C /Users/johnss51/Development/cpp/vallis-chem show 0a722de:scripts/build_python.py > scripts/build_python.py`, and the same for the test file. Confirm that `cmp` against `git show` output reports no difference for both files.
- [ ] **Step 2:** Add the decision 3 marker above `test_editable_install_prints_a_note`, beside its existing `VALLIS_BIO_CHECK_INSTALLED` skip.
- [ ] **Step 3:** Run `.venv/bin/python -m pytest -q tests/python/test_build_python.py tests/python/test_check_wheel.py`. All tests should pass, `test_preset_accepts_str_project_dir` included.
- [ ] **Step 4:** Commit with `build: take vallis-chem's str-safe build_python.py; skip the editable-note test on Windows`. Name `0a722de` in the commit body.

### Task 5: Link the C++ tests with --no-as-needed on Linux

**Risk tier:** standard. It is a build-system change that cannot be tested on Linux here.

**Depends on:** none

**Files:**
- Modify: `tests/cpp/StructureHealth/CMakeLists.txt` (after the `target_link_libraries` block)
- Modify: `CMakeLists.txt:157-162`, the RPATH comment

- [ ] **Step 1:** After `target_link_libraries(vallis_bio_tests ...)`, add an `if(CMAKE_SYSTEM_NAME STREQUAL "Linux")` block containing `target_link_options(vallis_bio_tests PRIVATE "LINKER:--no-as-needed")`. Add a comment giving the reason:
  - libvallis_bio's RUNPATH holds only `$ORIGIN`-relative wheel entries, and it is built with its install RPATH.
  - DT_RUNPATH is not inherited.
  - The test binary must therefore keep libvallis_chem and OpenEye in its own NEEDED list, so that its build RUNPATH loads them. This also covers `gtest_discover_tests`, which runs the binary at build time.
  - Linker flags from `target_link_options` precede the libraries on the link line, so `--no-as-needed` overrides a distribution default of `--as-needed`.
- [ ] **Step 2:** In `CMakeLists.txt`, change the comment's "Linux is untested" to say that on Linux the test executable links with `--no-as-needed` for the same reason (tests/cpp/StructureHealth/CMakeLists.txt), and that the setup is still untested on Linux.
- [ ] **Step 3: Verify.** Reconfigure and build with `cmake --preset local` (or the existing configure of `build/debug`) and `cmake --build --preset local`. Run `grep -c -- "--no-as-needed" build/debug/tests/cpp/StructureHealth/CMakeFiles/vallis_bio_tests.dir/link.txt`; it should print `0` on macOS. Then run `ctest --test-dir build/debug --output-on-failure`, which should pass. Report honestly that Linux behaviour was not exercised.
- [ ] **Step 4:** Commit with `build: keep the C++ tests' library dependencies on Linux with --no-as-needed`.

### Task 6: Backlog, changelog and final verification

**Risk tier:** low. It is documentation and verification only.

**Depends on:** Task 1, Task 2, Task 3, Task 4, Task 5

**Files:**
- Modify: `BACKLOG.md`, `CHANGELOG.md`

- [ ] **Step 1:** Replace the six `BACKLOG.md` entries with one: "Linux: verify the C++ tests build and run with the `--no-as-needed` link option (tests/cpp/StructureHealth/CMakeLists.txt) on a distribution whose linker defaults to `--as-needed`; untested so far". Remove any further entries only if this round's reviews defer new Minors, in which case add those instead.
- [ ] **Step 2:** Add entries under `## Unreleased` in `CHANGELOG.md` for the user-visible changes only: the `check_wheel.py manifest` problem lines for an unreadable wheel and a non-UTF-8 `entry_points.txt`. The refactor, header, test and build-option changes are developer-facing and get no entry, as in round 1.
- [ ] **Step 3:** Run the full suite (build, `ctest`, pytest). Expect ctest to report 100% passed, with the same total as the baseline `ctest --test-dir build/debug -N` count taken before Task 1 (180 at `cd1cba2`; this plan adds no C++ tests), and pytest `passed` with at most the existing regeneration skip. Then run `cmp` on `scripts/build_python.py` and `tests/python/test_build_python.py` against vallis-chem `0a722de`; both should be identical.
- [ ] **Step 4:** Commit with `docs: update the backlog and changelog for round 2`.
