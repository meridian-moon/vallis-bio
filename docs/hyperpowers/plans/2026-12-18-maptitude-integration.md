# maptitude integration Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use hyperpowers:subagent-driven-development (recommended) or hyperpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. A correction added during execution that alters one of the spec's decisions names it: `Correction (<date>), decision <N> (<title>):`.

**Spec:** `docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md` (vallis-bio)

**Goal:** Move maptitude 0.6.5's general map code into vallis-chem as `vallis::chem::grid`, its structural biology into vallis-bio as `vallis::bio::density`, with unchanged behavior, then prepare maptitude's last release.

**Architecture:** Three repositories, worked in order: vallis-chem (`grid`), vallis-bio (`density`, which links vallis-chem's SDK and `%import`s `grid.i`), maptitude (deprecation release). Code arrives by an unchanged-copy import commit, then a rename commit, then build commits, as oeio and oehealth did. This plan lives in vallis-bio; each task names the repository it works in.

**Tech Stack:** C++17, CMake 3.26+, SWIG 4.4.1+ (stable ABI), Python 3.11+, OpenEye Toolkits 2026.1 (shared, from the `openeye-toolkits` wheel), GoogleTest, pytest, PocketFFT (vendored), nanoflann v1.5.5, OpenMP (optional), gemmi 0.7.5+ (test only), vrzn.

Repositories (absolute paths):

- maptitude: `/Users/johnss51/Development/cpp/maptitude`, source commit `f21800c`, version 0.6.5
- vallis-chem: `/Users/johnss51/Development/cpp/vallis-chem`
- vallis-bio: `/Users/johnss51/Development/cpp/vallis-bio`

## Global Constraints

- C++17, CMake 3.26 or newer, SWIG 4.4.1 or newer, Python 3.11 or newer, OpenEye Toolkits 2026.1 linked shared from the `openeye-toolkits` wheel, cmake-openeye as pinned in each repository.
  Correction (2026-12-22): vallis-chem compiles its own sources and tests as C++20 (`CMAKE_CXX_STANDARD 20` in its `CMakeLists.txt`, set by the fingerprint integration). C++17 binds vallis-bio and every vallis-chem public header vallis-bio includes: grid's headers under `include/vallis/chem/grid*` must compile as C++17, which Task 8's density build checks.
- Module layout: `include/vallis/<pkg>/<m>.h` umbrella, `include/vallis/<pkg>/<m>/...`, `src/<m>/...`, `swig/<m>.i`, `python/vallis/<pkg>/<m>/__init__.py`, extension `_<m>_ext`, `tests/cpp/<m>/`, `tests/python/<m>/`, test data under `tests/data/<m>/`.
- Naming: C++ classes and methods PascalCase, free functions lower_snake_case, constants and enumerators CAPITAL_SNAKE_CASE, variables lower_snake_case; Python PEP 8 through each `.i` file's `%rename("%(undercase)s", %$isfunction, %$ismember) "";`. Doxygen comments in reStructuredText-compatible form.
- Every vallis-chem module compiles into the one shared `libvallis_chem`; vallis-bio links it and `%import`s its interfaces. A C++ class is wrapped by exactly one SWIG extension.
- `density` uses `grid`; `grid` never includes, links or names anything from `density`.
- maptitude's numerical behavior is preserved exactly. Pinned values move with their tests unchanged; a pin that fails after the port is a bug in the port, never a reason to edit the pin.
- Import procedure: one commit copies maptitude files unchanged to their new paths, message `chore: import <what> from maptitude@f21800c (0.6.5)`; a separate commit renames; later commits adapt the build.
- Tests never use the network. clang-format, clang-tidy, ruff and mypy cover new code.
- vrzn owns version strings (`vrzn bump minor -y`). vallis-bio's exact `vallis-chem==` pin (both places in `pyproject.toml`) is edited by hand to match.
- Commits: no `Co-Authored-By` or AI attribution lines; before each commit run `git diff --cached | python3 ~/.claude/scripts/realval-scan.py` and expect `hits: 0`. Nothing is pushed or published. Minor review findings go to the repository's `BACKLOG.md` unless the fix is one line.
- **Merge-expected files:** `CHANGELOG.md`, `BACKLOG.md`

## Review Focus

- A Python caller passes an `oegrid.OEScalarGrid` (or a molecule) where `vallis.chem.grid` expects an `OESkewGrid`: expect `TypeError` naming `OESkewGrid`, never a crash. Pinned in Task 4.
- vallis-chem's existing io grid paths (cube read and write with `OEScalarGrid`) keep working after `openeye_typemaps.i` gains `OESkewGrid` typemaps. Pinned in Task 4 by running io's existing grid tests.
- A `UnitCell` or `SymOp` built in `vallis.chem.grid` is passed to `vallis.bio.density.fc_density`: it is accepted as is, with no conversion or copy into a second class. Pinned in Task 9.
- A fresh process imports `vallis.bio.density` before anything imports `vallis.chem.grid`, then catches a grid failure raised under `rscc`: the class raised is `vallis.chem.grid.GridError`, the same object `vallis.chem.grid` exports. Pinned in Task 9.
- A user migrating imports `maptitude` 0.7.0 and `vallis.bio.density` in one process: both import and both score the same map to the same RSCC. Pinned in Task 12 (skipped when vallis-bio is not installed in maptitude's environment).

## Grounding

The lowercase module layout is not on vallis-chem's `main` yet; the `select-port` branch (worktree `vallis-chem/.worktrees/select-port`) has a complete lowercase module and is cited as such. After the prerequisites merge, re-locate each citation by the construct it names.

- Module registration in CMake: `vallis-chem@select-port:CMakeLists.txt:163-168` (`VALLIS_CHEM_MODULES` list), `:229-239` (`VALLIS_CHEM_select_SOURCES`), `:400-423` (SDK staging copies each `.i` and depends on each `_<m>_python`), `:470-482` (wheel install excludes each `_<m>.py` proxy).
- SWIG extension target: `vallis-chem@select-port:swig/CMakeLists.txt:90-118` (`openeye_add_swig_module` with `-interface _select_ext`, `OUTPUT_NAME _select_ext`, install loop over module names).
- SWIG interface shape (module line, `%include "openeye_typemaps.i"`, `%exception`, version header, `%rename` rule): `vallis-chem@select-port:swig/select.i:1-60`.
- Module error header: `vallis-chem@select-port:include/vallis/chem/select/error.h:1-50` (include guard `VALLIS_SELECT_ERROR_H`, `std::runtime_error` subclass, Doxygen).
- Umbrella header including the shared version header: `vallis-chem@select-port:include/vallis/chem/select.h:1-30`.
- Python module package over the proxy: `vallis-chem@select-port:python/vallis/chem/select/__init__.py:1-40`.
- C++ test target and data-dir define: `vallis-chem@select-port:tests/cpp/select/CMakeLists.txt:1-22`.
- Per-module Python base exception: `vallis-chem@main:swig/MolIO.i:784-790` (`class Error(RuntimeError)` with subclasses).
- C-level exception classes that survive re-import: `maptitude:swig/maptitude.i:40-100` (`MaptitudeAddException`, the `%init` block).
- OESkewGrid and mask typemaps to move: `maptitude:swig/maptitude.i:285-360` (type checker and return helper), `:596-611` (ref, nullable and `out` typemaps, `OEUnaryPredicate<OEAtomBase>`); target macros `vallis-chem@main:swig/openeye_typemaps.i:164-205` (`DEFINE_OE_TYPE_CHECKER`).
- `%import` of a vallis-chem interface from vallis-bio: `vallis-bio@main:swig/StructureHealth.i:18-45`; its extension target `vallis-bio@main:swig/CMakeLists.txt:47-55`.
- Import and rename commits: `vallis-bio` commits `a664607` (`chore: import the protein half of oehealth@31aa4dc`) and `1a99539` (the rename).
- vallis-bio C++ test target: `vallis-bio@main:tests/cpp/StructureHealth/CMakeLists.txt:1-30`.
- PocketFFT and OpenMP wiring to move: `maptitude:CMakeLists.txt:99` (`find_package(OpenMP)`), `:126-138` (PRIVATE include, `POCKETFFT_NO_MULTITHREADING`), `:148-151` (OpenMP link and define); nanoflann fetch `:39-44`.
- OpenMP CI assertion to move: `maptitude:.github/workflows/cpp-tests.yml:110-140`; destination job `vallis-bio@main:.github/workflows/build-wheels.yml:616-630`.
- maptitude test data defines: `maptitude:tests/cpp/CMakeLists.txt` (`MAPTITUDE_TEST_DATA_DIR`, `MAPTITUDE_TEST_ASSET_DIR`).
- Wheel build and check: `vallis-bio@main:scripts/build_python.py`, `scripts/check_wheel.py manifest` (used at `build-wheels.yml:140-175`).

---

## Stage 1: Prerequisites

### Task 1: Prerequisite check

**Risk tier:** low — no code: reads repository state and runs existing suites

**Depends on:** none

**Files:** none changed

- [ ] **Step 1: Check vallis-chem.** On vallis-chem `main`: `git branch --merged main` lists `fingerprint-integration`, `include/vallis/chem/io/` and `include/vallis/chem/health/` exist, and `include/vallis/chem/MolIO/` does not. Record the version header's new path (select-port used `vallis/chem/MolIO/version.h`) and the name of the module list variable in `CMakeLists.txt`.
- [ ] **Step 2: Check vallis-bio.** On vallis-bio `main`: no `include/vallis/bio/StructureHealth/`; the health module is under `include/vallis/bio/<name>/`. Record `<name>` (expected `health`).
- [ ] **Step 3: Run both suites.** In each repository, configure with its user preset, build, then run `ctest --test-dir <build dir> --output-on-failure` and `.venv/bin/python -m pytest tests/python -q`. Expected: all pass.
- [ ] **Step 4: Report.** If any check fails, stop with status BLOCKED naming the failed check; do not start Task 2. Otherwise report the recorded paths; later tasks use them where this plan writes `<version header>` and `<module list>`.

## Stage 2: vallis-chem `grid` in C++

### Task 2: Import maptitude's grid code into vallis-chem

**Risk tier:** low — mechanical copy, no edits

**Depends on:** Task 1

**Files (vallis-chem, all created by copying maptitude files byte for byte):**
- `include/vallis/chem/grid/grid.h` ← `include/maptitude/Grid.h`
- `include/vallis/chem/grid/grid_ops.h` ← `include/maptitude/GridOps.h`
- `include/vallis/chem/grid/map_io.h` ← `include/maptitude/MapIO.h`
- `include/vallis/chem/grid/detail/map_io_helpers.h` ← `include/maptitude/detail/MapIOHelpers.h`
- `include/vallis/chem/grid/unit_cell.h` ← `include/maptitude/UnitCell.h`
- `include/vallis/chem/grid/symop.h` ← `include/maptitude/SymOp.h`
- `include/vallis/chem/grid/error.h` ← `include/maptitude/Error.h`
- `src/grid/grid.cpp`, `grid_ops.cpp`, `map_io.cpp`, `unit_cell.cpp`, `symop.cpp` ← `src/Grid.cpp`, `GridOps.cpp`, `MapIO.cpp`, `UnitCell.cpp`, `SymOp.cpp`
- `tests/cpp/grid/` ← `tests/cpp/`: `test_interpolation.cpp`, `test_map_io.cpp`, `test_unit_cell.cpp`, `test_symop.cpp`, `test_fixtures.cpp`, `test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_input_validation.cpp`, `fixtures.h`, `grid_summary.h`, `pin_values.h`, `generate_pins.cpp`
- `tests/python/grid/` ← `tests/python/`: `test_map_io.py`, `test_grid_wrapper.py`, `test_exceptions.py`, `test_package_imports.py`, `test_gemmi_control.py`, `conftest.py`
- `tests/data/grid/` ← `tests/data/test_map.ccp4`, `tests/data/make_test_map.py`, and from `tests/assets/mapq/`: `1d26_2fofc.ccp4`, `340d_2fofc.ccp4`, `3q9g_2fofc.ccp4`, `390_emd_30342_A_z4.mrc`

- [ ] **Step 1: Check the data list.** In maptitude, list every file the tests above open (`grep -n "_ASSET_DIR\|TEST_DATA_DIR\|TEST_ASSET_DIR\|\.ccp4\|\.mrc\|\.cif" <files>`), keeping only the cases that stay in vallis-chem (Task 3's split). Expected: the four mapq maps and `test_map.ccp4`. Add any file found missing to the list above in this plan (a fact correction, committed with the plan) before copying.
- [ ] **Step 2: Create branch `maptitude-grid`** from vallis-chem `main`, then copy the files with `cp`, unchanged.
- [ ] **Step 3: Verify.** `cmp` each copy against its maptitude source; expected: no output. Nothing is added to CMake yet.
- [ ] **Step 4: Commit.** `chore: import maptitude's grid code from maptitude@f21800c (0.6.5)`.

### Task 3: Rename and build `grid` in C++

**Risk tier:** standard — multi-file rename plus new library sources and a test target

**Depends on:** Task 2

**Files (vallis-chem):**
- Modify: every file from Task 2 under `include/vallis/chem/grid/`, `src/grid/`, `tests/cpp/grid/`
- Create: `include/vallis/chem/grid.h` (umbrella), `tests/cpp/grid/CMakeLists.txt`
- Modify: `CMakeLists.txt` (`<module list>` gains `grid`; new `VALLIS_CHEM_grid_SOURCES`), `tests/cpp/CMakeLists.txt` (`add_subdirectory(grid)`), `scripts/lint_cpp.sh` (`lint_dirs` gains `include/vallis/chem/grid`, `include/vallis/chem/grid.h`, `src/grid`, `tests/cpp/grid`)

**Interfaces:**
- Produces (namespace `vallis::chem::grid`, internal helpers in `vallis::chem::grid::detail`), every declaration with maptitude's exact signature and behavior:
  - `grid.h`: `GridParams`, `CellPeriods`, `UnitCellParams`, `get_grid_params`, `get_unit_cell`, `grid_node_origin`, `grid_fractional_index`, `grid_contains`, `interpolate_density_at`, `require_commensurate_cell`, `interpolate_density_periodic_at`, `same_grid_geometry`, `grid_to_vector`, `vector_to_grid`, `interpolate_density`, `interpolate_density_batch`, `interpolate_density_periodic`, `interpolate_density_periodic_batch`, `get_atom_grid_points`
  - `grid_ops.h`: `enum class MapOp { ADD, SUBTRACT, MIN, MAX }`, `void scale_map(OESystem::OESkewGrid&, double)`, `OESystem::OESkewGrid* combine_maps(const OESystem::OESkewGrid&, const OESystem::OESkewGrid&, MapOp)`. Not here: `diff_to_calc`, `wrap_and_pad_grid`, `PAD_INTERVAL_COUNT_TOL` (Task 8).
  - `map_io.h`: `OriginSource`, `MapFile`, `read_map`, `write_map`, `MAP_VERIFY_TOL`, `compare_written_map`, `MAP_PLACEMENT_SLACK`, `compare_placement_records`
  - `unit_cell.h`: `UnitCell`, `validate_cell`; `symop.h`: `SymOp` (`Parse`, `ParseAll`, `Apply`, `ToString`)
  - `error.h`: `GridError`, `CellError`, `SymOpError` (each `: public std::runtime_error`). Not here: `StructureError`, `require_usable_resolution` (Task 8).
  - Umbrella `vallis/chem/grid.h` includes the six public headers (`grid.h`, `grid_ops.h`, `map_io.h`, `unit_cell.h`, `symop.h`, `error.h`) and `<version header>`.

**Mirror:** `vallis-chem@select-port:include/vallis/chem/select/error.h:1-50` and `select.h:1-30` for guards, namespace and umbrella; `CMakeLists.txt:229-239` and `tests/cpp/select/CMakeLists.txt:1-22` for wiring.

- [ ] **Step 1: Rename commit.** Replace `namespace Maptitude` with `namespace vallis::chem::grid` (and `Maptitude::detail` with `vallis::chem::grid::detail`), `#include "maptitude/X.h"` with the new paths, include guards `MAPTITUDE_X_H` with `VALLIS_GRID_X_H`. Delete from `error.h` `StructureError` and `require_usable_resolution` (no grid header declares an identifier named `ERROR`, so the `push_macro` guard from record `2026-11-18-public-headers-guard-against-the-windows-error-macro.md` is not needed; `NOGDI` stays on the targets); delete from `grid_ops.h`/`grid_ops.cpp` `diff_to_calc`, `wrap_and_pad_grid` and `PAD_INTERVAL_COUNT_TOL`. Commit `refactor: rename maptitude's grid code to vallis::chem::grid`.
- [ ] **Step 2: Split the mixed C++ tests.** Delete from `tests/cpp/grid/` every case listed for vallis-bio in the Appendix (`test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_input_validation.cpp`). In `pin_values.h` keep only `GRIDOPS_SCALE_*`, `GRIDOPS_ADD_*`, `GRIDOPS_SUBTRACT_*`, `GRIDOPS_MIN_*`, `GRIDOPS_MAX_*`; in `generate_pins.cpp` keep only the code that prints those. `test_fixtures.cpp` stays whole (its one `diff_to_calc` mention is a comment).
- [ ] **Step 3: Wire the build.** Add `grid` to `<module list>` and `VALLIS_CHEM_grid_SOURCES` with the five `src/grid/*.cpp`. Add maptitude's GCC-older-than-9 `stdc++fs` link to `vallis_chem` if vallis-chem has no such link already. Add `vallis_chem_grid_tests` (the eight test sources) linking `vallis_chem` and `GTest::gtest_main`, with `VALLIS_GRID_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/grid"` replacing both `MAPTITUDE_TEST_DATA_DIR` and `MAPTITUDE_TEST_ASSET_DIR`, plus `$<$<PLATFORM_ID:Windows>:NOGDI>`; add `vallis_chem_grid_pin_generator` from `generate_pins.cpp`; `gtest_discover_tests(vallis_chem_grid_tests PROPERTIES TIMEOUT 60)`.
- [ ] **Step 4: Build and run.** `cmake --build <build dir>` then `ctest --test-dir <build dir>/tests/cpp/grid --output-on-failure` (corrected 2026-12-22: test names carry no module prefix, so `-R grid` selects nothing). Expected: every case passes; the `GRIDOPS_*` characterization pins match unchanged.
- [ ] **Step 5: Run the pin generator.** `diff <(<build dir>/tests/cpp/grid/vallis_chem_grid_pin_generator) tests/cpp/grid/pin_values.h`. Expected: no output (the generator writes the whole header, so its guard and namespace names are renamed along with `pin_values.h`).
- [ ] **Step 6: Run the whole C++ suite and the C++ linters.** `ctest --test-dir <build dir> --output-on-failure`, then `bash scripts/lint_cpp.sh <build dir>`. Expected: all tests pass; the linters report nothing. Fix lint findings in the imported code in this task; the import commit stays unchanged.
- [ ] **Step 7: Commit.** `feat: build vallis::chem::grid and its C++ tests`.

## Stage 3: vallis-chem `grid` bindings

### Task 4: `_grid_ext`, OESkewGrid typemaps and grid exceptions

**Risk tier:** standard — shared typemap file used by every vallis-chem extension and by vallis-bio

**Depends on:** Task 3

**Files (vallis-chem):**
- Modify: `swig/openeye_typemaps.i`
- Create: `swig/grid.i`, `python/vallis/chem/grid/__init__.py` (re-exports only, helpers come in Task 5)
- Modify: `swig/CMakeLists.txt`, `CMakeLists.txt` (SDK copies `grid.i`, SDK depends on `_grid_python`, wheel excludes `_grid.py`)
- Test: `tests/python/grid/test_grid_wrapper.py`, `tests/python/grid/test_exceptions.py`, `tests/python/grid/test_typemaps.py` (new)

**Interfaces:**
- Consumes: Task 3's headers.
- Produces:
  - In `openeye_typemaps.i`: `DEFINE_OE_TYPE_CHECKER(oeskewgrid, "openeye.oegrid", "OESkewGrid")`; ref and nullable-pointer typemaps for `OESystem::OESkewGrid`; `%typemap(out) OESystem::OESkewGrid*` built on a helper `_vallis_wrap_as_oe_skew_grid` that checks the constructed object's SWIG type name before using its pointer; nullable-pointer typemaps for `OESystem::OEUnaryPredicate<OEChem::OEAtomBase>` (error text `"Expected OEUnaryAtomPred or None for mask parameter."`). Ported from maptitude's helpers with the `_maptitude_` prefix changed to `_vallis_`.
  - Python module `vallis.chem._grid` (extension `_grid_ext`), `%module(package="vallis.chem") _grid`.
  - Python exceptions created in `_grid_ext`'s `%init` with the `MaptitudeAddException` pattern (cached statics, reused on re-import): `vallis.chem.grid.Error` (base `Exception`), `GridError`, `CellError`, `SymOpError` (base `Error`), each with `__module__ == "vallis.chem.grid"`. `%exception` maps the C++ `GridError`, `CellError`, `SymOpError` to them, `std::invalid_argument` to `ValueError` where maptitude did, other `std::exception` to `RuntimeError`.
  - `vallis.chem.grid` re-exports every class, enum and function of `_grid` plus the four exceptions, all listed in `__all__`.

**Mirror:** `vallis-chem@select-port:swig/select.i:1-60` (interface shape); `maptitude:swig/maptitude.i:40-100` (exception `%init`) and `:285-360`, `:596-611` (typemaps); `vallis-chem@select-port:swig/CMakeLists.txt:90-118`.

- [ ] **Step 1: Write the failing typemap tests** in `tests/python/grid/test_typemaps.py`:

```python
def test_scalar_grid_where_skew_grid_expected_raises_type_error():
    with pytest.raises(TypeError, match="OESkewGrid"):
        grid.get_grid_params(oegrid.OEScalarGrid())

def test_molecule_where_skew_grid_expected_raises_type_error():
    with pytest.raises(TypeError, match="OESkewGrid"):
        grid.scale_map(oechem.OEGraphMol(), 2.0)

def test_combine_maps_returns_a_native_oegrid_object():
    out = grid.combine_maps(a, b, grid.MapOp.ADD)   # a, b: two 5x5x5 OESkewGrids, same geometry
    assert type(out) is oegrid.OESkewGrid
```

- [ ] **Step 2: Adapt the ported Python tests.** In `test_grid_wrapper.py` delete the two vallis-bio cases (Appendix) and change `import maptitude` to `from vallis.chem import grid`. In `test_exceptions.py` keep the vallis-chem cases (Appendix), parametrize over `["GridError", "CellError", "SymOpError"]`, assert the base is `grid.Error` (was `MaptitudeError`), check `__module__ == "vallis.chem.grid"`, and keep the layer-identity check across `vallis.chem._grid_ext`, `vallis.chem._grid` and `vallis.chem.grid`. Add `test_grid_error_is_raised_with_its_own_type`, which calls `grid.read_map` on a missing path and expects exactly `grid.GridError`.
- [ ] **Step 3: Run them to verify they fail.** `.venv/bin/python -m pytest tests/python/grid -q`. Expected: import error for `vallis.chem.grid`.
- [ ] **Step 4: Implement** the typemaps, `swig/grid.i` (the grid portion of `maptitude:swig/maptitude.i`, minus density declarations and minus the runtime loader), the extension target, the SDK and wheel entries, and the re-exporting `__init__.py`.
- [ ] **Step 5: Run the grid Python tests.** Expected: all pass.
- [ ] **Step 6: Run io's grid tests and the whole Python suite.** `.venv/bin/python -m pytest tests/python -q` (io's cube tests included). Expected: all pass, so `OEScalarGrid` handling did not change.
- [ ] **Step 7: Commit.** `feat: wrap vallis.chem.grid with OESkewGrid typemaps and module exceptions`.

### Task 5: Python helpers, map I/O tests, gemmi control and SDK check

**Risk tier:** standard — Python API layer plus packaging

**Depends on:** Task 4

**Files (vallis-chem):**
- Modify: `swig/grid.i` (`%pythoncode`) or `python/vallis/chem/grid/__init__.py`, following where select puts its helpers
- Modify: `pyproject.toml` (`dev` extra gains `gemmi>=0.7.5`)
- Test: `tests/python/grid/test_map_io.py`, `test_gemmi_control.py`, `test_package_imports.py`, `conftest.py`

**Interfaces:**
- Produces: `class MapFile(tuple)` (a 2-tuple `(grid, symops)` with `.grid` and `.symops` properties and maptitude's `__repr__`, exported in `__all__`); `read_map(path, tiebreak=OriginSource.ORIGIN_RECORD) -> MapFile`; `write_map(path, grid, symops="") -> None`; `parse_symop(s) -> SymOp`; `parse_symops(text) -> list[SymOp]`, each with maptitude 0.6.5's argument checks and errors.

- [ ] **Step 1: Adapt the tests.** In `test_map_io.py` delete the four vallis-bio cases and the `_padded_sub_box` helper (Appendix); point `_ASSET_DIR` and the data path at `tests/data/grid`; change imports to `vallis.chem.grid`. In `test_gemmi_control.py` change paths and imports only. In `test_package_imports.py` delete `test_import_uses_user_cache_for_broken_openeye_runtime_compat_symlink` (maptitude's own loader; vallis-chem's loader has its own tests) and point the other two cases at `vallis.chem.grid`. Merge maptitude's `conftest.py` fixtures into the grid test directory without overriding vallis-chem's root `conftest.py`.
- [ ] **Step 2: Run them to verify they fail.** Expected: `ImportError` or `AttributeError` for `MapFile`, `read_map` or `parse_symops`.
- [ ] **Step 3: Implement `MapFile` and the four helpers** with maptitude's code from the `%pythoncode` blocks in `maptitude:swig/maptitude.i` (`MapFile` at about line 1558, `read_map`, `write_map`, `parse_symop`, `parse_symops`).
- [ ] **Step 4: Run.** `uv pip install "gemmi>=0.7.5"` into `.venv`, then `.venv/bin/python -m pytest tests/python/grid -q`. Expected: all pass.
- [ ] **Step 5: Check the SDK.** Build, then confirm `python/vallis/chem/_sdk/include/vallis/chem/grid/` holds the six public headers and `detail/map_io_helpers.h`, and `_sdk/swig/` holds `grid.i` and the new `openeye_typemaps.i`. Expected: present.
- [ ] **Step 6: Commit.** `feat: add vallis.chem.grid's map I/O and symmetry helpers`.

## Stage 4: vallis-chem release prep

### Task 6: vallis-chem docs and version

**Risk tier:** low — documentation, backlog and a vrzn bump

**Depends on:** Task 5

**Files (vallis-chem):** `README.md` (a `grid` section with a read, interpolate and write example), `CHANGELOG.md`, `BACKLOG.md`, files vrzn changes

- [ ] **Step 1: Write the README section and CHANGELOG entry**, naming maptitude 0.6.5 as the source.
- [ ] **Step 2: Add the BACKLOG entry:** roadmap phase 4 plans symmetry mates from `io::structure::Crystal` and gemmi's space-group tables; its design checkpoint decides whether they use `grid::SymOp` and `grid::UnitCell` and whether `Crystal` converts to `UnitCell`.
- [ ] **Step 3: Bump.** `vrzn bump minor -y`.
- [ ] **Step 4: Full verification.** Rebuild, `ctest --test-dir <build dir> --output-on-failure`, `.venv/bin/python -m pytest tests/python -q`, `bash scripts/lint_cpp.sh <build dir>`, `ruff check python tests`, `mypy python/vallis/chem/grid`. Expected: all pass, linters silent.
- [ ] **Step 5: Build and check the wheel.** `.venv/bin/python scripts/build_python.py --clean`, then `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_chem-*.whl`. Expected: pass, and `unzip -l` shows `vallis/chem/_grid_ext*`, `vallis/chem/_grid.py`, `vallis/chem/grid/__init__.py`, `vallis/chem/_sdk/include/vallis/chem/grid/map_io.h` and `vallis/chem/_sdk/swig/grid.i`.
- [ ] **Step 6: Smoke-test the installed wheel.** `uv venv $TMPDIR/chem-wheel --python 3.12`, install `openeye-toolkits` from OpenEye's index alone, then the wheel, then run `$TMPDIR/chem-wheel/bin/python -c "from vallis.chem import grid; g, s = grid.read_map('tests/data/grid/1d26_2fofc.ccp4'); print(grid.get_grid_params(g).x_dim)"`. Expected: prints a positive node count.
- [ ] **Step 7: Commit.** `docs: document vallis.chem.grid and release it as a minor version`.

## Stage 5: vallis-bio `density` in C++

### Task 7: Import maptitude's density code into vallis-bio

**Risk tier:** low — mechanical copy, no edits

**Depends on:** Task 6

**Files (vallis-bio, all copied byte for byte):**
- `include/vallis/bio/density/scattering_factors.h`, `density_calculator.h`, `metric.h`, `result.h`, `residue.h`, `error.h` ← `ScatteringFactors.h`, `DensityCalculator.h`, `Metric.h`, `DensityScoreResult.h`, `Residue.h`, `Error.h`
- `include/vallis/bio/density/rscc_options.h`, `rsr_options.h`, `qscore_options.h`, `coverage_options.h` ← `RsccOptions.h`, `RsrOptions.h`, `QScoreOptions.h`, `CoverageOptions.h` (Task 8 merges them into `options.h`)
- `include/vallis/bio/density/map_ops.h` ← `GridOps.h`; `src/density/map_ops.cpp` ← `src/GridOps.cpp` (Task 8 keeps only the two density functions)
- `src/density/` ← `ScatteringFactors.cpp`, `DensityCalculator.cpp`, `Metric.cpp`, `DensityScoreResult.cpp`, `Residue.cpp`, `SpatialIndex.cpp`; `src/density/detail/spatial_index.h` ← `include/maptitude/SpatialIndex.h`; `src/density/detail/scoring_helpers.h` ← `include/maptitude/detail/ScoringHelpers.h`
- `third_party/pocketfft/` ← maptitude's `third_party/pocketfft/` (header and `LICENSE`)
- `tests/cpp/density/` ← `test_density_calculator_characterization.cpp`, `test_metric_characterization.cpp`, `test_metric_analytic.cpp`, `test_scoring_helpers.cpp`, `test_scattering_factors.cpp`, `test_residue.cpp`, `test_density_score_result.cpp`, `test_spatial_index.cpp`, `test_grid_io.cpp`, `test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_input_validation.cpp`, `fixtures.h`, `grid_summary.h`, `pin_values.h`, `generate_pins.cpp`
- `tests/python/density/` ← `test_validation.py`, `test_maptitude.py`, `test_mask_typemap.py`, `test_wrapper_hygiene.py`, `test_exceptions.py`, `test_package_imports.py`, `test_map_io.py`, `test_grid_wrapper.py`, `conftest.py`
- `tests/data/density/` ← `tests/data/test_map.ccp4`, `make_test_map.py`, and from `tests/assets/mapq/`: `1d26.cif`, `1d26_2fofc.ccp4`, `340d.cif`, `340d_2fofc.ccp4`, `3q9g.cif`, `3q9g_2fofc.ccp4`, `390_emd_30342_A_z4.mrc`, `390_7cec_A100.cif`, `390_7cec_A100__Q__390_emd_30342_A_z4.cif`, `390_7cec_A100__Q__390_emd_30342_A_z4_All.txt`

- [ ] **Step 1: Check the data list** as in Task 2 Step 1, against the cases that land in vallis-bio. Correct the list in this plan if it differs.
- [ ] **Step 2: Create branch `maptitude-density`** from vallis-bio `main`; copy the files with `cp`.
- [ ] **Step 3: Verify** with `cmp` against the sources. Expected: no output.
- [ ] **Step 4: Commit.** `chore: import maptitude's density code from maptitude@f21800c (0.6.5)`.

### Task 8: Rename and build `density` in C++

**Risk tier:** standard — new third-party dependencies, build wiring and a multi-file rename

**Depends on:** Task 7

**Files (vallis-bio):**
- Modify: every file from Task 7 under `include/vallis/bio/density/`, `src/density/`, `tests/cpp/density/`
- Create: `include/vallis/bio/density.h` (umbrella), `include/vallis/bio/density/options.h` (the four options headers merged; delete the four), `src/density/detail/miller.h`, `tests/cpp/density/CMakeLists.txt`, `LICENSES/pocketfft-BSD-3-Clause.txt` (copy of `third_party/pocketfft/LICENSE`)
- Modify: `CMakeLists.txt`, `tests/cpp/CMakeLists.txt`, `pyproject.toml` (`license-files` gains the PocketFFT license; both `vallis-chem==` pins), `.github/workflows/build-wheels.yml` (`VALLIS_CHEM_VERSION`), `scripts/lint_cpp.sh` (`lint_dirs` gains `include/vallis/bio/density`, `include/vallis/bio/density.h`, `src/density`, `tests/cpp/density`)

**Interfaces:**
- Consumes: Task 3's `vallis::chem::grid` headers through the vallis-chem SDK (`#include "vallis/chem/grid.h"`), including `UnitCell`, `SymOp`, `GridError`, `CellError`.
- Produces (namespace `vallis::bio::density`; internal in `vallis::bio::density::detail`), maptitude's exact signatures and behavior:
  - `scattering_factors.h`: `CromerMannCoeffs`, `ScatteringFactorEntry`, `get_scattering_factors`, `get_scattering_factor_table`
  - `density_calculator.h`: `DensityCalculator(const grid::UnitCell&, const std::vector<grid::SymOp>&)` and `Calculate(...)` as in maptitude
  - `detail/miller.h`: `detail::MillerIndex`, `std::vector<detail::MillerIndex> detail::generate_miller_indices(double a, double b, double c, double resolution)` (renamed from `GenerateMillerIndices`; every caller and test updated)
  - `map_ops.h`: `constexpr double PAD_INTERVAL_COUNT_TOL = 1e-6;`, `OESystem::OESkewGrid* diff_to_calc(const OESystem::OESkewGrid& obs_grid, const OESystem::OESkewGrid& diff_grid)`, `OESystem::OESkewGrid* wrap_and_pad_grid(const OESystem::OESkewGrid& grid, OEChem::OEMolBase& mol, double cell_a, double cell_b, double cell_c, double padding = 3.0)`
  - `metric.h`: `rscc`, `rsr`, `qscore`, `ediam`, `coverage`; `options.h`: `RsccOptions`, `RsrOptions`, `QScoreOptions`, `CoverageOptions`, `AtomRadius`, `RadialSampling`
  - `result.h`: `DensityScoreResult`; `residue.h`: `Residue` and its `std::hash` specialization
  - `error.h`: `StructureError : public std::runtime_error`, `require_usable_resolution(double)` (throws `grid::GridError` as maptitude threw `GridError`)
  - Umbrella `vallis/bio/density.h` includes the public headers.

**Mirror:** `vallis-bio@main:CMakeLists.txt` (`VALLIS_BIO_SOURCES`, `target_link_libraries(vallis_bio ...)`); `maptitude:CMakeLists.txt:39-44`, `:99`, `:126-151`; `vallis-bio@main:tests/cpp/StructureHealth/CMakeLists.txt:1-30`.

- [ ] **Step 0: Point vallis-bio at the new vallis-chem.** Set both `vallis-chem==` pins in `pyproject.toml` and `VALLIS_CHEM_VERSION` in `build-wheels.yml` to Task 6's version; reinstall vallis-chem into vallis-bio's `.venv` (`uv pip install --config-settings editable_mode=compat -e ../vallis-chem/python`); delete the CMake cache and reconfigure. Expected: configure succeeds and `.venv/bin/python -c "import vallis.chem as c; print(c.__version__)"` prints Task 6's version. Commit `build: depend on vallis-chem <version>`.
- [ ] **Step 1: Rename commit.** Namespaces, include paths and guards (`VALLIS_DENSITY_X_H`); references to grid types become `vallis::chem::grid::` (or a namespace alias `namespace grid = vallis::chem::grid;` inside `vallis::bio::density`); merge the four options headers into `options.h`; `map_ops.h`/`.cpp` keep only `PAD_INTERVAL_COUNT_TOL`, `diff_to_calc`, `wrap_and_pad_grid`; `error.h` keeps only `StructureError` and `require_usable_resolution`; move `MillerIndex` and `GenerateMillerIndices` out of `density_calculator.h` into `src/density/detail/miller.h` and rename the function to `generate_miller_indices`; `test_input_validation.cpp` includes `detail/miller.h` for its Miller cases. Commit `refactor: rename maptitude's density code to vallis::bio::density`.
- [ ] **Step 2: Split the mixed C++ tests.** Keep in `tests/cpp/density/` only the Appendix's vallis-bio cases of `test_grid_ops.cpp`, `test_grid_ops_characterization.cpp`, `test_input_validation.cpp`. In `pin_values.h` delete the `GRIDOPS_SCALE/ADD/SUBTRACT/MIN/MAX_*` pins (they live in vallis-chem) and keep everything else; trim `generate_pins.cpp` to match.
- [ ] **Step 3: Wire the build.** Add the `src/density/*.cpp` to `VALLIS_BIO_SOURCES`; `PRIVATE` include of `third_party/pocketfft` and `PRIVATE POCKETFFT_NO_MULTITHREADING`, with maptitude's comment on why; FetchContent `nanoflann` (`https://github.com/jlblancoc/nanoflann.git`, tag `v1.5.5`, shallow) linked `PRIVATE`; `find_package(OpenMP)` and, when found, `PRIVATE OpenMP::OpenMP_CXX` and `VALLIS_BIO_USE_OPENMP` (rename `MAPTITUDE_USE_OPENMP` in the sources); `OpenEye::OEGrid` added to the `PUBLIC` links; `src/density` added to the private include directories so `detail/` headers resolve. Test target `vallis_bio_density_tests` with `VALLIS_DENSITY_TEST_DATA_DIR="${PROJECT_SOURCE_DIR}/tests/data/density"` replacing both maptitude data defines, `NOGDI` on Windows, `${PROJECT_SOURCE_DIR}/src/density` and `${CMAKE_CURRENT_SOURCE_DIR}` on its private include path (the Miller cases call `detail::generate_miller_indices`), linked as the existing vallis-bio test target is (including its Linux `--no-as-needed` handling); pin generator `vallis_bio_density_pin_generator`.
- [ ] **Step 4: Build and run.** `cmake --build <build dir>`, then `ctest --test-dir <build dir>/tests/cpp/density --output-on-failure` (corrected 2026-12-22: test names carry no module prefix, so `-R density` selects nothing). Expected: every case passes; all FC, metric and `GRIDOPS_DIFF_TO_CALC_*` pins match unchanged.
- [ ] **Step 5: Run the pin generator.** `diff <(<build dir>/tests/cpp/density/vallis_bio_density_pin_generator) tests/cpp/density/pin_values.h`. Expected: no output.
- [ ] **Step 6: Run the whole C++ suite and the C++ linters.** `ctest --test-dir <build dir> --output-on-failure`, then `bash scripts/lint_cpp.sh <build dir>`. Expected: all tests pass, health included; linters silent.
- [ ] **Step 7: Commit.** `feat: build vallis::bio::density with PocketFFT, nanoflann and optional OpenMP`.

## Stage 6: vallis-bio `density` bindings

### Task 9: `_density_ext`, cross-module exceptions and Python helpers

**Risk tier:** standard — cross-extension types and exception identity

**Depends on:** Task 8

**Files (vallis-bio):**
- Create: `swig/density.i`, `python/vallis/bio/density/__init__.py`
- Modify: `swig/CMakeLists.txt`, `CMakeLists.txt` (wheel install excludes `_density.py`)
- Test: `tests/python/density/` (all files from Task 7), plus `tests/python/density/test_cross_module.py` (new)

**Interfaces:**
- Consumes: vallis-chem SDK `grid.i` and `openeye_typemaps.i` (Task 4/5), `vallis.chem.grid` exceptions.
- Produces:
  - `vallis.bio._density` (extension `_density_ext`), `%module(package="vallis.bio") _density`, which `%include`s `openeye_typemaps.i` and the STL typemaps first, then `%import "grid.i"`.
  - `vallis.bio.density.Error` (base `Exception`) and `StructureError(Error)`, created in `%init` with the cached-static pattern, `__module__ == "vallis.bio.density"`.
  - `%init` imports `vallis.chem.grid` and caches its `GridError`, `CellError`, `SymOpError`; `%exception` raises those cached objects for the C++ grid exceptions, `StructureError` for `density::StructureError`, and maptitude's mappings for the rest.
  - `vallis.bio.density` re-exports all classes, enums and functions plus `Error` and `StructureError`, and provides `fc_density(obj, obs_grid, resolution, cell, mask=None, k_sol=0.35, b_sol=46.0, symops=None, include_h=False, n_scale_shells=1)`, `rscc`, `rsr`, `qscore`, `ediam`, `coverage` (keywords `mask=`, `calc_grid=`, `options=`) with maptitude 0.6.5's code and checks. `ResidueDoubleMap` and maptitude's Python extensions for `Residue` and `DensityScoreResult` come along.

**Mirror:** `vallis-bio@main:swig/StructureHealth.i:18-45` and `swig/CMakeLists.txt:47-55`; `maptitude:swig/maptitude.i:40-100`.

- [ ] **Step 1: Write the failing cross-module tests** in `test_cross_module.py`:

```python
def test_grid_error_under_rscc_is_the_chem_class(scoring_inputs):
    mol, obs, _ = scoring_inputs
    with pytest.raises(vallis.chem.grid.GridError) as info:
        density.rscc(mol, obs, 2.0)   # no calc_grid: density code throws grid::GridError
    assert type(info.value) is vallis.chem.grid.GridError
    assert "calc_grid is required" in str(info.value)

def test_density_imported_first_still_raises_the_chem_class():
    # subprocess: import vallis.bio.density, trigger the GridError, then import
    # vallis.chem.grid and assert the caught type is vallis.chem.grid.GridError
    result = subprocess.run([sys.executable, "-c", SCRIPT], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr

def test_unit_cell_from_grid_is_accepted_by_fc_density(fc_inputs):
    mol, obs, _ = fc_inputs   # build the cell from vallis.chem.grid, not the fixture's
    edges = vallis.chem.grid.get_unit_cell(obs)
    cell = vallis.chem.grid.UnitCell(edges.a, edges.b, edges.c, 90.0, 90.0, 90.0)
    out = density.fc_density(mol, obs, 2.0, cell, symops=[vallis.chem.grid.SymOp.parse("x,y,z")])
    assert type(out) is oegrid.OESkewGrid

def test_structure_error_is_not_a_grid_error():
    assert not issubclass(density.StructureError, vallis.chem.grid.Error)
```

Fixtures for these tests: `scoring_inputs` (returning `mol, obs, calc`) and `fc_inputs` (returning `mol, obs, cell`, with the cell now a `vallis.chem.grid.UnitCell`) are copied from `test_wrapper_hygiene.py`. maptitude's `rscc` without `calc_grid` throws `GridError` from density code, which is why density's sources throw `grid::GridError` and the extension must map it to the chem class.

- [ ] **Step 2: Adapt the ported tests.** Change `maptitude` imports to `vallis.bio.density` (and `vallis.chem.grid` for grid names such as `read_map`, `UnitCell`, `parse_symops`); data paths to `tests/data/density`; rename `test_maptitude.py` to `test_density.py`; in `test_map_io.py` keep only the Appendix's four vallis-bio cases and the `_padded_sub_box` helper they use, and in `test_grid_wrapper.py` only its two vallis-bio cases; in `test_exceptions.py` keep the per-package assertions for `["StructureError"]` against base `density.Error` and `test_structure_error_is_raised_with_its_own_type`, and keep `test_grid_error_is_raised_with_its_own_type` asserting `vallis.chem.grid.GridError`; in `test_package_imports.py` keep the two non-loader cases pointed at `vallis.bio.density`. Python methods are snake_case now (`UnitCell.volume()`), so update method calls.
- [ ] **Step 3: Run them to verify they fail.** `.venv/bin/python -m pytest tests/python/density -q`. Expected: import error for `vallis.bio.density`.
- [ ] **Step 4: Implement** `density.i` (the density portion of `maptitude:swig/maptitude.i`, minus the runtime loader and minus declarations now in `grid.i`), the extension target and the package.
- [ ] **Step 5: Run.** `.venv/bin/python -m pytest tests/python -q`. Expected: all pass, health tests included.
- [ ] **Step 6: Commit.** `feat: wrap vallis.bio.density over vallis.chem.grid`.

### Task 10: OpenMP CI assertion and wheel build

**Risk tier:** standard — CI workflow and packaging

**Depends on:** Task 9

**Files (vallis-bio):** `.github/workflows/build-wheels.yml`

- [ ] **Step 1: Add the OpenMP assertion** after "Build the C++ library and tests" in the C++ test job: read `OpenMP_CXX_FLAGS` from `build/cpp/CMakeCache.txt` and fail unless it contains `fopenmp` (the Ubuntu runner has GCC with OpenMP), with maptitude's `set -euo pipefail` and messages.
- [ ] **Step 2: Build a wheel locally.** `.venv/bin/python scripts/build_python.py --clean`. Expected: a wheel in `dist/`; the configure log shows nanoflann fetched (this validates the spec's nanoflann assumption for a local isolated build).
- [ ] **Step 3: Check it.** `.venv/bin/python scripts/check_wheel.py manifest dist/vallis_bio-*.whl`. Expected: pass, and the wheel holds `vallis/bio/_density_ext*`, `vallis/bio/_density.py` and `vallis/bio/density/__init__.py`.
- [ ] **Step 4: Smoke-test the installed wheel.** In a fresh `uv venv $TMPDIR/bio-wheel --python 3.12`, install `openeye-toolkits` from OpenEye's index alone, then Task 6's vallis-chem wheel, then this wheel, and run a script that reads `tests/data/density/1d26_2fofc.ccp4` with `vallis.chem.grid.read_map`, computes `fc_density` for `1d26.cif` at 1.60 Å and prints `rscc(...).overall`. Expected: prints the same value as `test_density.py`'s 1d26 case.
- [ ] **Step 5: Commit.** `ci: assert OpenMP in the vallis-bio C++ job`.

If the wheel build cannot fetch nanoflann, vendor `nanoflann.hpp` v1.5.5 and its license in `third_party/nanoflann/` and include it as PocketFFT is, recording this as `Correction (<date>)` under the spec's nanoflann assumption.

## Stage 7: vallis-bio release prep

### Task 11: vallis-bio docs, backlog, pin and version

**Risk tier:** low — documentation, backlog and version edits

**Depends on:** Task 10

**Files (vallis-bio):** `README.md`, `CHANGELOG.md`, `BACKLOG.md`, files vrzn changes

- [ ] **Step 1: README density section** with maptitude's Quick Start rewritten for `vallis.chem.grid.read_map`, `vallis.chem.grid.UnitCell`, `vallis.bio.density.fc_density` and `rscc`, the orthorhombic-only note, and the maptitude-to-vallis name table from the spec's Architecture section.
- [ ] **Step 2: CHANGELOG entry** naming maptitude 0.6.5 as the source.
- [ ] **Step 3: BACKLOG entries.** (a) Switch `DensityScoreResult::by_residue` to `hierarchy::ResidueKey` when roadmap phase 1 lands: breaking, needs a minor version, and must say how scores at a microheterogeneous position combine, because `ResidueKey` equality ignores the name. (b) Switch `detail::SpatialIndex` to `geometry::NeighborGrid` and drop nanoflann.
- [ ] **Step 4: Bump.** `vrzn bump minor -y` (the `vallis-chem==` pins were set in Task 8).
- [ ] **Step 5: Full verification.** Rebuild, `ctest --test-dir <build dir> --output-on-failure`, `.venv/bin/python -m pytest tests/python -q`, `bash scripts/lint_cpp.sh <build dir>`, `ruff check python tests`, `mypy python/vallis/bio/density`. Expected: all pass.
- [ ] **Step 6: Commit.** `docs: document vallis.bio.density and release it as a minor version`.

## Stage 8: maptitude retirement

### Task 12: maptitude 0.7.0 deprecation release

**Risk tier:** standard — changes import-time behavior of a published package

**Depends on:** Task 11

**Files (maptitude):** `python/maptitude/__init__.py`, `README.md`, files vrzn changes; Test: `tests/python/test_deprecation.py` (new)

- [ ] **Step 1: Create branch `deprecate`** from maptitude `main`.
- [ ] **Step 2: Write the failing tests** in `tests/python/test_deprecation.py`:

```python
def test_import_warns_and_names_the_replacements():
    result = subprocess.run(
        [sys.executable, "-W", "error::DeprecationWarning", "-c", "import maptitude"],
        capture_output=True, text=True)
    assert result.returncode != 0
    assert "vallis.bio.density" in result.stderr
    assert "vallis.chem.grid" in result.stderr

def test_maptitude_and_vallis_score_the_same(rscc_inputs):
    density = pytest.importorskip("vallis.bio.density")
    mol, obs, calc = rscc_inputs
    assert maptitude.rscc(mol, obs, 1.60, calc_grid=calc).overall == pytest.approx(
        density.rscc(mol, obs, 1.60, calc_grid=calc).overall, rel=1e-12)
```

Fixture `rscc_inputs`: `tests/assets/mapq/1d26.cif` read with `oechem`, `1d26_2fofc.ccp4` read with `maptitude.read_map`, and `calc` from `maptitude.fc_density` at 1.60 Å with the cell from `maptitude.get_unit_cell` and 90° angles, as `test_validation.py` builds them.

- [ ] **Step 3: Run to verify the first fails.** `.venv/bin/python -m pytest tests/python/test_deprecation.py -q`. Expected: `test_import_warns_and_names_the_replacements` fails; the second is skipped unless vallis-bio is installed.
- [ ] **Step 4: Implement.** At the top of `maptitude/__init__.py`, after the docstring: `warnings.warn("maptitude is retired; use vallis.bio.density and vallis.chem.grid (pip install vallis-bio)", DeprecationWarning, stacklevel=2)`. README: a notice at the top with the same text and the name table.
- [ ] **Step 5: Run maptitude's whole Python suite.** Expected: all pass (the warning must not break existing tests; add a `filterwarnings` entry for it in `pyproject.toml`'s pytest options if needed).
- [ ] **Step 6: Bump and commit.** `vrzn bump minor -y` (0.6.5 to 0.7.0); commit `chore: deprecate maptitude in favor of vallis.bio.density and release 0.7.0`.
- [ ] **Step 7: Stop and ask.** Report to the owner and ask, separately, whether to publish vallis-chem, vallis-bio and maptitude 0.7.0 to PyPI and whether to archive `scott-arne/maptitude` on GitHub. Do neither without an explicit yes.

---

## Appendix: vallis-bio cases in mixed test files

Every case not listed here in these files goes to vallis-chem. Classification is by the code each case calls, directly or through a module helper (any density function or type sends it to vallis-bio); no C++ test helper or fixture class in these files calls density code. If a case listed for vallis-chem turns out to call density code, move it to vallis-bio and say so in the commit message.

Two facts differ from the spec's Testing section and are corrected here: `test_fixtures.cpp` has no `diff_to_calc` case (its one mention is a comment), so it goes to vallis-chem whole; `test_wrapper_hygiene.py` calls density code in every case, so it goes to vallis-bio whole.

`tests/cpp/test_grid_ops.cpp`: `GridOpsTest.WrapAndPadGridNoShiftNeeded`, `GridOpsTest.WrapAndPadGridShiftsCoordinates`, `GridOpsTest.WrapAndPadGridCreatesPaddedGrid`, `GridOpsTest.WrapAndPadGridSizesEachAxisFromItsOwnNodeInterval`, `GridOpsTest.WrapAndPadGridRejectsAPaddingTooSmallForTheNodeInterval`, `GridOpsTest.LeavesAShiftedMoleculeAtALatticeTranslateWhenTheSizingThrows`, `GridOpsTest.WrapAndPadGridRejectsACellTheGridDoesNotTile`, `GridOpsTest.WrapAndPadGridRejectsAnIncommensurateCellBeforeMovingTheMolecule`, `GridOpsTest.DiffToCalcRejectsMismatchedGeometry`, `GridOpsTest.WrapAndPadThrowsWhenTheMoleculeHasNoHeavyAtoms`, `GridOpsTest.WrapAndPadThrowsForAMoleculeOfOnlyDummyAtoms`, `GridOpsTest.WrapAndPadThrowsForAnAllHydrogenMolecule`, `GridOpsTest.WrapAndPadReturnsNullptrOnlyWhenNoPaddingIsNeeded`, `WrapAndPadGrid.SizesThePaddedGridFromTheAtomExtent`

`tests/cpp/test_grid_ops_characterization.cpp`: `GridOpsCharacterizationTest.DiffToCalc`

`tests/cpp/test_input_validation.cpp`: `OrthorhombicGuardTest.AcceptsOrthorhombicCells`, `OrthorhombicGuardTest.RejectsMonoclinicAndTriclinicCells`, `OrthorhombicGuardTest.ToleranceIsOnTheCosineNotTheAngle`, `OrthorhombicGuardTest.CellValidityIsCheckedBeforeTheLatticeType`, `QScoreOptionsValidationTest.AcceptsTheDefaults`, `QScoreOptionsValidationTest.RejectsNonPositiveSigma`, `QScoreOptionsValidationTest.RejectsNonPositiveRadialStep`, `QScoreOptionsValidationTest.RejectsNonPositiveMaxRadius`, `QScoreOptionsValidationTest.RejectsZeroSamplePoints`, `QScoreOptionsValidationTest.RejectsNonFiniteValues`, `QScoreOptionsValidationTest.RejectsARadialStepBelowTheShellKeyResolution`, `QScoreOptionsValidationTest.RejectsAMaxRadiusThatOverflowsTheShellKey`, `QScoreOptionsValidationTest.RejectsAnAbsurdSamplePointCount`, `QScoreOptionsValidationTest.RejectsNegativeZeroAndNegativeSubnormals`, `EnumSetterValidationTest.RsccRejectsAnUndeclaredAtomRadius`, `EnumSetterValidationTest.RsrRejectsAnUndeclaredAtomRadius`, `EnumSetterValidationTest.StillAcceptsEveryDeclaredAtomRadius`, `EnumSetterValidationTest.ARejectedAtomRadiusLeavesScoringOnTheDeclaredModel`, `EnumSetterValidationTest.QScoreRejectsAnUndeclaredRadialSampling`, `EnumSetterValidationTest.StillAcceptsEveryDeclaredRadialSampling`, `EnumSetterValidationTest.ARejectedRadialSamplingLeavesTheFixedSweepGuarded`, `CoverageOptionsValidationTest.RejectsNonFiniteSigma`, `CoverageOptionsValidationTest.StillAcceptsZeroAndNegativeSigma`, `ResolutionValidationTest.EveryEntryPointRejectsNonFiniteResolution`, `ResolutionValidationTest.StillAcceptsAFinitePositiveResolution`, `DensityCalculatorValidationTest.RejectsAnUnboundedScaleShellCount`, `DensityCalculatorValidationTest.StillAcceptsScaleShellCountsUpToTheLimit`, `DensityCalculatorValidationTest.RejectsASpacingCoarserThanTheCell`, `DensityCalculatorValidationTest.StillAcceptsOneNodeIntervalSpanningTheCellEdge`, `DensityCalculatorValidationTest.RejectsAResolutionThatExplodesTheMillerBox`, `DensityCalculatorValidationTest.StillAcceptsRealCrystallographicMillerBoxes`, `DensityCalculatorValidationTest.KeepsEveryMillerIndexInsideTheResolutionShell`, `WrapAndPadValidationTest.RejectsZeroOrNonFiniteCellEdges`, `WrapAndPadValidationTest.StillAcceptsPositiveCellEdges`, `WrapAndPadValidationTest.RejectsNonFiniteOrNegativePadding`, `WrapAndPadValidationTest.RejectsAnIntervalCountNoGridDimensionCanHold`, `WrapAndPadValidationTest.RejectsAPaddedCellEdgeNoFloatCanHold`, `WrapAndPadValidationTest.RejectsACentroidShiftNoFloatCoordinateCanHold`, `WrapAndPadValidationTest.RejectsTheShiftBeforeMovingAnEarlierAtomThatFits`

`tests/python/test_map_io.py`: `test_write_map_round_trips_fc_density_output`, `test_read_map_scores_the_same_as_the_retired_loader`, `test_write_map_refuses_a_wrap_and_pad_sub_box`, `test_a_refused_write_leaves_the_destination_alone`, and the module helper `_padded_sub_box` (it calls `wrap_and_pad_grid`)

`tests/python/test_grid_wrapper.py`: `test_diff_to_calc_preserves_anisotropic_geometry`, `test_wrap_and_pad_grid_padding_branch_preserves_anisotropic_geometry`

`tests/python/test_exceptions.py`: vallis-bio adapts `test_structure_error_is_raised_with_its_own_type` and `test_grid_error_is_raised_with_its_own_type`; both packages adapt the per-class assertions (`test_base_exception_is_exported`, `test_exception_is_exported_and_parented`, `test_exception_is_in_dunder_all`, `test_exception_is_not_a_value_error`, `test_all_three_layers_expose_the_same_class`, `test_exception_module_is_the_public_package`, `test_concrete_exceptions_are_distinct_classes`, `test_exception_classes_survive_a_re_import`) for their own classes; `test_symop_error_is_raised_with_its_own_type` goes to vallis-chem.

`tests/python/test_package_imports.py`: both packages adapt `test_import_does_not_load_openeye_runtime_modules` and `test_package_namespace_does_not_leak_stdlib_imports`; `test_import_uses_user_cache_for_broken_openeye_runtime_compat_symlink` is dropped (maptitude's own loader).
