# maptitude integration: vallis::chem::grid and vallis::bio::density

## Goal

Move maptitude 0.6.5 (`~/Development/cpp/maptitude`, commit `f21800c`) into the vallis repositories and retire it. maptitude computes model electron density and scores how well a model fits an experimental map (RSCC, RSR, Q-score, EDIAm, coverage), on OpenEye molecules and `OESkewGrid` maps. Its general map code (grid geometry and sampling, map arithmetic, CCP4/MRC I/O, unit cells, symmetry operators) becomes the vallis-chem module `grid`; its structural biology (scattering factors, Fc synthesis, the fit scores) becomes the vallis-bio module `density`. Behavior does not change: maptitude's tests and pinned values pass under the new names. maptitude then gets one last release that warns on import and points to `vallis.bio.density`, and its repository is archived.

## Prerequisites

The work starts only when both hold. The plan's first task checks them and stops if either is missing.

1. vallis-chem's `fingerprint-integration` branch is merged into `main`, so vallis-chem's modules have the lowercase names and the layout that branch's spec sets (record "Lowercase module names under vallis::chem").
2. vallis-bio is renamed to the lowercase scheme and builds and passes its tests against that vallis-chem. Assumption: its health module is `vallis::bio::health`, validate via the prerequisite check; this spec does not depend on the name.

vallis-chem's `structure-annotations` and `select-port` branches are not prerequisites. Whichever of them and this work merges second resolves the conflicts in `CMakeLists.txt`, `swig/openeye_typemaps.i` and the SDK file lists.

## Scope

In scope:

- vallis-chem `grid`: maptitude's `Grid.h`, `GridOps.h` (except `diff_to_calc` and `wrap_and_pad_grid`), `MapIO.h` and `detail/MapIOHelpers.h`, `UnitCell.h`, `SymOp.h`, and the errors these raise.
- vallis-bio `density`: `ScatteringFactors.h`, `DensityCalculator.h`, `diff_to_calc`, `wrap_and_pad_grid` with `PAD_INTERVAL_COUNT_TOL`, `Metric.h` and the four options headers, `DensityScoreResult.h`, `Residue.h`, `SpatialIndex.h`, `detail/ScoringHelpers.h`, and the remaining errors.
- maptitude's C++ and Python tests, test data, and pinned values, split between the two modules.
- maptitude 0.7.0: the warning release, committed locally.
- README, CHANGELOG and `BACKLOG.md` updates in both vallis repositories.

Out of scope:

- Non-orthorhombic cells in Fc synthesis. `DensityCalculator` raises `CellError` for them, as maptitude does.
- Switching `density`'s `Residue` to `hierarchy::ResidueKey` and `SpatialIndex` to `geometry::NeighborGrid`. Both wait for the roadmap's phase 1 and are recorded in vallis-bio's `BACKLOG.md`.
- Density-fit assessments in vallis-bio's health module (for example, flagging residues whose RSCC falls below a threshold).
- Renaming vallis-chem's or vallis-bio's existing modules (prerequisites, done separately).
- Publishing any release to PyPI and archiving the maptitude GitHub repository. Each needs the owner's approval when the time comes.

## Global constraints

- The protein toolkit roadmap's global constraints apply (`2026-12-17-protein-toolkit-roadmap-design.md`): toolchain versions, the module layout (`include/vallis/<pkg>/<m>.h` umbrella, `include/vallis/<pkg>/<m>/...`, `src/<m>/...`, `swig/<m>.i`, `python/vallis/<pkg>/<m>/__init__.py`, extension `_<m>_ext`, `tests/cpp/<m>/`, `tests/python/<m>/`), the naming rules, one shared `libvallis_chem`, one SWIG extension per C++ class, clang-format, clang-tidy, ruff and mypy on new code, vrzn for versions, the owner's git rules and the staged-diff leak scan.
- Code is imported the way oeio and oehealth were (record "Fresh import without oeio or oehealth history"): one commit copies maptitude's files, unchanged, to their new paths and names maptitude commit `f21800c` and version 0.6.5; a separate commit renames them; later commits adapt the build. maptitude's history stays readable in its archived repository.
- The "Implementations derive from the spec and published methods" record concerns a private package and does not apply: maptitude is the owner's own MIT-licensed project, and its code and tests are ported directly.
- maptitude's numerical behavior is preserved exactly for valid input, with one exception the owner chose on 2026-12-23: an atom without a radius gets its element's Bondi radius even when other atoms already have one (maptitude then left it unset). Input that made maptitude read out of bounds or compare unrelated voxels (a `calc_grid` of different geometry, a `points` array of the wrong length) raises `GridError`. Pinned values move with their tests unchanged; a pin that fails after the port is a bug in the port.
- vallis-bio still carries the record "RDKit-style Mol module names under a vallis namespace", which vallis-chem replaced on 2026-12-17. The commit that adds this spec deletes it and copies vallis-chem's record "Lowercase module names under vallis::chem" into vallis-bio, because this spec's module names rest on the lowercase rule.

## Architecture

| maptitude | Destination | Visibility |
|---|---|---|
| `Grid.h` / `Grid.cpp` | `vallis/chem/grid/grid.h` | public |
| `GridOps.h` / `GridOps.cpp`, except `diff_to_calc`, `wrap_and_pad_grid` and `PAD_INTERVAL_COUNT_TOL` | `vallis/chem/grid/grid_ops.h` | public |
| `MapIO.h` / `MapIO.cpp` | `vallis/chem/grid/map_io.h` | public |
| `detail/MapIOHelpers.h` | `vallis/chem/grid/detail/map_io_helpers.h` | internal |
| `UnitCell.h` / `UnitCell.cpp` | `vallis/chem/grid/unit_cell.h` | public |
| `SymOp.h` / `SymOp.cpp` | `vallis/chem/grid/symop.h` | public |
| `Error.h`: `GridError`, `CellError`, `SymOpError` | `vallis/chem/grid/error.h` | public |
| `ScatteringFactors.h` / `.cpp` | `vallis/bio/density/scattering_factors.h` | public |
| `DensityCalculator.h` / `.cpp`; its `detail::MillerIndex` and `detail::GenerateMillerIndices` | `vallis/bio/density/density_calculator.h`; the two `detail` names move to `src/density/detail/miller.h` | public; the `detail` names internal |
| `diff_to_calc`, `wrap_and_pad_grid`, `PAD_INTERVAL_COUNT_TOL` | `vallis/bio/density/map_ops.h` | public |
| `Metric.h` / `Metric.cpp` | `vallis/bio/density/metric.h` | public |
| `RsccOptions.h`, `RsrOptions.h`, `QScoreOptions.h`, `CoverageOptions.h` | `vallis/bio/density/options.h` | public |
| `DensityScoreResult.h` / `.cpp` | `vallis/bio/density/result.h` | public |
| `Residue.h` / `Residue.cpp` | `vallis/bio/density/residue.h` | public |
| `Error.h`: `StructureError`, `require_usable_resolution` | `vallis/bio/density/error.h` | public |
| `SpatialIndex.h` / `.cpp` | `src/density/detail/spatial_index.h` | internal |
| `detail/ScoringHelpers.h` | `src/density/detail/scoring_helpers.h` | internal |
| `maptitude.h` (umbrella, version macros) | dropped; `vallis/chem/grid.h` and `vallis/bio/density.h` are the umbrellas | |

C++ namespaces are `vallis::chem::grid` and `vallis::bio::density`; internal code is in each module's `detail` namespace. Python packages are `vallis.chem.grid` and `vallis.bio.density`. Names inside the modules keep maptitude's spelling, which already follows the vallis rules (PascalCase classes and methods, snake_case free functions, CAPITAL_SNAKE_CASE enumerators and constants), with one exception: the internal free function `detail::GenerateMillerIndices` becomes `detail::generate_miller_indices`. Python methods become snake_case through each `.i` file's `%rename("%(undercase)s", %$isfunction, %$ismember)`, so `UnitCell.Volume()` becomes `UnitCell.volume()`.

Dependencies point one way: `density` uses `grid` (it reads `UnitCell`, `SymOp`, grid sampling and map arithmetic), never the reverse. `wrap_and_pad_grid` goes to `density` for this reason: it throws `StructureError` when the molecule has no heavy atoms, and `StructureError` is a density error; in maptitude it is used to prepare an observed map around a model before scoring.

## vallis-chem: the grid module

Contents, unchanged in behavior:

- Grid geometry and sampling: `GridParams`, `CellPeriods`, `UnitCellParams`, `get_grid_params`, `get_unit_cell`, `grid_node_origin`, `grid_fractional_index`, `grid_contains`, `interpolate_density_at`, `interpolate_density_periodic_at`, `require_commensurate_cell`, `same_grid_geometry`, `grid_to_vector`, `vector_to_grid`, `interpolate_density`, `interpolate_density_batch`, `interpolate_density_periodic`, `interpolate_density_periodic_batch`, `get_atom_grid_points`.
- Map arithmetic: `MapOp`, `scale_map`, `combine_maps`.
- CCP4/MRC I/O: `OriginSource`, `MapFile`, `read_map`, `write_map`, `MAP_VERIFY_TOL`, `compare_written_map`, `MAP_PLACEMENT_SLACK`, `compare_placement_records`. The reader keeps the MRC2000 `ORIGIN` record and the symmetry block that OpenEye's grid readers drop, and checks the symmetry block with `SymOp::ParseAll`.
- `UnitCell` (with `validate_cell`) and `SymOp` (with `Parse`, `ParseAll`, `Apply`).
- `GridError`, `CellError`, `SymOpError`, each derived from `std::runtime_error` as in maptitude, in a header that guards against the Windows `ERROR` macro as vallis-chem's public headers do.

The sources compile into `libvallis_chem`. They need only OEChem and OEGrid, which vallis-chem already links, so vallis-chem gains no third-party dependency. maptitude's `stdc++fs` link for GCC older than 9 comes along if vallis-chem does not already have it.

SWIG: `swig/grid.i` builds the extension `_grid_ext`. `swig/openeye_typemaps.i` gains in and out typemaps for `OESystem::OESkewGrid` beside the existing `OEScalarGrid` ones, and maptitude's `OEUnaryPredicate<OEChem::OEAtomBase>` mask typemap, so later modules can reuse both. The new helpers check SWIG's type name before trusting a pointer, which is what the `BACKLOG.md` entry on the existing helpers asks for; that entry's other defects stay open. The SDK ships the grid headers, `grid.i` and the updated `openeye_typemaps.i`.

Python: `vallis/chem/grid/__init__.py` re-exports the SWIG classes and functions and adds only what maptitude has in `%pythoncode` for these functions: `read_map(path, tiebreak=OriginSource.ORIGIN_RECORD)` returning `(grid, symops)`, `write_map`, `parse_symop` and `parse_symops`. maptitude's OpenEye runtime loader in its `__init__.py` is not ported; vallis-chem's `_openeye_runtime` does that job. Exceptions are described under "Python exceptions" below.

## vallis-bio: the density module

Contents, unchanged in behavior:

- `CromerMannCoeffs`, `ScatteringFactorEntry`, `get_scattering_factors`, `get_scattering_factor_table`.
- `DensityCalculator` (Fourier synthesis with Cromer-Mann scattering factors, symmetry expansion, bulk solvent correction and per-shell amplitude scaling; orthorhombic cells only).
- `diff_to_calc`, `wrap_and_pad_grid`, `PAD_INTERVAL_COUNT_TOL`.
- `rscc`, `rsr`, `qscore`, `ediam`, `coverage`, with `RsccOptions`, `RsrOptions`, `QScoreOptions`, `CoverageOptions`, `AtomRadius` and `RadialSampling`.
- `DensityScoreResult` (`overall`, `by_residue`, `by_atom`) and `Residue` (name, number, chain, insertion code; equality and ordering include the name, as in maptitude).
- `StructureError` and `require_usable_resolution`.
- Internal: `detail::MillerIndex`, `detail::generate_miller_indices`, `detail::SpatialIndex` (nanoflann kd-tree) and the scoring helpers.

The sources compile into `libvallis_bio`, which adds `OpenEye::OEGrid` to its links.

Third-party code:

- PocketFFT, vendored in `third_party/pocketfft` with its BSD-3-Clause license copied to `LICENSES/` and listed in `pyproject.toml`'s `license-files`. It stays PRIVATE and keeps `POCKETFFT_NO_MULTITHREADING`: the threaded build adds a process-wide thread pool and fork handler next to the FFT code OpenEye embeds in liboegrid, the kind of global FFT state that made maptitude drop FFTW.
- nanoflann v1.5.5 through FetchContent, PRIVATE, used only by `detail::SpatialIndex`. Assumption: vallis-bio's wheel jobs can fetch it as they fetch cmake-openeye, validate via the first wheel build of the density stage; if they cannot, its single header is vendored like PocketFFT.
- OpenMP, optional and PRIVATE, defining `VALLIS_BIO_USE_OPENMP` in place of `MAPTITUDE_USE_OPENMP`. maptitude's CI step that asserts OpenMP was found on the platforms where it expects it moves to vallis-bio's C++ test workflow.

SWIG: `swig/density.i` builds the extension `_density_ext`. It `%import`s vallis-chem's `grid.i` and `openeye_typemaps.i`, so `UnitCell`, `SymOp` and the grid typemaps are the classes `vallis.chem.grid` defines, and a `UnitCell` made in `vallis.chem.grid` passes to `fc_density` without conversion. Exceptions are described under "Python exceptions" below. maptitude's `ResidueDoubleMap` template and its Python extensions for `Residue` and `DensityScoreResult` come along.

Python: `vallis/bio/density/__init__.py` re-exports the SWIG classes and adds maptitude's keyword helpers: `fc_density(obj, obs_grid, resolution, cell, mask=None, k_sol=0.35, b_sol=46.0, symops=None, include_h=False, n_scale_shells=1)`, and `rscc`, `rsr`, `qscore`, `ediam`, `coverage` with `mask=`, `calc_grid=` and `options=` as in maptitude 0.6.5.

## Python exceptions

maptitude creates its Python exceptions in C with `PyErr_NewException` in the extension's `%init` block: a base `MaptitudeError` (derived from `Exception`) and four subclasses, `StructureError`, `GridError`, `SymOpError` and `CellError`. Its `test_exceptions.py` checks that the base and each subclass are exported and listed in `__all__`, are not `ValueError`s, are the same object at every layer (extension, proxy module, package), report the public package as `__module__`, are distinct classes, are raised with their own type, and survive a re-import. The split keeps that mechanism and gives each module its own base, following vallis-chem's io module, whose base is `vallis.chem.io.Error`:

- `vallis.chem.grid.Error`, derived from `Exception`, with subclasses `GridError`, `CellError` and `SymOpError`. They are created in `_grid_ext`'s `%init`, with `__module__` `vallis.chem.grid`.
- `vallis.bio.density.Error`, derived from `Exception`, with subclass `StructureError`, created in `_density_ext`'s `%init`, with `__module__` `vallis.bio.density`.
- `_density_ext`'s `%init` imports `vallis.chem.grid` and keeps references to its `GridError`, `CellError` and `SymOpError`, and its exception handler raises those objects for the C++ `grid` exceptions, because density code calls grid code that throws them. density does not define classes with those names.
- A density call can therefore raise `vallis.bio.density.Error` or `vallis.chem.grid.Error` subclasses. The density package documents this and offers no combined base: Python cannot make grid's classes subclasses of a vallis-bio class without changing vallis-chem.

`test_exceptions.py` splits by those rules: each package's copy checks its own base and subclasses with every assertion above, and vallis-bio's copy adds a case that a `GridError` raised under `rscc` is `vallis.chem.grid.GridError`. maptitude's single-base assertions (`MaptitudeError` as the parent of all four) become per-package assertions.

## Testing

Tests move with the code, in the same import, rename and adapt commits. A test case goes to the repository of the code it exercises: a case that calls any `density` function or type (`fc_density`, a metric, `diff_to_calc`, `wrap_and_pad_grid`, `DensityCalculator`, `Residue`) goes to vallis-bio, and every other case goes to vallis-chem. Whole files follow the rule where they are not mixed; mixed files are split case by case, and the plan lists every case of a mixed file with its destination. Every case in maptitude's suites lands in exactly one destination, except cases that test maptitude's own runtime loader, which are dropped because vallis-chem's loader has its own tests; the plan lists each dropped case by name.

Shared helpers (`fixtures.h`, `grid_summary.h`) use only OEChem and OEGrid and are copied into both repositories' `tests/cpp/<m>/`. `pin_values.h` and `generate_pins.cpp` are split by the same rule: pins for `scale_map` and `combine_maps` go to vallis-chem; pins for `diff_to_calc`, `wrap_and_pad_grid`, Fc synthesis and the metrics go to vallis-bio, whose generator links vallis-chem.

Whole files:

- vallis-chem `tests/cpp/grid/`: `test_interpolation`, `test_map_io`, `test_unit_cell`, `test_symop`. `tests/python/grid/`: `test_gemmi_control` (all of its cases compare the CCP4/MRC reader with gemmi), adapted `test_package_imports`.
- vallis-bio `tests/cpp/density/`: `test_density_calculator_characterization`, `test_metric_characterization`, `test_metric_analytic`, `test_scoring_helpers`, `test_scattering_factors`, `test_residue`, `test_density_score_result`, `test_spatial_index`, `test_grid_io` (it calls the metrics). `tests/python/density/`: `test_validation`, `test_maptitude` (renamed `test_density`), `test_mask_typemap`, adapted `test_package_imports`.

Mixed files, split by the rule (known density cases named here; the plan lists all cases):

- `test_grid_ops.cpp`: the `diff_to_calc` and `wrap_and_pad_grid` cases (including those using `PAD_INTERVAL_COUNT_TOL`) to vallis-bio; the rest to vallis-chem.
- `test_grid_ops_characterization.cpp` and `test_fixtures.cpp`: the `diff_to_calc` cases to vallis-bio; the rest to vallis-chem.
- `test_input_validation.cpp`: cases on grid functions, `UnitCell`, `SymOp` and map I/O to vallis-chem; cases on `wrap_and_pad_grid`, `DensityCalculator` and the metrics to vallis-bio.
- `test_map_io.py`: `test_write_map_round_trips_fc_density_output` and the later cases that call `fc_density` or a metric to vallis-bio; the reader and writer cases to vallis-chem.
- `test_grid_wrapper.py`, `test_wrapper_hygiene.py`: the `diff_to_calc` and `wrap_and_pad_grid` cases to vallis-bio; the rest to vallis-chem.
- `test_exceptions.py`: as described under "Python exceptions".

Test data. maptitude's tests read `tests/data/test_map.ccp4` (made by `make_test_map.py`) and `tests/assets/mapq/` (3.4 MB: wwPDB structures and maps and an EMDB map, plus MapQ's Q-score output for the EM case). Each file is copied into every repository whose tests read it, under `tests/data/<m>/`:

- vallis-chem `tests/data/grid/`: `test_map.ccp4`, `make_test_map.py`, `1d26_2fofc.ccp4`, `340d_2fofc.ccp4`, `3q9g_2fofc.ccp4`, `390_emd_30342_A_z4.mrc`.
- vallis-bio `tests/data/density/`: `test_map.ccp4`, `make_test_map.py`, `1d26.cif`, `1d26_2fofc.ccp4`, `340d.cif`, `340d_2fofc.ccp4`, `3q9g.cif`, `3q9g_2fofc.ccp4`, `390_emd_30342_A_z4.mrc`, `390_7cec_A100.cif`, `390_7cec_A100__Q__390_emd_30342_A_z4.cif`, `390_7cec_A100__Q__390_emd_30342_A_z4_All.txt`.

The plan's first task for each repository checks this list against the files its split tests actually open and corrects it before copying. gemmi (0.7.5 or newer) becomes a test-only Python dependency of vallis-chem.

Acceptance: both repositories' C++ and Python suites pass on macOS and in CI, every pinned value matches maptitude 0.6.5's, and the wheel jobs build with PocketFFT, nanoflann and (where expected) OpenMP.

## Retiring maptitude

maptitude 0.7.0 is 0.6.5 plus:

- a `DeprecationWarning` on `import maptitude` naming `vallis.bio.density` and `vallis.chem.grid` as the replacements;
- a README notice at the top saying the same, with the old-to-new name table from this spec's Architecture section.

The version is bumped with vrzn (`vrzn bump minor -y`) and committed on maptitude's `main`. Nothing else changes in maptitude. Publishing 0.7.0 to PyPI and archiving `scott-arne/maptitude` on GitHub happen only after the owner approves each at that point.

## Relation to the protein toolkit roadmap

- The roadmap's out-of-scope line "Electron-density fit scores (maintained in a separate project)" now points to this spec; it is changed in the commit that adds this spec.
- Phase 1's `hierarchy::ResidueKey` and `geometry::NeighborGrid` replace `density::Residue` and `detail::SpatialIndex` after phase 1 lands (two `BACKLOG.md` entries in vallis-bio). The `ResidueKey` switch changes the key type of `DensityScoreResult::by_residue`, which breaks callers and needs a minor version. It also changes behavior: `ResidueKey` equality ignores the residue name, so at a microheterogeneous position two `Residue` keys collapse into one, and that entry has to say how scores are then combined.
- Phase 4 plans symmetry mates in vallis-chem's `io` from `io::structure::Crystal` and gemmi's space-group tables. Its design checkpoint decides whether those use `grid::SymOp` and `grid::UnitCell`, and whether `Crystal` gains a conversion to `UnitCell`. A `BACKLOG.md` entry in vallis-chem records the overlap.

## Stages

One plan, in stages, each ending with its tests passing and committed before the next starts.

1. Prerequisite check.
2. vallis-chem `grid`: import commit, rename commit, C++ build and C++ tests.
3. vallis-chem `grid`: SWIG (`grid.i`, the `OESkewGrid` and mask typemaps), Python package and Python tests; SDK contents.
4. vallis-chem: README, CHANGELOG, `BACKLOG.md` (the phase 4 overlap), minor version.
5. vallis-bio `density`: import commit, rename commit, PocketFFT, nanoflann, OpenMP, C++ build and C++ tests.
6. vallis-bio `density`: SWIG (`density.i` with the grid exception mapping), Python package and Python tests; the OpenMP CI assertion; a wheel build.
7. vallis-bio: README density section, CHANGELOG, `BACKLOG.md` (the `ResidueKey` and `NeighborGrid` switches), the exact `vallis-chem==` pin, minor version.
8. maptitude 0.7.0: deprecation warning, README notice, version bump, committed locally. Then stop and ask the owner about publishing the three releases and archiving maptitude.

## Decisions

- **maptitude splits into `vallis::chem::grid` and `vallis::bio::density`.** General map code goes to vallis-chem and structural biology to vallis-bio (with `wrap_and_pad_grid`, which throws the density error `StructureError`, on the density side), under the package namespaces the lowercase naming record requires. `density` covers both X-ray and cryo-EM maps. Rejected: flat `vallis::grid` and `vallis::structbio` (reverses the lowercase naming record, puts grid outside chem's namespace while it ships in `libvallis_chem`, and `structbio` repeats `bio`); `bio::xtal` (Q-score and coverage are mostly used on cryo-EM maps); `bio::validation` (Fc synthesis is not validation, and health already does geometric validation). Recorded in `decisions/2026-12-18-maptitude-splits-into-chem-grid-and-bio-density.md` in both repositories.
- **Unit cells, symmetry operators and CCP4/MRC I/O live in `grid`.** The map reader checks a map's symmetry block with `SymOp::ParseAll`, so map I/O can be in vallis-chem only if `SymOp` is, and everything a periodic map file carries then sits in one module. Rejected: a separate `chem::crystal` module for `UnitCell` and `SymOp` (clearer names, but a second new module and extension for about 850 lines); all three in `density` (reading a cryo-EM map would need vallis-bio, and vallis-chem could not use `SymOp` later without the internal-and-published pattern). The cost is that a future CIF or symmetry-mate feature finds `UnitCell` and `SymOp` under `grid`. Recorded in the same record as the split.
- **Port now and switch to the roadmap's types later.** `density` ships without waiting for roadmap phase 1. `SpatialIndex` is internal, so switching it to `NeighborGrid` breaks nobody. `Residue` stays public because `DensityScoreResult::by_residue` uses it as its key, so its later switch to `hierarchy::ResidueKey` breaks callers and needs a minor version. Rejected: waiting for phase 1 (maptitude would stay the maintained home of density scoring until then); keeping `SpatialIndex` public too (two public spatial searches once `NeighborGrid` lands). Recorded in `decisions/2026-12-18-density-keeps-its-own-residue-until-hierarchy-lands.md`.
- **maptitude retires through a release that warns.** 0.7.0 is 0.6.5 plus a `DeprecationWarning` and a README notice, then the repository is archived. Existing code keeps working, and the warning names the replacement. Rejected: a compatibility shim over vallis-bio (a translation layer for every renamed class and method, with its own tests, in a package being retired); archiving without a release (PyPI users never see a warning). Recorded in `decisions/2026-12-18-maptitude-retires-through-a-release-that-warns.md`.
- **Code and tests are imported without maptitude's history.** The same reasoning as for oeio and oehealth: the renames touch nearly every line, so blame lands on the rename commit either way, and maptitude's history stays in its archived repository. Covered by the existing record "Fresh import without oeio or oehealth history"; no new record.

## Assumptions

- Assumption: vallis-bio's health module is `vallis::bio::health` after its rename, validate via the prerequisite check (nothing here depends on the name).
- Assumption: vallis-bio's wheel jobs can fetch nanoflann, validate via the density stage's wheel build.
- Assumption: vallis-chem's existing OpenEye grid typemaps extend to `OESkewGrid` without changing how `OEScalarGrid` is passed, validate via vallis-chem's existing io grid tests passing in the grid SWIG stage.
- Assumption: `_density_ext` can import `vallis.chem.grid` during its `%init` and raise grid's exception objects from its handler, validate via the new cross-module exception test in the density SWIG stage.
