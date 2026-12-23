# Changelog

## 0.4.0

- New `density` module, `vallis.bio.density` in Python and `vallis::bio::density` in C++ (umbrella header `vallis/bio/density.h`), with its own SWIG extension `_density_ext` that `%import`s vallis-chem's `grid.i`. It is maptitude 0.6.5 (commit f21800c, MIT), imported without its history, and its results are unchanged except for the two differences in the next entries. The release is additive: nothing in `health` or `annotation` changes.
- Each atom without a radius now gets its element's Bondi radius, and radii the caller set are kept. maptitude assigned none when any heavy atom already had one, so the others got a generic radius, or no score from adaptive `qscore`. Scores and Fc change only for molecules with radii set on some non-hydrogen atoms and not on others.
- `rscc` and `rsr` raise `GridError` when `calc_grid` and the observed grid differ in geometry. maptitude compared unrelated voxels, or read past the end of a smaller grid.
- `fc_density` and `DensityCalculator` compute model electron density by Fourier synthesis (orthorhombic cells only); `rscc`, `rsr`, `qscore`, `ediam` and `coverage` score a model against a map, with `RsccOptions`, `RsrOptions`, `QScoreOptions`, `CoverageOptions`, `AtomRadius` and `RadialSampling`; `diff_to_calc` and `wrap_and_pad_grid` prepare maps. Results are `DensityScoreResult` and `Residue`.
- Density errors derive from `vallis.bio.density.Error` (`StructureError`). Grid, cell and symmetry errors are `vallis.chem.grid.GridError`, `CellError` and `SymOpError`, which derive from `vallis.chem.grid.Error`; the two bases share no parent.
- vallis-bio now requires `vallis-chem==0.5.0`, for `vallis.chem.grid` (unit cells, symmetry operators, map I/O and grid sampling, which maptitude held itself).
- New compiled-in dependencies: PocketFFT (BSD-3-Clause), vendored in `third_party/pocketfft` without multithreading, and nanoflann v1.5.5 (BSD-2-Clause), fetched at configure time. The license expression in `pyproject.toml` is now `MIT AND MPL-2.0 AND BSD-3-Clause AND BSD-2-Clause`, and both notices are in `THIRD_PARTY_NOTICES.txt` and `LICENSES/`.
- OpenMP is used when CMake finds it (`VALLIS_BIO_USE_OPENMP`); otherwise the same loops run serially. CI asserts that OpenMP was found in the C++ job on Linux.
- `scripts/check_wheel.py` requires the `_density_ext` extension, the `density` package and its files in the wheel.

## 0.3.0

- The `StructureHealth` module is renamed `health`. In C++, `Vallis::StructureHealth` is now `vallis::bio::health`, the headers move from `vallis/bio/StructureHealth/` to `vallis/bio/health/`, and the umbrella header `vallis/bio/StructureHealth/StructureHealth.h` is now `vallis/bio/health.h`, which still holds the `VALLIS_BIO_VERSION_*` macros. Header guards and macros use `VALLIS_BIO_HEALTH_*` instead of `VALLIS_STRUCTUREHEALTH_*`.
- The Python package `vallis.bio.StructureHealth` is now `vallis.bio.health`, and its SWIG extension `_StructureHealth_ext` is now `_health_ext` (proxy `_health.py`, CMake target `_health_python`).
- Python methods are snake_case, as in vallis-chem 0.4: `run`, `get_name`, `get_description`, `get_children` and `get_options`. The C++ methods keep their names.
- `make_protein_geometry_suite` and `make_protein_health_suite` are now `protein_geometry_suite` and `protein_health_suite`, in C++ and Python.
- `structure_doctor` keeps its name, options and output. Its entry point is now `vallis.bio.health.cli:main`, and `python -m vallis.bio.health.cli` runs it.
- vallis-bio now requires `vallis-chem==0.4.0` and builds against its renamed health API: `vallis::chem::health` and `vallis::chem::io` (formerly `Vallis::MolHealth` and `Vallis::MolIO`), `Result`, `Suite` and `Context` (formerly `AssessmentResult`, `AssessmentSuite` and `StructureContext`), `ligand_geometry_suite` (formerly `make_ligand_geometry_suite`), and the Python package `vallis.chem.health` (formerly `vallis.chem.MolHealth`).
- The reference-data regeneration tests read `VALLIS_BIO_HEALTH_STANDARD_GEOMETRY_CIF` and `VALLIS_BIO_HEALTH_CCP4_PYTHON` instead of `VALLIS_STRUCTUREHEALTH_STANDARD_GEOMETRY_CIF` and `VALLIS_STRUCTUREHEALTH_CCP4_PYTHON`.
- Sources, tests, the SWIG interface and the marimo demo moved to `src/health/`, `tests/cpp/health/`, `tests/python/health/`, `swig/health.i` and `examples/health_demo.py`.

## 0.2.0

- New `annotation` module, `vallis.bio.annotation` in Python and `vallis::bio::annotation` in C++ (umbrella header `vallis/bio/annotation.h`), with its own SWIG extension `_annotation_ext` that `%import`s vallis-chem's `annotation.i`. It requires vallis-chem 0.3.0, whose `vallis.chem.annotation` types it produces.
- `UniProtEntry` parses UniProtKB JSON as the UniProt REST API returns it (`FromJson`, and `FromFile` for plain or gzip-compressed files, capped at `UNIPROT_MAX_ENTRY_BYTES`, 64 MiB).
- `UniProtAnnotator` (with `UniProtAnnotatorOptions`) aligns each chain of a molecule or design unit to an entry's sequence and converts the entry's features to annotations, with provenance, on reference-sequence ranges, optionally through an isoform and optionally with each chain's sequence differences. `Annotate` returns the `AnnotationSet` and a `UniProtAnnotationReport` of aligned chains, skipped chains and skipped features; `AnnotateInto` adds to a set the caller holds. Isoform alignment is bounded by `ISOFORM_ALIGNMENT_MAX_CELLS`.
- `fetch_uniprot_entry` and `load_uniprot_entry` (Python only) download an entry from `rest.uniprot.org`, with an optional on-disk cache and `UniProtFetchError` for failed downloads.
- UniProtKB test fixtures (CC BY 4.0) are credited in `THIRD_PARTY_NOTICES.txt`.
- vallis-bio now requires `vallis-chem==0.3.0`.
- New check `metal_coordination` (`MetalCoordinationAssessment`, `MetalCoordinationOptions`), run by `protein_health` and `structure_doctor check`: names each metal site's motif and reports coordination numbers outside the motif's or the metal's usual range, irregular or unexpected polyhedra (Procrustes fit to MetalCoord's ideal polyhedra), and metal-ligand distances more than 4 standard deviations from MetalCoord's COD-derived modes, with standard deviations floored at 0.05 angstroms. Sites are Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu and Zn ions and the iron of heme and Fe-S groups. Carbon ligands and the far second oxygen of a monodentate carboxylate are not counted, the axial Met of a type 1 Cu site is not distance-checked, heme and Fe-S sites get no coordination-number or polyhedron findings, and small-molecule metal complexes are NOT_APPLICABLE.
- New check `metal_ligand_residues` (`MetalLigandResidueAssessment`, `MetalLigandResidueOptions`), run by `protein_health` and `structure_doctor check`: amino-acid donors of a metal site that are disulfide-bonded or covalently modified (errors), or protonated or implausible donors (warnings), plus information findings on donor-side geometry (His ring plane and axis, Cys CB-SG-metal, carboxylate plane, Met CG-SD-metal and CE-SD-metal).
- `src/StructureHealth/data/metalcoord_reference.cpp` holds reference data generated from MetalCoord 0.2.7 (CCP4 9) and gemmi's covalent radii by `scripts/generate_metal_coordination.py`, under MPL-2.0; `tests/data/metalcoord_reference.tsv`, from `scripts/generate_metalcoord_fixtures.py`, holds MetalCoord's own results for the test structures.
- The golden command line tests remove the two metal checks' nodes before comparing with oehealth 0.4.0's reports, which stay unchanged.
- `buried_unsatisfied_hbonds` checks a nearest-partner candidate's roles in each conformer view the two atoms share, so `nearest_partner_distance` no longer names an atom that takes the complementary role only in another conformer.
- A wheel build no longer overwrites the checkout's editable extension, `libvallis_bio` and `_build_info.py`.
- `scripts/check_wheel.py manifest` reports an unreadable wheel and a non-UTF-8 `entry_points.txt` as problem lines instead of raising a traceback.

## 0.1.0

First release of vallis-bio. It is a fresh import, without history, of the
protein half of oehealth 0.4.0 (commit 31aa4dc): the nine protein checks, the
`protein_geometry` and `protein_health` suites, and the Engh & Huber and ProtOr
reference data become the `StructureHealth` module,
`vallis.bio.StructureHealth` in Python and `Vallis::StructureHealth` in C++.
oehealth's framework, generic checks and ligand checks moved to vallis-chem's
`MolHealth` module, which vallis-bio builds on.

Changes from the source:

- `libvallis_bio` is a shared library that links vallis-chem's shared
  `libvallis_chem` (found through `vallis.chem.get_cmake_dir()` with an exact
  version match) and the shared OpenEye libraries of the `openeye-toolkits`
  wheel, instead of a static `liboehealth.a`. The SWIG extension
  `_StructureHealth_ext` `%import`s vallis-chem's `MolHealth.i`, so results are
  `vallis.chem.MolHealth.AssessmentResult` objects and one process holds one
  `libvallis_chem`.
- Public headers moved to `vallis/bio/StructureHealth/`; header guards, macros
  and CMake options use the `VALLIS_STRUCTUREHEALTH_*` and `VALLIS_BIO_*`
  prefixes, and the version macros are `VALLIS_BIO_VERSION_*` in
  `StructureHealth.h`.
- The command line is `structure_doctor` (`check` and `list`), built with
  vallis-chem's CLI factory. It offers the protein suites and checks and every
  suite and assessment of `mol_doctor`, and its default is `protein_health`
  then `ligand_geometry`, as `oehealth check` did. It alone offers
  `--completeness-severity`, the severity of `missing_atoms` and
  `chain_breaks` findings.
- Reports and annotated files use vallis-chem's names: the JSON key
  `oehealth_version` is now `health_version`, and the annotation tags
  `oehealth_severity` and `oehealth_codes` are now `health_severity` and
  `health_codes`. The report's `schema_version` is now 3 (oehealth wrote 2
  with the old keys).
- The regeneration test of the Engh & Huber table reads
  `VALLIS_STRUCTUREHEALTH_STANDARD_GEOMETRY_CIF` instead of
  `OEHEALTH_STANDARD_GEOMETRY_CIF`.
- The marimo demo is `examples/structurehealth_demo.py`.
- Decision records of oehealth whose subject is a protein check or the protein
  reference data, and vallis-chem's records for the shared-library link and the
  module names, are in `docs/hyperpowers/decisions/`.
- Versions are managed with vrzn (`vrzn.toml`).
- The wheel (`cp311-abi3`) holds `libvallis_bio`, the `_StructureHealth_ext`
  extension, its proxy, the pure-Python package and `py.typed` under
  `vallis/bio/`, and the `structure_doctor` console script. It contains no
  vallis-chem or OpenEye library: it pins `vallis-chem==0.1.0` exactly, in
  `build-system.requires` and `project.dependencies`, and finds
  `libvallis_chem` through `../chem` at runtime.
