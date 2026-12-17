# Changelog

## Unreleased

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
