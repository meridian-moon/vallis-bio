# Changelog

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
