# Backlog

# 2026-12-22: Key DensityScoreResult::by_residue by hierarchy::ResidueKey

`DensityScoreResult::by_residue` is keyed by `density::Residue`, whose equality and ordering include the residue name, as in maptitude. Switch it to `hierarchy::ResidueKey` when roadmap phase 1 lands. That is a breaking change and needs a minor version. It must also say how scores at a microheterogeneous position combine: `ResidueKey` equality ignores the name, so two residue names at one position collapse into one key, and the change must pick a rule (average, maximum or the higher-occupancy conformer) and document it.

Source: [docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md](docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md), maptitude integration Task 11

# 2026-12-22: Replace detail::SpatialIndex's nanoflann with geometry::NeighborGrid

`detail::SpatialIndex` in `src/density/detail/spatial_index.cpp` is the only user of nanoflann. Switch it to `geometry::NeighborGrid` and drop nanoflann, with its FetchContent step, its `LICENSES/nanoflann-BSD-2-Clause.txt` and its `THIRD_PARTY_NOTICES.txt` entry, and the BSD-2-Clause term in the `pyproject.toml` license expression. This also resolves the entry below on nanoflann's install rules.

Source: [docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md](docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md), maptitude integration Task 11

# 2026-12-22: Rename the PascalCase detail validators in density/options.h

`detail::RequireDeclaredAtomRadius`, `RequirePositiveFinite`, `RequireAtMost` and `RequireDeclaredRadialSampling` in `include/vallis/bio/density/options.h` (lines 43, 162, 172 and 202) are free functions named in PascalCase, which the naming rule reserves for classes and methods. They were kept from maptitude. Rename them to lower_snake_case and update their callers.

Source: maptitude integration Task 8 review

# 2026-12-22: Qualify vallis::chem::grid names in density doc comments

The `@throws GridError` and `@throws CellError` lines in the doc comments of `include/vallis/bio/density/map_ops.h` (around lines 43-44, 106 and 112) name `vallis::chem::grid` types unqualified. `error.h` and `src/density/detail/miller.h` qualify them. Qualify them so Doxygen links resolve.

Source: maptitude integration Task 8 review

# 2026-12-22: Populate nanoflann without running its CMakeLists

`FetchContent_MakeAvailable(nanoflann)` in `CMakeLists.txt` runs nanoflann's own CMakeLists, which adds its `install()` rules (a C++ `cmake --install` would install `nanoflann.hpp` and `nanoflannConfig.cmake`) and an `uninstall` target to vallis-bio's default component. The wheel is unaffected, because only the `python` component is installed. Populate nanoflann with `FetchContent_Populate` (no `add_subdirectory`) and link an INTERFACE target on its include directory instead. The entry on replacing `SpatialIndex` makes this moot if nanoflann is dropped.

Source: maptitude integration Task 8 review

# 2026-12-22: Derive expected extensions in test_dll_directory from each .i file

`test_every_extension_is_prepared` in `tests/python/test_dll_directory.py` (around lines 102-103) treats every `swig/*.i` as a module. A shared interface fragment added later would make it demand a nonexistent `_<name>_ext`. Derive the expected names from each file's `%module(package="vallis.bio") _<name>` line instead.

Source: maptitude integration Task 9 review

# 2026-12-22: No live test for density.i's SymOpError arm

`%exception` in `swig/density.i` has a `SymOpError` arm that no test raises live, because no density code throws `SymOpError` today (symmetry text is parsed in `vallis.chem.grid`). Add a live test when a density entry point first parses symmetry operators in C++.

Source: maptitude integration Task 9 review

# 2026-12-17: Share the nearest distance-mode search in metal/

`nearest_mode` in `src/health/assessments/metal_coordination.cpp` and `nearest_oxygen_mode` in `src/health/metal/counted_ligands.cpp` implement the same search with the same tie rule, and small helpers (`is_finite`, `minus`, `dot`, the same-residue copy) repeat across the metal/ files. A shared helper would keep the tie rules from drifting apart.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md (final review)

# 2026-12-17: Test that motif-table class names exist in the polyhedron data

Nothing ties the class names in `src/health/metal/motifs.cpp` to `data::ideal_class_points()`. A typo would turn every good fit at a matched site into `metal_geometry_unexpected`. All 13 names are correct today.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md (final review)

# 2026-12-17: MetalCoord fixture and generator gaps

No reference row has MetalCoord's cleaned=1, so the clean_the_farthest comparison in `tests/cpp/health/test_metal_reference.cpp` never runs (needs a fixture where MetalCoord prunes). `scripts/generate_metalcoord_fixtures.py` would pick MetalCoord's -1.0 fallback entry if it were listed beside real classes, and altloc copies of a metal collapse in MetalCoord's JSON (no fixture has an altloc metal). `test_every_fixture_has_a_site` checks presence only. The MetalReference test stops at the first failing row because its ASSERTs sit inside the row loop.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md, Tasks 1 and 6

# 2026-12-17: Generated MetalCoord table gaps

The header command in `src/health/data/metalcoord_reference.cpp` omits ccp4-python's `-I`; distance rows for sandwich and CN above 9 classes are unreachable; the distance-mode test pins only two groups; there is no completeness oracle independent of the generator.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md, Task 2

# 2026-12-17: Metal site finder and fit follow-ups

MetalCoord's `filter_extra` (drop an external ligand within 0.5 A of an own-residue ligand) is not ported, and the spec does not mention the omission. No test covers an ion residue that also holds hydrogens. `svd3` assumes finite input of moderate size (NaN or ~1e150 breaks its convergence test); the all-points-coinciding `best_fit` path and repeated singular values have no tests. The exhaustive CN 9 permutation search takes about 0.5 s per site in a debug build; revisit for ribosome-scale K/Na structures.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md, Tasks 4 and 5

# 2026-12-17: Metal assessment test gaps

In `tests/cpp/health/test_metal_coordination.cpp`, the porphyrin N / cluster S distance-skip and no-carbon-distance assertions can pass vacuously (move a porphyrin N off its mode to pin the skip), and MetricsOnFixtures pins counts but not the subjects of the hand-checked warnings (3KS3 HOH 707, 5P21 HOH 172). In `metal_ligand_residues`, a microheterogeneous predecessor (altloc A SER 50 / B THR 50 as two residues) makes a backbone-N donor's peptide bond to the first variant read as a modification, the same blind spot as `src/health/detail/peptide.cpp`.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), docs/hyperpowers/plans/2026-12-17-metal-coordination.md, Tasks 9 and 11

# 2026-12-17: Raise the scikit-build-core lower bound for PEP 639 metadata

`pyproject.toml` requires `scikit-build-core>=0.8` but uses a PEP 639 license expression (`MIT AND MPL-2.0`) and `license-files`, which older scikit-build-core releases may not support. The wheel metadata was verified with 1.2.0; pin the lowest version that writes both fields.

Source: [docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md](docs/hyperpowers/specs/2026-12-17-metal-coordination-design.md), final-review fix wave re-review

# 2026-12-18: SWIG `-I-` blocks sibling includes

vallis-bio's SWIG build uses `-I-` so `%import "annotation.i"` resolves to vallis-chem's SDK file; that also stops a bare-name `%include` of a sibling vallis-bio `.i` file. Add `-I${CMAKE_CURRENT_SOURCE_DIR}` after the SDK directory when one is first needed.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 25

# 2026-12-18: `_build_info.py` installed twice

Both extensions install or copy the same `_build_info.py`; harmless duplicate.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 25

# 2026-12-18: `UniProtEntry::FromFile` on a directory

On a directory path `FromFile` throws a `$: ...` JSON error instead of the documented `cannot read <path>` (`src/annotation/uniprot_entry.cpp`); still an exception, wrong message.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 26

# 2026-12-18: UniProtEntry Python test gaps

The Python tests do not exercise `GetGeneNames`, `GetIsoforms`, `ListsIsoform`, `DisplayedIsoform` or `FromFile` on its own; C++ covers them.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 26

# 2026-12-18: gzip CRC not checked

`oeigzstream` exposes no CRC or trailer status, so a gzip file truncated only in its trailer yields the complete JSON it carried; a truncated JSON still fails to parse.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 26

# 2026-12-18: UniProtEntry drain loops duplicated

The gzip and plain-stream `drain` overloads in `src/annotation/uniprot_entry.cpp` duplicate their bounded chunk loop.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 26

# 2026-12-18: Taxon ids from later mmCIF source rows

The annotator reads an entity's later mmCIF source rows itself because vallis::chem::io models only the first, re-implementing vallis::chem::io's category-to-item mapping; `_entity_src_nat` and `_pdbx_entity_src_syn` are untested. The proper fix is in vallis::chem::io: merge every source row's taxid into `ORGANISM_TAXID`.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 28

# 2026-12-18: UniProtAnnotator test strength

`EngineeredOriginComesFromTheHeader`'s zero `species_difference` count also passes when taxids are unknown (no hook asserts 10665 for 2RH1), and `ProvenanceIsComplete` never checks provenance on a substitution (its `any_difference` is keyed on `KIND_SEGMENT`).

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 28

# 2026-12-18: Chains of only modified amino acids

Chain discovery uses `OEIsStandardProteinResidue`, so a chain of only modified amino acids is neither aligned nor reported in `skipped_chains`; `options.chains` works around it.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 28

# 2026-12-18: Alignment size bounds

An isoform whose differing region exceeds `ISOFORM_ALIGNMENT_MAX_CELLS` throws even when `feature_types` selects nothing, because the position map is built first; `align_to_reference` still aligns each chain against the whole reference with vallis-chem's three-matrix aligner, so a huge hostile entry sequence costs chain x reference cells.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 28

# 2026-12-18: fetch_uniprot_entry hardening

`timeout` is per socket operation, so a trickling server can stretch the bounded read; `urlopen` follows cross-host redirects; the `mkstemp` descriptor leaks if `os.fdopen` fails; cache reads are not size-bounded; `MAX_RESPONSE_BYTES` is in `__all__`.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, Task 29

# 2026-12-18: Isoform sites on changed residues

A one-residue feature (active or binding site) carried through a mismatched alignment column lands on a different amino acid in the isoform without any flag; consider a `residue_differs` property. Reactive-atom inference already re-reads the isoform residue.

Source: vallis-chem `docs/hyperpowers/specs/2026-12-17-structure-annotations-design.md`, plan `docs/hyperpowers/plans/2026-12-17-structure-annotations.md`, final review

# 2026-12-22: Density radii assignment skips atoms when some radii are set

`detail::assign_missing_radii` (`src/density/metric.cpp`) returns as soon as any heavy atom has a positive radius, so in a molecule where only some atoms carry radii the rest keep radius 0 and fall back to generic radii in scaled RSCC/RSR and bulk-solvent density, although the doc comment promises to assign atoms without radii. Behavior is unchanged from maptitude 0.6.5; fixing it (assign Bondi radii only to atoms lacking one, keep supplied radii) changes scores for such molecules and needs new pinned values and mixed-radius tests.

Source: [docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md](docs/hyperpowers/specs/2026-12-18-maptitude-integration-design.md), final Codex gate of `docs/hyperpowers/plans/2026-12-18-maptitude-integration.md`
