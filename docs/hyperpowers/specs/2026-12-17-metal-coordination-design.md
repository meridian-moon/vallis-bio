# Metal coordination checks: design

## Goal

Add metal coordination to StructureHealth. For each metal site in a protein
structure, the checks name the coordination motif, judge the site's
coordination number, polyhedron and metal-ligand distances, and judge each
coordinating protein residue's donor-side geometry and chemical state (for
example, a coordinating Cys must not be in a disulfide).

## Scope

In scope:

- Metal atoms of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu and Zn that are either a
  single-atom residue (an ion) or part of a heme group (HEM, HEC, HEA, HEB) or
  an iron-sulfur cluster (SF4, FES, F3S).
- Coordinating atoms from any residue (protein, water, ligand, cofactor).
- Residue checks for donor atoms of the 20 standard amino acids.

Out of scope:

- Metals in other multi-atom hetero groups (cobalamin, chlorophyll, molybdenum
  cofactor and so on). They are counted in a metric and not assessed.
- Searching for empty metal sites (clusters of Cys or His with no metal).
- Crystal symmetry mates (see Decisions).
- Non-standard residues as residue-check subjects (for example KCX,
  carbamylated lysine). They still count as ligands of a site, typed "other".
- The internal geometry of heme and iron-sulfur cofactors.

## Architecture

Two `Vallis::MolHealth::Assessment` subclasses, appended to the children of
`make_protein_health_suite()` after `BuriedUnsatisfiedHBondAssessment`, in
this order:

1. `MetalCoordinationAssessment`, name `metal_coordination`: site finding,
   motif naming, coordination number, polyhedron and distances.
2. `MetalLigandResidueAssessment`, name `metal_ligand_residues`: donor-side
   geometry and chemical state of coordinating standard residues.

Public headers go in `include/vallis/bio/StructureHealth/assessments/`
(`metal_coordination.h`, `metal_ligand_residues.h`), sources in
`src/StructureHealth/assessments/`. Shared internals live in a new
`src/StructureHealth/metal/` directory, the way `hbond/` serves
`buried_unsatisfied_hbonds`:

- `metal/sites.{h,cpp}`: finds sites and their ligands, and types each donor.
- `metal/polyhedra.{h,cpp}`: the Procrustes fit against ideal polyhedra.
- `metal/motifs.{h,cpp}`: the motif table and the matcher.

Generated reference data goes in
`src/StructureHealth/data/metalcoord_reference.{h,cpp}`.

Both assessments call `metal::find_sites` independently. Finding sites is
cheap (a neighbor search around a handful of atoms), and keeping the two
assessments independent matches the existing record "One assessment per
check".

SWIG (`swig/StructureHealth.i`) wraps both assessments and their option
structs. `python/vallis/bio/StructureHealth/__init__.py` exports them.
`structure_doctor` needs no new flags: it runs `protein_health`.

## Site finding (`metal/sites`)

A site is one metal atom in scope (see Scope) in one conformer view. The
views of a metal are the alternate-location codes among the metal and the
atoms within the largest possible cutoff of it, using the conformer-view
helpers in `src/StructureHealth/hbond/`; a metal with no alternate locations
around it has one view and one site. An atom with alternate locations never
mixes with another conformer. `n_sites` counts sites, so a metal with two
views counts twice, and its findings carry the alternate-location codes.

Ligands of a site are atoms whose element is N, O, S, Cl, Br or I, that are
not hydrogens, and whose distance to the metal is at most
`ligand_distance_scale × (r_cov(metal) + r_cov(ligand))`, with
`ligand_distance_scale = 1.2`. This is MetalCoord's rule
(`Config.distance_threshold = 0.2`, used as `scale() = 1.2`). The covalent
radii are gemmi's (Cordero et al., 2008) as MetalCoord uses them, written into
the generated table. Other metal atoms within the cutoff are recorded as metal
neighbors (for example the other Fe atoms of an Fe4S4 cluster) and are not
ligands. Metals are never bonded in the molecule (MolIO and OEChem's PDB
reader leave them unbonded), so ligands are found by distance only. Atoms
with non-finite coordinates are skipped; a metal with non-finite coordinates
is not a site and is not counted as assessed.

Each ligand gets a donor type:

| Donor type | Atoms |
|---|---|
| `CYS_S` | Cys SG |
| `HIS_N` | His ND1, NE2 |
| `CARBOXYLATE_O` | Asp OD1, OD2; Glu OE1, OE2; OXT |
| `AMIDE_O` | Asn OD1, Gln OE1 |
| `HYDROXYL_O` | Ser OG, Thr OG1, Tyr OH |
| `BACKBONE_O` | O of a standard residue |
| `BACKBONE_N` | N of a standard residue, for Cu and Ni only |
| `MET_S` | Met SD |
| `PORPHYRIN_N` | NA, NB, NC, ND of a heme group |
| `CLUSTER_S` | S atoms of SF4, FES, F3S |
| `WATER_O` | O of HOH, WAT, DOD |
| `IMPLAUSIBLE` | any other N, O or S atom of a standard residue (backbone N, Lys NZ, Arg NE/NH1/NH2, Asn ND2, Gln NE2, Trp NE1) |
| `OTHER` | every other ligand atom (ligands, non-standard residues, halides) |

Backbone N is plausible only for Cu and Ni (deprotonated amide coordination
by Cu(II) and Ni(II), as in the ATCUN motif): for those two metals it is
typed `BACKBONE_N`, and for every other metal `IMPLAUSIBLE`.

A residue contributes one donor to the motif signature however many of its
atoms are ligands, so a bidentate Asp counts once. The number of ligand atoms
from a residue is its denticity.

## Motif classification (`metal/motifs`)

The motif signature of a site is the multiset of residue-level donor types
from protein residues and cofactors (`CYS_S`, `HIS_N`, `CARBOXYLATE_O`,
`AMIDE_O`, `HYDROXYL_O`, `BACKBONE_O`, `BACKBONE_N`, `MET_S`, `IMPLAUSIBLE`,
`PORPHYRIN_N` counted once per
heme, `CLUSTER_S` counted once per cluster). Waters and `OTHER` ligands are
not part of the signature; they fill the remaining positions and count toward
the coordination number, because a catalytic water is often missing from a
deposited model or a prediction.

The motif table is a hand-written C++ table in `metal/motifs.cpp`. Its rows
are categorical definitions, not numeric data, and each row cites its source
in a comment. Rows are tried in order and the first match wins. Each row gives
the metals it applies to, the signature it requires, an expected
coordination-number range and the expected MetalCoord classes:

| Motif | Metal | Signature (protein and cofactor donors) | CN | Expected classes | Source |
|---|---|---|---|---|---|
| Fe-S cluster, Cys | Fe | cluster + Cys, or cluster + Cys2 | 4 | tetrahedral | Beinert, Holm & Münck (1997) |
| Rieske Fe-S | Fe | cluster + His2 | 4 | tetrahedral | Beinert, Holm & Münck (1997) |
| rubredoxin Fe Cys4 | Fe | Cys4 | 4 | tetrahedral | Beinert, Holm & Münck (1997) |
| heme, proximal His | Fe | porphyrin + His | 5–6 | square-pyramid, octahedral | Poulos (2014) |
| heme, bis-His | Fe | porphyrin + His2 | 6 | octahedral | Poulos (2014) |
| heme, His/Met | Fe | porphyrin + His + Met | 6 | octahedral | Poulos (2014) |
| heme, Cys thiolate | Fe | porphyrin + Cys | 5–6 | square-pyramid, octahedral | Poulos (2014) |
| Zn structural Cys4 | Zn | Cys4 | 4 | tetrahedral | Vallee & Auld (1990) |
| Zn structural Cys3His | Zn | Cys3 His | 4 | tetrahedral | Vallee & Auld (1990) |
| Zn finger Cys2His2 | Zn | Cys2 His2 | 4 | tetrahedral | Vallee & Auld (1990) |
| Zn catalytic Cys2His | Zn | Cys2 His | 4–5 | tetrahedral, trigonal-bipyramid, square-pyramid | Vallee & Auld (1990) |
| Zn catalytic His3 | Zn | His3 | 4–5 | tetrahedral, trigonal-bipyramid, square-pyramid | Vallee & Auld (1990) |
| Zn catalytic His2 carboxylate | Zn | His2 + one Asp/Glu | 4–5 | tetrahedral, trigonal-bipyramid, square-pyramid | Vallee & Auld (1990) |
| 2-His-1-carboxylate facial triad | Fe, Mn | His2 + one Asp/Glu | 4–6 | tetrahedral, square-pyramid, trigonal-bipyramid, octahedral | Hegg & Que (1997) |
| type 1 (blue) Cu | Cu | His2 Cys, optionally + Met or backbone O or Gln O | 3–4 | trigonal-planar, pyramid, tetrahedral, trigonal-pyramid | Solomon et al. (2004) |
| type 2 Cu | Cu | His3 or His4, no Cys, optionally + carboxylate | 4–5 | square-planar, square-non-planar, square-pyramid, trigonal-bipyramid | Solomon et al. (2014) |
| EF-hand Ca | Ca | see below | 6–8 | octahedral, pentagonal-bipyramid, square-antiprismatic, dodecahedral, bicapped-octahedral | Gifford, Walsh & Vogel (2007) |

"Optionally +" means the signature may contain those donors and nothing
else beyond the required ones; every other row requires the signature exactly.

The EF-hand row is defined on residues, not on the signature alone: a Ca site
whose protein donors all belong to one chain within a window of 12
consecutive residue numbers, with at least four protein O donors, where the
donor residue with the highest number in the window is a bidentate Asp or
Glu.

References (full):

- Beinert H, Holm RH, Münck E (1997). Iron-sulfur clusters: nature's modular,
  multipurpose structures. Science 277, 653–659.
- Gifford JL, Walsh MP, Vogel HJ (2007). Structures and metal-ion-binding
  properties of the Ca2+-binding helix-loop-helix EF-hand motifs. Biochem J
  405, 199–221.
- Hegg EL, Que L Jr (1997). The 2-His-1-carboxylate facial triad: an
  emerging structural motif in mononuclear non-heme iron(II) enzymes. Eur J
  Biochem 250, 625–629.
- Poulos TL (2014). Heme enzyme structure and function. Chem Rev 114,
  3919–3962.
- Solomon EI, Szilagyi RK, DeBeer George S, Basumallick L (2004). Electronic
  structures of metal sites in proteins and models: contributions to
  function in blue copper proteins. Chem Rev 104, 419–458.
- Solomon EI, Heppner DE, Johnston EM, et al. (2014). Copper active sites in
  biology. Chem Rev 114, 3659–3853.
- Vallee BL, Auld DS (1990). Zinc coordination, function, and structure of
  zinc enzymes and other proteins. Biochemistry 29, 5647–5659.

A site that matches no row gets the generic expectations for its metal from
the generated table: the coordination numbers, and the MetalCoord classes,
that each make up at least 5% of that metal's COD sites in MetalCoord's
`classes.zip`. The CN range is the smallest to the largest such coordination
number.

## Polyhedron fit (`metal/polyhedra`)

The fit reproduces MetalCoord 0.2.7's Procrustes distance
(`metalCoord/correspondense/procrustes.py`):

- The point set is the metal followed by its ligands, in actual positions,
  translated so the metal is at the origin. The ideal set is the class's
  coordinates from `ideal.csv`, metal first, translated the same way.
- Both sets are mapped to preshape space with the Helmert matrix and scaled
  to unit norm (`preshape`). The ideal set is fitted to the observed set by
  rotation and scaling (`procrustes_fit`), and the distance is the Frobenius
  norm of the difference of the two preshapes (`frobenius_distance`).
- The distance is minimized over assignments of observed ligands to ideal
  positions, with the metal fixed to the ideal centre. For coordination
  numbers up to 6 the search is exhaustive. Above 6 it follows MetalCoord's
  incremental search: extend partial assignments up to 6 positions at a time
  and keep the partial assignments within `min(best + 0.1, 0.2)` of the best
  partial distance.

A site is fitted against every ideal class whose coordination number equals
its ligand count. The best class is the one with the smallest distance. The
fit is not attempted for fewer than two ligands.

## `metal_coordination` findings

Every assessed site gives one `metal_site` finding (INFO, kind GROUP), so a
reader sees what the structure contains. Its message names the metal, the
motif (or "no recognized motif"), the coordination number and the best class
with its distance, for example
`ZN A 201: Zn finger Cys2His2, CN 4, tetrahedral (Procrustes 0.081)`.
Its details are `coordination_number`, `procrustes_distance` (omitted when no
fit was attempted) and `n_waters`.

Problem findings, all kind GROUP:

| Code | Default severity | When |
|---|---|---|
| `metal_undercoordinated` | WARNING | coordination number below the motif's or the generic range; a metal with no ligands is reported here |
| `metal_overcoordinated` | WARNING | coordination number above the range |
| `metal_geometry_irregular` | WARNING | a fit was attempted and the best class's distance exceeds `max_procrustes_distance` (0.3, MetalCoord's `procrustes_threshold`) |
| `metal_geometry_unexpected` | INFO | the best class fits within the threshold but is not one the motif (or generic expectation) lists |
| `metal_ligand_distance` | WARNING | a metal-ligand distance is more than `max_distance_z` (4.0) standard deviations from the nearest distance mode for that pair |

Distance modes are looked up by (metal, best class, donor element) first and
by (metal, donor element) when that row is missing or no class fitted. A
distance with no row at either level is not judged. For heme and
iron-sulfur sites, distances to `PORPHYRIN_N` and `CLUSTER_S` ligands are not
judged: they are internal to the cofactor. Coordination number and polyhedron
are judged on the whole site, as MetalCoord does.

In every finding the metal is SUBJECT and the ligands are CONTEXT, except in
`metal_ligand_distance`, where the ligand at fault is SUBJECT as well.

Metrics: `n_sites`, `n_assessed`, `n_skipped_cofactor`, `n_motif_matched`,
`n_undercoordinated`, `n_overcoordinated`, `n_geometry_irregular`,
`n_geometry_unexpected`, `n_distance_outliers`.

Status is NOT_APPLICABLE when no metal in scope is found (message: "no metal
sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn"), otherwise
`status_from_findings`.

`MetalCoordinationOptions`:

```cpp
struct MetalCoordinationOptions {
    double ligand_distance_scale = 1.2;    ///< MetalCoord's covalent-radius scale.
    double max_procrustes_distance = 0.3;  ///< MetalCoord's procrustes_threshold.
    double max_distance_z = 4.0;
    Severity coordination_number_severity = Severity::WARNING;
    Severity geometry_irregular_severity = Severity::WARNING;
    Severity geometry_unexpected_severity = Severity::INFO;
    Severity distance_severity = Severity::WARNING;
};
```

The constructor throws `std::invalid_argument` for a non-finite or
non-positive scale, distance or z limit, a scale below 1.0, or a severity
that is not INFO, WARNING or ERROR.

## `metal_ligand_residues` findings

Each ligand atom of a standard residue at an assessed site is a donor. State
findings:

| Code | Severity | When |
|---|---|---|
| `metal_ligand_disulfide` | ERROR (fixed) | a coordinating Cys SG is bonded to another SG |
| `metal_ligand_modified` | ERROR (fixed) | the donor atom has a bond to a heavy atom outside the standard residue topology (other than the SG-SG bond above), for example Cys145 SG in 6LU7 |
| `metal_ligand_protonated` | WARNING | the file has hydrogens and a hydrogen is bonded to a His ring N, Cys SG or Asp/Glu carboxylate O that coordinates the metal |
| `metal_ligand_implausible` | WARNING | the donor is typed `IMPLAUSIBLE` |

The two ERROR findings have a fixed severity because the state cannot
coordinate a metal, as `atom_integrity` reports ERROR without an option.
Ser, Thr and Tyr hydroxyls are not checked for protonation: a hydroxyl often
coordinates while still donating its hydrogen (Ser17 and Thr35 to Mg in Ras).

Geometry findings (default severity INFO, `geometry_severity`):

| Code | Donor | Measurement | Default limit |
|---|---|---|---|
| `metal_ligand_his_out_of_plane` | His ND1 or NE2 | angle between the N→metal vector and the best plane of the five ring atoms | 25° |
| `metal_ligand_his_off_axis` | His ND1 or NE2 | difference of the two metal-N-C angles, to the two ring carbons bonded to that N (CG and CE1 for ND1; CD2 and CE1 for NE2) | 20° |
| `metal_ligand_cys_angle` | Cys SG | CB-SG-metal angle outside the range | 90° to 125° |
| `metal_ligand_carboxylate_out_of_plane` | Asp/Glu O | angle between the O→metal vector and the plane of the carboxyl C, its two O atoms and the preceding C | 45° |
| `metal_ligand_met_angle` | Met SD | CG-SD-metal or CE-SD-metal angle outside the range | 90° to 130° |

Assumption: the five default limits above (25°, 20°, 90–125°, 45°,
90–130°) are consistent with the donor-side distributions in Harding (1999,
Acta Cryst D55, 1432–1443) and Harding (2000, Acta Cryst D56, 857–867);
validate via reading those papers' tables (the session could not reach
journals.iucr.org) and via the measured distributions on the fixtures. Until
validated, `geometry_severity` defaults to INFO so these findings cannot
change a status. When a limit is confirmed, its source is cited in the option
comment, and the default severity becomes WARNING in the same commit.

Carboxylate findings carry a `denticity` detail (1 or 2). Every residue
finding is kind GROUP with the donor atom SUBJECT, the metal PARTNER, and the
atoms that define the measurement CONTEXT; the observed angle goes in
`observed` and the limit in `expected`.

Metrics: `n_donors`, `n_residues`, and one count per finding code.

Status is NOT_APPLICABLE when no site has a standard-residue donor (message:
"no standard amino-acid residues coordinate a metal"), otherwise
`status_from_findings`.

`MetalLigandResidueOptions`:

```cpp
struct MetalLigandResidueOptions {
    double ligand_distance_scale = 1.2;
    double his_max_out_of_plane = 25.0;
    double his_max_angle_difference = 20.0;
    double cys_min_angle = 90.0;
    double cys_max_angle = 125.0;
    double carboxylate_max_out_of_plane = 45.0;
    double met_min_angle = 90.0;
    double met_max_angle = 130.0;
    Severity protonated_severity = Severity::WARNING;
    Severity implausible_severity = Severity::WARNING;
    Severity geometry_severity = Severity::INFO;
};
```

The constructor validates as `MetalCoordinationOptions` does, plus: each
angle is finite and within (0, 180], and each minimum is below its maximum.

## Reference data

`scripts/generate_metal_coordination.py` runs under CCP4's `ccp4-python`,
which has `metalCoord` 0.2.7 and `gemmi`. It reads MetalCoord's `ideal.csv`
and `classes.zip` from the installed package, and writes
`src/StructureHealth/data/metalcoord_reference.cpp` with:

- the ideal coordinates of every class with coordination number 2 to 9 that
  is not a sandwich class
- distance modes (mean, standard deviation, sample count) for each
  (metal, class, donor element) and each (metal, donor element) for the
  scoped metals and N, O, S, Cl, Br, I, computed with MetalCoord's own
  `metalCoord.analysis.cluster.modes`, dropping groups with fewer than 30
  distances (MetalCoord's `min_sample_size`)
- the generic per-metal coordination numbers and classes at or above 5% of
  that metal's COD sites
- gemmi's covalent radii for the scoped metals and donor elements

The file header records the MetalCoord version, gemmi version, and the
SHA-256 of `ideal.csv` and `classes.zip`, as `engh_huber_2001.cpp` records its
source digest. The file carries an MPL-2.0 notice, because MetalCoord's data
and gemmi's radii are MPL-2.0; the README's license section says that this
one file is MPL-2.0 and the rest of vallis-bio is MIT.

`tests/python/StructureHealth/test_generate_metal_coordination.py` checks the
header lines, and regenerates the file byte for byte when
`VALLIS_STRUCTUREHEALTH_CCP4_PYTHON` names a `ccp4-python` (or one is found at
`~/Applications/ccp4-9/bin/ccp4-python`) whose MetalCoord data matches the
recorded digests. It skips otherwise, and fails when the variable names a
missing file, as the Engh & Huber regeneration test does.

## Testing

C++ unit tests (GoogleTest, `tests/cpp/StructureHealth/`), on molecules built
in the test, as the existing tests build them:

- `test_metal_sites.cpp`: cutoff at exactly the scaled radius sum, hydrogens
  and carbon excluded, metal neighbors kept out of the ligand list, each donor
  type, backbone N typed `BACKBONE_N` only for Cu and Ni, alternate locations
  never mixed, non-finite coordinates skipped, cofactor metals in scope and
  other multi-atom groups skipped.
- `test_metal_polyhedra.cpp`: each ideal class fits itself with distance 0;
  a rotated, permuted, scaled copy fits with distance 0 and the same class;
  noise of 0.05 Å keeps the class; a tetrahedron is not reported as square
  planar.
- `test_metal_motifs.cpp`: one test per motif row, first-match order, waters
  excluded from the signature, bidentate Asp counted once, the EF-hand window
  rule (inside and just outside the window), and an unmatched site falling
  back to generic expectations.
- `test_metal_coordination.cpp` and `test_metal_ligand_residues.cpp`: option
  validation, each finding code produced and not produced at its limit, NOT_APPLICABLE
  messages, metrics.

Fixtures and reference:

- New PDB files in `tests/data/`, one per motif family: 3KS3 (carbonic
  anhydrase II, Zn His3), 1AAY (Zif268, Zn Cys2His2), 1IRO (rubredoxin, Fe
  Cys4), 1CLL (calmodulin, EF-hand Ca), 1PLC (plastocyanin, type 1 Cu), 5P21
  (Ras, Mg), 2FDN (ferredoxin, Fe4S4), plus the existing 1A6M (myoglobin, heme
  Fe with proximal His). Assumption: each entry holds the site named here at
  a resolution good enough to serve as a reference; validate via the plan's
  first task, which downloads the files and runs MetalCoord on each before
  anything depends on them. An entry that fails is replaced with another of
  the same motif, recorded in the plan.
- `scripts/generate_metalcoord_fixtures.py` (run under `ccp4-python`) runs
  `metalCoord stats` on each metal residue of each fixture and writes
  `tests/data/metalcoord_reference.tsv`: one row per site with chain, residue,
  metal, ligand atoms, coordination number, best class and Procrustes
  distance. `test_metal_reference.cpp` checks that, for every row, our site
  has the same ligand atoms, the same coordination number and the same best
  class, and a Procrustes distance within 0.02 of MetalCoord's. Distance
  statistics are not compared: MetalCoord matches the whole ligand set against
  COD, and these checks look up per donor element.
- Edited copies built in the tests from the fixtures: a disulfide between two
  coordinating Cys of 1IRO, an HE2 added to a coordinating NE2 of 3KS3, the Zn
  of 3KS3 moved 0.8 Å, and a coordinating His side chain of 3KS3 rotated out of
  plane, each producing its finding.
- Counts of each finding code are pinned on every fixture after the findings
  are checked by hand.

Suite and Python:

- `test_protein_suite.cpp` and `tests/python/StructureHealth/test_protein_health.py`
  expect nine children in the new order.
- `test_cli_golden.py`: before comparing a report with the oehealth 0.4.0
  baseline, the comparison removes the `metal_coordination` and
  `metal_ligand_residues` nodes from the actual report. The baseline files are
  not changed. `DEFAULT_LEAVES` gains the two names after
  `buried_unsatisfied_hbonds`, and the module docstring says which nodes are
  removed and why. None of the golden inputs (1IEP, 1crn, STI_ideal.sdf) has a
  metal in scope, so both new checks are NOT_APPLICABLE there and the
  recorded exit codes still hold.
- A Python test runs both assessments on 1A6M through the bindings.

Documentation: README (the checks, the MPL-2.0 file), CHANGELOG, the
`suites.h` comment for `make_protein_health_suite`.

## Decisions

- **MetalCoord's data is the reference for polyhedra and distances.** The
  ideal polyhedra, distance modes, generic expectations and covalent radii are
  generated from MetalCoord 0.2.7's `ideal.csv` and `classes.zip` (COD-derived)
  and gemmi's radii, by a committed script, with source digests in the
  generated file. MetalCoord (Babai et al., 2024) is the CCP4 tool for metal
  sites, its data is machine-readable, and its command serves as an
  executable test reference. Rejected: Harding's protein tables (printed only,
  and the record "Reference tables are generated from `standard_geometry.cif`,
  not transcribed by hand" rules out transcription); bond-valence sums as in
  CheckMyMetal (the parameter file's redistribution license is unclear, and
  unknown Fe and Cu oxidation states make the sums ambiguous); a reference set
  mined from the PDB (it judges deposited sites against other deposited
  sites, and is the largest effort).
- **One generated file is MPL-2.0 inside the MIT project.** The generated
  table contains MPL-2.0 data, so it carries an MPL-2.0 notice and the README
  says so. MPL-2.0 is a per-file license that allows this as long as the file
  stays MPL and its source is published, which the repository and sdist do.
  Rejected: computing the polyhedra and radii ourselves (class shapes could
  drift from MetalCoord's and weaken it as a test reference, and the
  aggregated distances would still derive from MetalCoord's file).
- **Two assessments in `protein_health`.** `metal_coordination` and
  `metal_ligand_residues` follow the record "One assessment per check" and
  are appended after `buried_unsatisfied_hbonds`. Rejected: one assessment
  (site and residue findings have different subjects and options); a separate
  suite not run by default (users would have to opt in to see metal
  findings).
- **Motifs are matched on protein and cofactor donors; waters fill the open
  positions.** A missing catalytic water does not change the motif name; it
  shows up as a coordination number below the motif's range. Rejected:
  matching on all ligands (a His3 Zn without its water would match nothing);
  ignoring motifs and judging on per-metal rules alone (a 7-coordinate EF-hand
  Ca and a 4-coordinate structural Zn need different expectations).
- **Ligands are found by MetalCoord's rule, per conformer view, without
  symmetry mates.** 1.2 × the sum of covalent radii, so our sites match
  MetalCoord's. Symmetry mates are not generated: StructureHealth assesses
  the molecule as given, and no other check uses crystal symmetry. An ion on a
  symmetry axis therefore looks under-coordinated, which is why
  under-coordination is a WARNING, never an ERROR.
- **The Procrustes distance and threshold are MetalCoord's.** Actual
  positions centered on the metal, a similarity fit, and 0.3 as the
  threshold. Rejected: unit vectors (the distances would differ from
  MetalCoord's, which is the test reference); continuous shape measures
  (a different scale with no MetalCoord comparison).
- **Distances are looked up per donor element, not per residue.** COD rows
  carry the ligand element only, so Zn-N(His) shares statistics with every
  Zn-N. The lookup tries (metal, class, element) first. Rejected:
  reproducing MetalCoord's whole-site COD matching (it needs the full
  `classes.csv`, 132 MB, at run time).
- **Disulfide and covalent modification of a donor are ERROR; protonation
  and implausible donors are WARNING; donor-side geometry is INFO until its
  limits are sourced.** A Cys in a disulfide or a donor bonded to another
  molecule cannot coordinate. A hydrogen on a donor usually comes from a
  protonation tool, and an implausible donor usually means a misplaced metal
  or a mislabeled water; both are worth a WARNING but not proof of an error.
  The geometry limits have no confirmed published source yet. Rejected:
  WARNING for every residue finding (a disulfide-bonded ligand is not a
  matter of degree); WARNING for unsourced geometry limits (findings without
  a published basis would change statuses).
- **Hydroxyl protonation is not checked.** Ser, Thr and Tyr often coordinate
  while donating their hydrogen. Rejected: checking them (false findings on
  correct Mg sites such as Ras).
- **The golden tests remove the two new nodes before comparing.** The
  oehealth 0.4.0 baseline records oehealth's output and must not change.
  Rejected: re-recording the baseline (it would no longer be oehealth's
  output); keeping the checks out of the default report (see the
  two-assessment decision).
