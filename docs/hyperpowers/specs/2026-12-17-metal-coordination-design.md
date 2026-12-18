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
atoms within the candidate cutoff of it (below), using the conformer-view
helpers in `src/StructureHealth/hbond/`; a metal with no alternate locations
around it has one view and one site. An atom with alternate locations never
mixes with another conformer.

Ligands are found by MetalCoord 0.2.7's normal (non-`--simple`) ligand
finder at its `stats` defaults, ported from `get_ligands` in
`metalCoord/analysis/structures.py`. Write `k(a) = d(metal, a) / (r_cov(metal)
+ r_cov(a))` for an atom a, with gemmi's covalent radii (Cordero et al., 2008)
as MetalCoord uses them, written into the generated table.

1. Candidates are every non-hydrogen, non-metal atom with
   `k(a) < alpha`, where `alpha = 1 + ligand_distance_threshold` and
   `ligand_distance_threshold = 0.5` (MetalCoord's `-d` default), floored to
   one decimal.
2. `n0`, the definite ligands, are candidates with `k(a) <= alpha1`, where
   `alpha1 = 1.1`, lowered to `alpha - 0.2` when `1.1 > alpha - 0.1`.
   `n1`, the tentative ligands, are the other candidates.
3. For each `beta` in `{0.8, 0.9, ..., 2.0}` (MetalCoord's list) strictly between `alpha1` and
   `alpha`, from largest to smallest, repeat these steps until one of them
   says stop:
   a. If `n1` is empty, stop.
   b. If every pair of distinct atoms in `n0 ∪ n1`, definite pairs included,
      makes an angle at the metal above 60°, stop.
   c. Otherwise, among the pairs with at least one atom in `n1`, take the
      pair with the smallest angle at the metal, even if that angle is above
      60° (MetalCoord does this when only a definite-definite pair is within
      60°).
   d. Of the two atoms, take the one with the larger k. If it is in `n1` and
      its k exceeds `beta`, remove it from `n1`; otherwise stop.
4. The ligands are `n0 ∪ n1`.

At the defaults this means atoms out to 1.5 × the radius sum are considered,
atoms within 1.1 × are always ligands, and a farther atom is dropped when it
sits within 60° of a closer ligand. Carbon atoms can be candidates, as in
MetalCoord; one that survives pruning is a ligand typed `OTHER`.

Other metal atoms within `1.3 × (r_cov + r_cov)` (MetalCoord's
`metal_distance_threshold`) are recorded as metal neighbors (for example the
other Fe atoms of an Fe4S4 cluster) and are never ligands. Ligands are found
by distance whether or not the molecule bonds the metal: MolIO leaves metals
unbonded, OEChem's PDB reader drops metal CONECT bonds (1A6M's Fe-His93 NE2
bond is lost on reading), and any caller's molecule may bond them. Atoms with non-finite coordinates are
not candidates; a metal with non-finite coordinates is not a site.

MetalCoord, when no class fits a site, removes the farthest ligand and fits
again (`clean_the_farthest`). This port does not: the site is reported as it
is found (see `metal_geometry_irregular`).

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

## Motif classification (`metal/motifs`)

The motif signature of a site is a multiset with one entry per distinct
(residue, donor type) pair among its protein and cofactor ligands. A
bidentate Asp contributes one `CARBOXYLATE_O` entry; an Asp whose side chain
and backbone O both coordinate contributes `CARBOXYLATE_O` and `BACKBONE_O`.
The number of ligand atoms a residue supplies under one donor type is its
denticity for that type. Signature entries are `CYS_S`, `HIS_N`,
`CARBOXYLATE_O`, `AMIDE_O`, `HYDROXYL_O`, `BACKBONE_O`, `BACKBONE_N`,
`MET_S`, `IMPLAUSIBLE`, `PORPHYRIN_N` (one per heme) and `CLUSTER_S` (one per
cluster). Waters and `OTHER` ligands are not part of the signature; they fill
the remaining positions and count toward the coordination number, because a
catalytic water is often missing from a deposited model or a prediction. A
site with an `IMPLAUSIBLE` entry matches no row.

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
| type 1 (blue) Cu | Cu | His2 Cys, optionally + one of Met, backbone O, amide O | 3–4 | trigonal-planar, pyramid, tetrahedral, trigonal-pyramid | Solomon et al. (2004) |
| type 2 Cu | Cu | His3 or His4, no Cys, optionally + carboxylate | 4–5 | square-planar, square-non-planar, square-pyramid, trigonal-bipyramid | Solomon et al. (2014) |
| EF-hand Ca | Ca | see below | 6–8 | octahedral, pentagonal-bipyramid, square-antiprismatic, dodecahedral, bicapped-octahedral | Gifford, Walsh & Vogel (2007) |

"Optionally +" means the signature may contain those donors and nothing
else beyond the required ones; every other row requires the signature exactly.

The EF-hand row is defined on residues, not on the signature alone: a Ca site
whose protein donor residues all belong to one chain and lie within 12
consecutive residues of that chain, counted by position in
`StructureContext::GetResidues()` order (file order, so insertion codes and
numbering gaps do not matter), with at least four protein O ligand atoms,
where the last donor residue in that order is a Glu or Asp with denticity 2.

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

The fit uses MetalCoord 0.2.7's Procrustes distance
(`metalCoord/correspondense/procrustes.py`), with an exhaustive assignment
search:

- The point set is the metal followed by its ligands, in actual positions,
  translated so the metal is at the origin. The ideal set is the class's
  coordinates from `ideal.csv`, metal first, translated the same way.
- Both sets are mapped to preshape space with the Helmert matrix and scaled
  to unit norm (`preshape`). The ideal set is fitted to the observed set by
  rotation and scaling (`procrustes_fit`), and the distance is the Frobenius
  norm of the difference of the two preshapes (`frobenius_distance`).
- The distance is minimized over every assignment of observed ligands to
  ideal positions, with the metal fixed to the ideal centre (up to 9! =
  362,880 assignments at CN 9, for the one class at that CN).

MetalCoord's `fit` searches exhaustively too, except at 8 or more points
(CN 7 and up) when it detects rings among the ligand positions, where it
searches only assignments that keep rings together, a subset of all
assignments. The exhaustive search therefore never gives a larger distance
than MetalCoord's, and gives the same distance whenever MetalCoord's best
assignment is also the overall best. Its incremental fitter applies only at
12 or more points, beyond this scope.

A site is fitted against every ideal class whose coordination number equals
its ligand count. The best class is the one with the smallest distance;
ties go to the class that comes first in `ideal.csv`. No fit is attempted
when the ligand count is below 2 or above 9, where `ideal.csv` has no
non-sandwich class.

## `metal_coordination` findings

Every assessed site gives one `metal_site` finding (INFO, kind GROUP), so a
reader sees what the structure contains. Its message names the metal, the
motif (or "no recognized motif"), the coordination number and the best class
with its distance, for example
`ZN A 201: Zn finger Cys2His2, CN 4, tetrahedral (Procrustes 0.081)`.
When no fit was attempted the class part reads `no polyhedron fitted`, for
example `NA A 301: no recognized motif, CN 1, no polyhedron fitted`.
In the messages of both checks, a site whose conformer view X is not blank
names its metal with ` (altloc X)` appended, so the findings of a metal split
across views do not read alike.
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

`metal_geometry_irregular` and `metal_geometry_unexpected` need a fit, so
a site with no fit attempted gets neither; its coordination number is still
judged, and a CN above 9 is above every range in the table.

Distance modes are looked up by (metal, best class, donor element) first and
by (metal, donor element) when that row is missing or no class fitted. A
distance with no row at either level is not judged.

Heme and iron-sulfur sites are judged only on what the protein contributes,
because the cofactor's own geometry is out of scope. Their `metal_site`
summary still reports the whole site's motif, CN and best class. They get no
`metal_undercoordinated`, `metal_overcoordinated`,
`metal_geometry_irregular` or `metal_geometry_unexpected` finding, and
distances to `PORPHYRIN_N` and `CLUSTER_S` ligands are not judged. A heme or
cluster metal whose protein donors match no motif row (for example a heme
with no axial protein ligand) is named "no recognized motif" in its summary
and gets no problem finding from that. Distances to protein, water and
other ligands are judged as for any site, and `metal_ligand_residues`
judges the protein donors.

In every finding the metal is SUBJECT and the ligands are CONTEXT, except in
`metal_ligand_distance`, where the ligand at fault is SUBJECT as well.

Metrics:

- `n_metals`: metal atoms in scope with finite coordinates, counted once
  whatever their views.
- `n_sites`: sites (metal atom × conformer view) among those metals; every
  site is assessed and gets a `metal_site` finding.
- `n_skipped_cofactor`: metal atoms of the scoped elements inside a
  multi-atom hetero group other than heme and Fe-S, not assessed.
- `n_motif_matched`: sites whose motif matched a table row.
- `n_undercoordinated`, `n_overcoordinated`, `n_geometry_irregular`,
  `n_geometry_unexpected`: sites with that finding.
- `n_distance_outliers`: `metal_ligand_distance` findings (one per site and
  ligand atom).

Status is NOT_APPLICABLE when no metal in scope is found (message: "no metal
sites of Na, K, Mg, Ca, Mn, Fe, Co, Ni, Cu or Zn"), otherwise
`status_from_findings`.

`MetalCoordinationOptions`:

```cpp
struct MetalCoordinationOptions {
    double ligand_distance_threshold = 0.5; ///< MetalCoord's stats -d default.
    double max_procrustes_distance = 0.3;   ///< MetalCoord's procrustes_threshold.
    double max_distance_z = 4.0;
    Severity coordination_number_severity = Severity::WARNING;
    Severity geometry_irregular_severity = Severity::WARNING;
    Severity geometry_unexpected_severity = Severity::INFO;
    Severity distance_severity = Severity::WARNING;
};
```

The constructor throws `std::invalid_argument` when
`ligand_distance_threshold` is not finite or outside (0, 1] (MetalCoord's
`Range(0, 1)`), when `max_procrustes_distance` or `max_distance_z` is not
finite or not positive, or when a severity is not INFO, WARNING or ERROR.

## `metal_ligand_residues` findings

Each ligand atom of a standard residue at an assessed site is a donor. State
findings:

| Code | Default severity | When |
|---|---|---|
| `metal_ligand_disulfide` | ERROR | a coordinating Cys SG is bonded to another SG |
| `metal_ligand_modified` | ERROR | the donor atom has a bond to a heavy atom that its residue topology does not explain (below), for example Cys145 SG in 6LU7 |
| `metal_ligand_protonated` | WARNING | the file has hydrogens and a hydrogen is bonded to a His ring N, Cys SG or Asp/Glu carboxylate O that coordinates the metal |
| `metal_ligand_implausible` | WARNING | the donor is typed `IMPLAUSIBLE` |

A heavy-atom bond of a donor atom is explained when it is one of:

- a bond of the donor's residue listed in the generated Engh & Huber residue
  bond rows (`data::residue_bonds()`, the topology `missing_atoms` already
  uses), with the HIS variants sharing one list;
- the peptide bond C(i)–N(i+1), for a backbone N donor;
- the SG–SG bond, which gives `metal_ligand_disulfide` instead;
- a bond to any metal atom, because coordination bonds are legitimate and
  molecules from readers that keep CONECT bonds carry them.

Any other heavy-atom neighbor gives `metal_ligand_modified`. Hydrogens are
never modifications. Ser, Thr and Tyr hydroxyls are not checked for
protonation: a hydroxyl often coordinates while still donating its hydrogen
(Ser17 and Thr35 to Mg in Ras).

Geometry findings, each with its own severity option, all INFO by default:

| Code | Donor | Measurement | Default limit |
|---|---|---|---|
| `metal_ligand_his_out_of_plane` | His ND1 or NE2 | angle between the N→metal vector and the least-squares plane of CG, ND1, CD2, CE1, NE2 | 25° |
| `metal_ligand_his_off_axis` | His ND1 or NE2 | difference of the two metal-N-C angles, to the two ring carbons bonded to that N (CG and CE1 for ND1; CD2 and CE1 for NE2) | 20° |
| `metal_ligand_cys_angle` | Cys SG | CB-SG-metal angle outside the range | 90° to 125° |
| `metal_ligand_carboxylate_out_of_plane` | Asp OD1/OD2, Glu OE1/OE2 | angle between the O→metal vector and the least-squares plane of the carboxyl C (CG or CD), its two O atoms and the preceding C (CB or CG) | 45° |
| `metal_ligand_met_angle` | Met SD | CG-SD-metal or CE-SD-metal angle outside the range | 90° to 130° |

The atoms that define a measurement are taken from the site's conformer
view. When one of them is missing, has no atom in that view, or has
non-finite coordinates, that measurement is skipped and counted in
`n_geometry_skipped`; the donor's state findings still apply.

Assumption: the five default limits above (25°, 20°, 90–125°, 45°,
90–130°) are consistent with the donor-side distributions in Harding (1999,
Acta Cryst D55, 1432–1443) and Harding (2000, Acta Cryst D56, 857–867);
validate via reading those papers' tables (the session could not reach
journals.iucr.org) and via the measured distributions on the fixtures. Until
a limit is validated, its finding's severity option defaults to INFO so it
cannot change a status. When a limit is confirmed, its source is cited in
the option comment and that one finding's default severity becomes WARNING
in the same commit; the others are unaffected.

Carboxylate findings carry a `denticity` detail (1 or 2). Every residue
finding is kind GROUP with the donor atom SUBJECT, the metal PARTNER, and the
atoms that define the measurement CONTEXT; the observed angle goes in
`observed` and the limit in `expected`.

Metrics:

- `n_donors`: (site, donor atom) pairs from standard residues; a donor atom
  at two sites (two metals, or two views) counts twice.
- `n_residues`: distinct residues (chain, number, insertion code, name)
  among those donors.
- `n_geometry_skipped`: measurements skipped for missing or non-finite atoms.
- One count per finding code: findings of that code.

Status is NOT_APPLICABLE when no site has a standard-residue donor (message:
"no standard amino-acid residues coordinate a metal"), otherwise
`status_from_findings`.

`MetalLigandResidueOptions`:

```cpp
struct MetalLigandResidueOptions {
    double ligand_distance_threshold = 0.5;
    double his_max_out_of_plane = 25.0;
    double his_max_angle_difference = 20.0;
    double cys_min_angle = 90.0;
    double cys_max_angle = 125.0;
    double carboxylate_max_out_of_plane = 45.0;
    double met_min_angle = 90.0;
    double met_max_angle = 130.0;
    Severity disulfide_severity = Severity::ERROR;
    Severity modified_severity = Severity::ERROR;
    Severity protonated_severity = Severity::WARNING;
    Severity implausible_severity = Severity::WARNING;
    Severity his_out_of_plane_severity = Severity::INFO;
    Severity his_off_axis_severity = Severity::INFO;
    Severity cys_angle_severity = Severity::INFO;
    Severity carboxylate_out_of_plane_severity = Severity::INFO;
    Severity met_angle_severity = Severity::INFO;
};
```

The constructor validates `ligand_distance_threshold` and the severities as
`MetalCoordinationOptions` does, plus: each angle is finite and within
(0, 180], and each minimum is below its maximum.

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

- `test_metal_sites.cpp`: an atom at exactly 1.1 × the radius sum is a
  definite ligand; a tentative atom within 60° of a closer ligand is pruned
  and one beyond 60° is kept; when only two definite ligands are within 60°
  of each other, the tentative pair with the smallest angle is still
  considered, as in MetalCoord; an atom at 1.5 × is not a candidate;
  hydrogens excluded; a carbon that survives pruning is typed `OTHER`; metal
  neighbors kept out of the ligand list; each donor type; backbone N typed
  `BACKBONE_N` only for Cu and Ni; alternate locations never mixed;
  non-finite coordinates skipped; a molecule with an explicit metal-donor
  bond gives the same site as one without; heme and cluster metals in scope
  and other multi-atom groups skipped.
- `test_metal_polyhedra.cpp`: each ideal class fits itself with distance 0;
  a rotated, permuted, scaled copy fits with distance 0 and the same class;
  noise of 0.05 Å keeps the class; a tetrahedron is not reported as square
  planar; no fit for 0, 1 or 10 ligands.
- `test_metal_motifs.cpp`: one test per motif row, first-match order, waters
  excluded from the signature, bidentate Asp counted once, an Asp with side
  chain and backbone O counted under both types, an `IMPLAUSIBLE` entry
  matching no row, the EF-hand window rule (inside and just outside the
  window, and across an insertion code), and an unmatched site falling back
  to generic expectations.
- `test_metal_coordination.cpp` and `test_metal_ligand_residues.cpp`: option
  validation, each finding code produced and not produced at its limit, the
  summary message with and without a fit, heme and cluster sites getting no
  CN or polyhedron findings, a backbone N donor's peptide bond and a donor's
  bond to the metal not reported as modifications, a missing ring atom
  skipping His measurements, NOT_APPLICABLE messages, metrics.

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
  `metalCoord --no-progress stats -l <residue> -p <file> -o <json>` with the
  defaults written out (`-d 0.5 -t 0.3`, not `--simple`) on each metal
  residue of each fixture, and writes `tests/data/metalcoord_reference.tsv`:
  one row per site with chain, residue, metal, ligand atoms, coordination
  number, best class (lowest Procrustes distance in the report) and
  Procrustes distance, plus a `cleaned` column that is 1 when MetalCoord
  dropped ligands with `clean_the_farthest` (its reported coordination number
  is below its initial candidate count, read from its log). The file's header
  comment records the MetalCoord version, the exact command, and the SHA-256
  of each fixture file.
- `test_metal_reference.cpp` checks every row with `cleaned` 0: same ligand
  atoms, same coordination number, same best class, and a Procrustes
  distance no larger than MetalCoord's plus 0.005 and no smaller than
  MetalCoord's minus 0.02 (ours may be smaller when MetalCoord's
  ring-restricted search missed the overall best). Rows where MetalCoord
  lists no class (Procrustes -1.000; 1CLL CA 149 and CA 152) are compared on
  ligand atoms and coordination number only. For a row with `cleaned`
  1, it checks that our site has MetalCoord's initial ligand count and a
  `metal_geometry_irregular` finding. Distance statistics are not compared:
  MetalCoord matches the whole ligand set against COD, and these checks look
  up per donor element.
- `tests/python/StructureHealth/test_generate_metalcoord_fixtures.py`
  checks the TSV header and fixture digests, and regenerates the TSV byte
  for byte under the same conditions as the reference-data regeneration
  test.
- Edited copies built in the tests from the fixtures: a disulfide between two
  coordinating Cys of 1IRO, an HE2 added to a coordinating NE2 of 3KS3, the Zn
  of 3KS3 moved 0.8 Å, and a coordinating His side chain of 3KS3 rotated out of
  plane, each producing its finding.
- Counts of each finding code are pinned on every fixture after the findings
  are checked by hand.

Suite and Python:

- `test_protein_suite.cpp` and `tests/python/StructureHealth/test_protein_health.py`
  expect ten children (`protein_geometry` and nine checks) in the new order.
- `test_cli_golden.py`: before comparing a report with the oehealth 0.4.0
  baseline, the comparison removes the `metal_coordination` and
  `metal_ligand_residues` nodes from the actual report. The baseline files are
  not changed. `DEFAULT_LEAVES` gains the two names after
  `buried_unsatisfied_hbonds`, and the module docstring says which nodes are
  removed and why. None of the golden inputs (1IEP, 1crn, STI_ideal.sdf) has a
  metal in scope, so both new checks are NOT_APPLICABLE there and the
  recorded exit codes still hold.
- A Python test runs both assessments on 1A6M through the bindings.

Build: the new sources join `VALLIS_BIO_SOURCES` in `CMakeLists.txt`, the
new tests join `tests/cpp/StructureHealth/CMakeLists.txt`, and the two public
headers are included from the umbrella header
`include/vallis/bio/StructureHealth/StructureHealth.h`.

Documentation: README (the checks, the MPL-2.0 file), CHANGELOG, the
`suites.h` comment for `make_protein_health_suite`.

## Build stages

The plan runs these stages in order, each ending with its tests passing:

1. Reference data and fixtures: the two generator scripts, the generated
   table, the fixture PDB files and the MetalCoord TSV, with their
   regeneration tests. The fixture Assumption is settled here.
2. Site finding and polyhedra: `metal/sites`, `metal/polyhedra`, their unit
   tests, and `test_metal_reference.cpp`.
3. Motifs and `metal_coordination`: `metal/motifs`, the assessment and its
   tests.
4. `metal_ligand_residues`: the assessment and its tests.
5. Integration: suite order, SWIG and Python exports, umbrella header, golden
   test change, Python tests, README and CHANGELOG.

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
- **Ligands are found by MetalCoord's normal finder, per conformer view,
  without symmetry mates.** Candidates out to 1.5 × the radius sum, definite
  ligands within 1.1 ×, and angular pruning of the rest, as `metalCoord
  stats` does by default, so our sites match MetalCoord's. Rejected:
  MetalCoord's `--simple` mode at 1.2 × (it misses long but real bonds such
  as the axial Cu–SD(Met) in plastocyanin, about 2.9 Å against a 2.84 Å
  cutoff); a cutoff of our own (no reference to compare with). MetalCoord's
  `clean_the_farthest` retry is not ported: dropping a ligand to make a
  class fit would hide the irregularity this check reports. Symmetry mates
  are not generated: StructureHealth assesses the molecule as given, and no
  other check uses crystal symmetry. An ion on a symmetry axis therefore
  looks under-coordinated, which is why under-coordination is a WARNING,
  never an ERROR.
- **The Procrustes distance and threshold are MetalCoord's; the search is
  exhaustive.** Actual positions centered on the metal, a similarity fit,
  and 0.3 as the threshold. All assignments are searched up to CN 9, which
  MetalCoord also does except when it restricts CN 7 and up to
  ring-preserving assignments. Rejected: porting MetalCoord's ring detection
  (it only narrows the search, so it can only find an equal or larger
  distance); unit vectors (the distances would differ from MetalCoord's,
  which is the test reference); continuous shape measures (a different scale
  with no MetalCoord comparison).
- **Heme and iron-sulfur sites are judged only on what the protein
  contributes.** Their summary reports the whole site, but CN and polyhedron
  findings, and distances to porphyrin N and cluster S, are left out, because
  those depend on the cofactor's own geometry, which the approved scope
  excludes. Rejected: judging the whole cofactor site as MetalCoord does
  (findings about porphyrin or cluster atoms would be out of scope).
- **Distances are looked up per donor element, not per residue.** COD rows
  carry the ligand element only, so Zn-N(His) shares statistics with every
  Zn-N. The lookup tries (metal, class, element) first. Rejected:
  reproducing MetalCoord's whole-site COD matching (it needs the full
  `classes.csv`, 132 MB, at run time).
- **Disulfide and covalent modification of a donor default to ERROR;
  protonation and implausible donors to WARNING; each donor-side geometry
  finding to INFO until its limit is sourced.** A Cys in a disulfide or a
  donor bonded to another molecule cannot coordinate. A hydrogen on a donor
  usually comes from a protonation tool, and an implausible donor usually
  means a misplaced metal or a mislabeled water; both are worth a WARNING but
  not proof of an error. The geometry limits have no confirmed published
  source yet, and each has its own severity option so one can be raised when
  its source is confirmed. Every severity is an option, as approved. Bonds
  to metals and the peptide bond of a backbone N donor never count as
  modifications. Rejected: WARNING for every residue finding (a
  disulfide-bonded ligand is not a matter of degree); WARNING for unsourced
  geometry limits (findings without a published basis would change
  statuses); one shared geometry severity (it cannot express a mix of
  sourced and unsourced limits).
- **Hydroxyl protonation is not checked.** Ser, Thr and Tyr often coordinate
  while donating their hydrogen. Rejected: checking them (false findings on
  correct Mg sites such as Ras).
- **The golden tests remove the two new nodes before comparing.** The
  oehealth 0.4.0 baseline records oehealth's output and must not change.
  Rejected: re-recording the baseline (it would no longer be oehealth's
  output); keeping the checks out of the default report (see the
  two-assessment decision).
- **Carbon ligands stay in the ligand set but are not counted.** (2026-12-17,
  after the MetalCoord fixtures showed it.) MetalCoord's finder lists a
  bidentate Glu's CD as a ligand, so calmodulin's Ca sites would read CN 8 and
  9. The finder keeps MetalCoord's ligand set for parity, and carbon atoms are
  left out of the coordination number, polyhedron fit, distance checks and motif
  signature, and are not residue donors. Rejected: counting them as MetalCoord
  does (a false overcoordination warning on calmodulin); dropping them in the
  finder (the ligand lists would stop matching MetalCoord).
- **Distance z-scores use a standard-deviation floor of 0.05 Å.** (2026-12-17.)
  Nine MetalCoord modes have standard deviations below 0.01 Å, which would flag
  deviations of a few hundredths of an Ångström. `min_distance_std_dev = 0.05`
  is an option of `MetalCoordinationOptions`. Rejected: skipping narrow modes;
  using them unchanged.
- **The axial Met of a type 1 Cu site is not distance-checked.** (2026-12-17,
  after the fixture hand-check.) Plastocyanin's Cu–SD(Met92) is 2.82 Å, 5.3
  sigma from the 2.35 Å Cu–S mode, yet the long axial bond is real and typical
  of type 1 copper. At a site classified "type 1 (blue) Cu", Met SD ligands are
  left out of `metal_ligand_distance`; Cys S distances are still judged.
  Rejected: keeping the warning (it fires on every well-refined blue copper
  site); skipping Met SD distances at every metal (it hides real errors
  elsewhere).
- **A far second carboxylate oxygen does not coordinate.** (2026-12-17, after
  the fixture hand-check.) Calmodulin's Asp131 OD2 is 3.60 Å from Ca 152, just
  inside the 1.5 × cutoff, and MetalCoord lists it, but Asp131 binds through
  OD1 only. When both carboxylate oxygens of one residue are ligands, the
  farther one is dropped when its distance is longer than the mean of the
  nearest (metal, no class, O) distance mode by more than `max_distance_z`
  standard deviations (with the `min_distance_std_dev` floor); with no such
  mode nothing is dropped. A dropped oxygen is left out of the coordination
  number, the polyhedron fit, the distance checks, the motif denticity and the
  residue donors, and stays a CONTEXT atom. 1CLL Ca 152 reads CN 7. Rejected:
  keeping MetalCoord's CN 8 and a distance warning on a correct site; a
  tighter finder cutoff (it would drop real long bonds such as the Cu–Met
  above and break ligand parity with MetalCoord).
