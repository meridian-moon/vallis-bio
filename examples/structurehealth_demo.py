import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # StructureHealth and MolHealth

    vallis-bio's StructureHealth and vallis-chem's MolHealth check whether a
    3D molecular structure is chemically and geometrically sound. Assessments run in C++ on OpenEye molecules passed
    straight from Python, and each returns a **status**, summary **metrics**,
    and **findings** that name the atoms involved.

    | Assessment | Checks | Applies to |
    |---|---|---|
    | `BondLengthAssessment` | Bond lengths against Engh & Huber (2001) | Standard amino acids |
    | `BondAngleAssessment` | Bond angles against Engh & Huber (2001) | Standard amino acids |
    | `RamachandranAssessment` | Backbone phi/psi classification | Standard amino acids |
    | `ClashAssessment` | Non-bonded atom overlaps | Any molecule |
    | `ValenceAssessment` | Valence for each element and formal charge | Any molecule |
    | `MissingAtomAssessment` | Heavy atoms missing from residues | Standard amino acids |
    | `AtomIntegrityAssessment` | Coincident atoms, repeated names, non-finite coordinates | Any molecule |
    | `ChainBreakAssessment` | Consecutive residues whose C and N are not linked | Standard amino acids |
    | `PeptideOmegaAssessment` | Cis and twisted peptides | Standard amino acids |
    | `CaChiralityAssessment` | CA atoms with inverted (D) chirality | Standard amino acids |
    | `CbetaDeviationAssessment` | CB atoms away from their ideal position | Standard amino acids |
    | `BuriedUnsatisfiedHBondAssessment` | Buried polar atoms with no hydrogen bond | Standard amino acids |
    | `MetalCoordinationAssessment` | Metal-site motif, coordination number, polyhedron and distances against MetalCoord | Metal ions, heme and Fe-S groups |
    | `MetalLigandResidueAssessment` | Metal-binding residues that cannot coordinate as modeled | Amino-acid donors of metal sites |
    | `LigandBondLengthAssessment` | Bond lengths against Allen et al. (1987) | Small molecules |
    | `LigandPlanarityAssessment` | Rings, double bonds, amide-like groups out of plane | Small molecules |

    Three built-in suites group them: `make_protein_geometry_suite()` (the
    first five), `make_protein_health_suite()` (protein geometry plus the
    nine structure checks), and `make_ligand_geometry_suite()` (the two
    ligand checks).

    Statuses rank `NOT_APPLICABLE < PASS < WARN < FAIL < ERROR`.

    Open with `marimo edit examples/structurehealth_demo.py` in an environment
    that has vallis-bio, vallis-chem, OpenEye Toolkits, and marimo installed.
    """)
    return


@app.cell
def _(mo):
    from openeye import oechem, oeomega

    from vallis.bio import StructureHealth
    from vallis.chem import MolHealth

    DATA_DIR = mo.notebook_dir().parent / "tests" / "data"

    STATUS = {
        MolHealth.Status_NOT_APPLICABLE: "NOT_APPLICABLE",
        MolHealth.Status_PASS: "PASS",
        MolHealth.Status_WARN: "WARN",
        MolHealth.Status_FAIL: "FAIL",
        MolHealth.Status_ERROR: "ERROR",
    }
    SEVERITY = {
        MolHealth.Severity_INFO: "INFO",
        MolHealth.Severity_WARNING: "WARNING",
        MolHealth.Severity_ERROR: "ERROR",
    }
    return DATA_DIR, MolHealth, SEVERITY, STATUS, StructureHealth, oechem, oeomega


@app.cell
def _(SEVERITY, STATUS, oechem, oeomega):
    def read_mol(path, altloc=False):
        """Read the first molecule of a file; altloc=True keeps every alternate location."""
        stream = oechem.oemolistream(str(path))
        if altloc:
            stream.SetFlavor(
                oechem.OEFormat_PDB,
                oechem.OEIFlavor_Generic_Default
                | oechem.OEIFlavor_PDB_Default
                | oechem.OEIFlavor_PDB_ALTLOC,
            )
        mol = oechem.OEGraphMol()
        oechem.OEReadMolecule(stream, mol)
        return mol

    def delete_atoms(mol, predicate):
        """Return a copy of mol without the atoms for which predicate(atom) is true."""
        trimmed = oechem.OEGraphMol(mol)
        for atom in list(trimmed.GetAtoms()):
            if predicate(atom):
                trimmed.DeleteAtom(atom)
        # Recount implicit hydrogens, or the valence check reports the atoms where deleted
        # ones were bonded. OEAssignImplicitHydrogens would give such an N three hydrogens.
        oechem.OEAssignMDLHydrogens(trimmed)
        return trimmed

    def from_smiles(smiles, title):
        """Build one 3D conformer with Omega."""
        mol = oechem.OEMol()
        oechem.OESmilesToMol(mol, smiles)
        mol.SetTitle(title)
        omega = oeomega.OEOmega()
        omega.SetMaxConfs(1)
        omega.SetStrictStereo(False)
        if not omega(mol):
            raise RuntimeError(f"Omega could not build a conformer for {title}")
        # SMILES carries no atom names; name atoms so findings can cite them.
        oechem.OETriposAtomNames(mol)
        return oechem.OEGraphMol(mol)

    def shift_atom(mol, residue_number, atom_name, dx):
        """Return a copy of mol with one atom moved dx angstroms along x."""
        moved = oechem.OEGraphMol(mol)
        for atom in moved.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == atom_name:
                x, y, z = moved.GetCoords(atom)
                moved.SetCoords(atom, (x + dx, y, z))
        return moved

    def centroid(mol):
        coords = list(mol.GetCoords().values())
        return [sum(c[i] for c in coords) / len(coords) for i in range(3)]

    def place_ligand(protein, ligand, offset):
        """Merge a ligand into a protein, centered offset angstroms from the protein's center."""
        placed = oechem.OEGraphMol(ligand)
        target, current = centroid(protein), centroid(placed)
        shift = [target[i] - current[i] for i in range(3)]
        shift[0] += offset
        oechem.OETranslate(placed, oechem.OEDoubleArray(shift))
        merged = oechem.OEGraphMol(protein)
        oechem.OEAddMols(merged, placed)
        return merged

    def summary(result):
        """One row per child of a suite result."""
        return [
            {
                "assessment": child.assessment,
                "status": STATUS[child.status],
                "metrics": ", ".join(f"{m.name}={m.value:.4g}" for m in child.metrics),
                "note": child.message,
            }
            for child in result.children
        ]

    def findings(result):
        """Flatten every finding in a result tree into rows."""
        rows = [
            {
                "assessment": result.assessment,
                "severity": SEVERITY[f.severity],
                "message": f.message,
                "deviation": round(f.deviation, 2),
            }
            for f in result.findings
        ]
        for child in result.children:
            rows += findings(child)
        return rows

    return (
        delete_atoms,
        findings,
        from_smiles,
        place_ligand,
        read_mol,
        shift_atom,
        summary,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 1. Quick start

    Read a structure with OEChem and run the built-in protein health suite.
    Its first child is the protein geometry suite (bond lengths, bond angles,
    clashes, valence, Ramachandran); the other nine check completeness, atom
    integrity, the backbone, buried polar atoms, and metal sites. Crambin (PDB 1CRN, 46
    residues) ships with the tests.
    """)
    return


@app.cell
def _(DATA_DIR, StructureHealth, read_mol):
    crambin = read_mol(DATA_DIR / "1crn.pdb")
    health_suite = StructureHealth.make_protein_health_suite()
    health_result = health_suite.Run(crambin)
    # The geometry suite on its own, for the sections that vary its settings.
    suite = StructureHealth.make_protein_geometry_suite()
    return crambin, health_result, health_suite, suite


@app.cell
def _(STATUS, health_result, mo, summary):
    mo.vstack(
        [
            mo.md(
                f"Overall status: **{STATUS[health_result.status]}** (the worst child status)"
            ),
            mo.ui.table(summary(health_result), selection=None),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 2. Macromolecules

    ### 2.1 Findings

    Each finding has a stable `code`, a `severity`, a readable `message`, and
    the atoms involved. Geometry findings also carry `observed`, `expected`,
    and `deviation` (a Z-score).
    """)
    return


@app.cell
def _(health_result):
    # protein_health -> protein_geometry -> bond_lengths
    outlier = health_result.children[0].children[0].findings[0]
    {
        "code": outlier.code,
        "message": outlier.message,
        "observed": outlier.observed,
        "expected": outlier.expected,
        "deviation": outlier.deviation,
        "atoms": [
            f"{a.chain_id} {a.residue_name} {a.residue_number} {a.atom_name}"
            for a in outlier.atoms
        ],
    }
    return


@app.cell
def _(findings, health_result, mo):
    mo.ui.table(findings(health_result), selection=None, label="Every finding for crambin")
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.2 Individual assessments

    Every assessment runs on its own, and describes itself. Suites nest:
    `protein_geometry` is both a suite and a child of `protein_health`.
    """)
    return


@app.cell
def _(health_suite, mo, suite):
    mo.ui.table(
        [
            {"suite": parent.GetName(), "name": a.GetName(), "description": a.GetDescription()}
            for parent in (health_suite, suite)
            for a in parent.GetChildren()
        ],
        selection=None,
    )
    return


@app.cell
def _(StructureHealth, crambin):
    ramachandran = StructureHealth.RamachandranAssessment().Run(crambin)
    {m.name: m.value for m in ramachandran.metrics}
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.3 Thresholds

    Assessments with thresholds take an options struct. Bond geometry warns at
    |Z| >= 4 and errors at |Z| >= 10 by default; lower the warning threshold
    to see more outliers.
    """)
    return


@app.cell
def _(mo):
    z_slider = mo.ui.slider(2.0, 6.0, step=0.5, value=4.0, label="warning |Z|", show_value=True)
    z_slider
    return (z_slider,)


@app.cell
def _(StructureHealth, crambin, findings, mo, z_slider):
    length_options = StructureHealth.BondLengthOptions()
    length_options.warning_z = z_slider.value
    angle_options = StructureHealth.BondAngleOptions()
    angle_options.warning_z = z_slider.value

    geometry_rows = findings(StructureHealth.BondLengthAssessment(length_options).Run(crambin)) + findings(
        StructureHealth.BondAngleAssessment(angle_options).Run(crambin)
    )
    mo.ui.table(
        geometry_rows,
        selection=None,
        label=f"{len(geometry_rows)} outliers at |Z| >= {z_slider.value}",
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.4 Clashes and hydrogens

    Molecules are assessed as given, so clash results depend on whether
    hydrogens are present. Add them yourself first. A polar hydrogen and an
    N or O acceptor at hydrogen-bond distance do not count as a clash.
    """)
    return


@app.cell
def _(MolHealth, crambin, mo, oechem):
    crambin_h = oechem.OEGraphMol(crambin)
    oechem.OEPlaceHydrogens(crambin_h)

    clash_check = MolHealth.ClashAssessment()
    mo.ui.table(
        [
            {
                "structure": label,
                **{m.name: round(m.value, 3) for m in clash_check.Run(mol).metrics},
            }
            for label, mol in [("as deposited", crambin), ("with hydrogens", crambin_h)]
        ],
        selection=None,
    )
    return (crambin_h,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.5 Catching a damaged structure

    Move a single backbone atom and the suite pinpoints it. Errors appear once
    the distortion passes |Z| = 10.
    """)
    return


@app.cell
def _(mo):
    shift_slider = mo.ui.slider(
        0.0, 1.0, step=0.1, value=0.6, label="move GLY 20 CA (angstroms)", show_value=True
    )
    shift_slider
    return (shift_slider,)


@app.cell
def _(STATUS, crambin, findings, mo, shift_atom, shift_slider, suite):
    damaged_result = suite.Run(shift_atom(crambin, 20, "CA", shift_slider.value))
    mo.vstack(
        [
            mo.md(f"Overall status: **{STATUS[damaged_result.status]}**"),
            mo.ui.table(findings(damaged_result), selection=None),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.6 Completeness and chain breaks

    Delete the guanidinium end of ARG 10 and every atom of residue 25, and
    `missing_atoms` and `chain_breaks` report the damage. Both are warnings by
    default, for screening a structure before docking or simulation. Pass
    `MolHealth.Severity_INFO` to `make_protein_health_suite` to list them
    without changing their status, for validating a model. The overall status
    stays `WARN` here either way because of crambin's geometry outliers and
    buried polar atoms (section 2.7).

    After deleting atoms in memory, recount implicit hydrogens with
    `oechem.OEAssignMDLHydrogens`; otherwise the valence check reports the
    atoms where the deleted ones were bonded. `delete_atoms` above does this.
    """)
    return


@app.cell
def _(crambin, delete_atoms, oechem):
    def is_damaged(atom):
        number = oechem.OEAtomGetResidue(atom).GetResidueNumber()
        return number == 25 or (number == 10 and atom.GetName().strip() in ("CZ", "NH1", "NH2"))

    damaged_crambin = delete_atoms(crambin, is_damaged)
    return (damaged_crambin,)


@app.cell
def _(MolHealth, mo):
    completeness_severity = mo.ui.dropdown(
        options={
            "WARNING (screening)": MolHealth.Severity_WARNING,
            "INFO (validation)": MolHealth.Severity_INFO,
        },
        value="WARNING (screening)",
        label="missing atoms and chain breaks as",
    )
    completeness_severity
    return (completeness_severity,)


@app.cell
def _(
    STATUS,
    StructureHealth,
    completeness_severity,
    damaged_crambin,
    findings,
    mo,
    summary,
):
    damaged_health = StructureHealth.make_protein_health_suite(completeness_severity.value).Run(
        damaged_crambin
    )
    mo.vstack(
        [
            mo.md(f"Overall status: **{STATUS[damaged_health.status]}**"),
            mo.ui.table(summary(damaged_health), selection=None),
            mo.ui.table(
                [
                    row
                    for row in findings(damaged_health)
                    if row["assessment"] in ("missing_atoms", "chain_breaks")
                ],
                selection=None,
                label="Completeness findings",
            ),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 2.7 Buried polar atoms without hydrogen bonds

    `buried_unsatisfied_hbonds` checks the nitrogen and oxygen atoms of
    standard residues that can donate or accept a hydrogen bond. An atom is
    buried when its solvent-accessible area is 1.0 A^2 or less (Shrake-Rupley,
    ProtOr radii, 1.4 A probe). A buried atom that makes no hydrogen bond
    under the HBPLUS criteria (McDonald & Thornton, 1994) is reported in one
    of two tiers:

    | Code | Severity | Meaning |
    |---|---|---|
    | `buried_highly_unsatisfied` | WARNING | No hydrogen bond, even under the relaxed criteria |
    | `buried_unsatisfied` | INFO | Only a weak bond, under the relaxed criteria |

    An acceptor within 2.8 A of a metal counts as satisfied. Each finding's
    `observed` is the atom's area, and its `nearest_partner_distance` detail
    is the distance to the nearest atom that could take the opposite role,
    whatever the geometry; the detail is omitted when no such atom is within
    3.9 A.
    """)
    return


@app.cell
def _(SEVERITY, StructureHealth, crambin, mo):
    buried = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
    mo.vstack(
        [
            mo.md(", ".join(f"`{m.name}` = {m.value:g}" for m in buried.metrics)),
            mo.ui.table(
                [
                    {
                        "code": f.code,
                        "severity": SEVERITY[f.severity],
                        "message": f.message,
                        "area (A^2)": round(f.observed, 2),
                        "nearest partner (A)": next(
                            (
                                round(d.value, 2)
                                for d in f.details
                                if d.name == "nearest_partner_distance"
                            ),
                            None,
                        ),
                    }
                    for f in buried.findings
                ],
                selection=None,
            ),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    #### Waters and alternate locations

    Crambin's file has no waters, which is why five backbone atoms are left
    without a partner. Waters in the file count as hydrogen-bond partners but
    are left out of the burial calculation, so removing them can only add
    findings. Myoglobin (PDB 1A6M, 1.0 A resolution) shows the effect.

    OEChem's default PDB reader keeps one alternate location per atom. Read
    with the `OEIFlavor_PDB_ALTLOC` flavor (`read_mol(path, altloc=True)`
    above) to keep them all; each atom is then assessed in every conformer
    it belongs to, and counts as buried only when it is buried in all of them.
    """)
    return


@app.cell
def _(DATA_DIR, STATUS, StructureHealth, delete_atoms, mo, oechem, read_mol):
    myoglobin = read_mol(DATA_DIR / "1A6M.pdb")
    myoglobin_dry = delete_atoms(
        myoglobin, lambda atom: oechem.OEGetResidueIndex(atom) == oechem.OEResidueIndex_HOH
    )
    myoglobin_altloc = read_mol(DATA_DIR / "1A6M.pdb", altloc=True)

    def buried_counts(label, mol):
        report = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(mol)
        return {
            "structure": label,
            "status": STATUS[report.status],
            **{m.name: int(m.value) for m in report.metrics},
        }

    mo.ui.table(
        [
            buried_counts("with waters", myoglobin),
            buried_counts("waters removed", myoglobin_dry),
            buried_counts("with waters, every alternate location", myoglobin_altloc),
        ],
        selection=None,
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    #### Burial threshold

    `BuriedUnsatisfiedHBondOptions` holds the burial threshold, the probe
    radius, both sets of hydrogen-bond criteria, the metal distance, and the
    two tier severities. Invalid values raise `ValueError` when the
    assessment is built. Raise `max_buried_sasa` to include atoms that are
    nearly buried.
    """)
    return


@app.cell
def _(mo):
    sasa_slider = mo.ui.slider(
        0.0, 10.0, step=0.5, value=1.0, label="max_buried_sasa (A^2)", show_value=True
    )
    sasa_slider
    return (sasa_slider,)


@app.cell
def _(StructureHealth, crambin, findings, mo, sasa_slider):
    burial_options = StructureHealth.BuriedUnsatisfiedHBondOptions()
    burial_options.max_buried_sasa = sasa_slider.value
    loose = StructureHealth.BuriedUnsatisfiedHBondAssessment(burial_options).Run(crambin)
    mo.vstack(
        [
            mo.md(", ".join(f"`{m.name}` = {m.value:g}" for m in loose.metrics)),
            mo.ui.table(findings(loose), selection=None),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 3. Small molecules

    ### 3.1 What applies

    Clash and valence checks work on any 3D molecule. Residue-based checks
    report `NOT_APPLICABLE` with a reason instead of failing, so one suite can
    run on anything.
    """)
    return


@app.cell
def _(from_smiles, mo, suite, summary):
    aspirin = from_smiles("CC(=O)Oc1ccccc1C(=O)O", "aspirin")
    mo.ui.table(summary(suite.Run(aspirin)), selection=None)
    return (aspirin,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 3.2 Valence

    A wrong formal charge, the kind a faulty preparation step introduces,
    causes the valence check to fail.
    """)
    return


@app.cell
def _(MolHealth, STATUS, aspirin, findings, mo, oechem):
    bad_charge = oechem.OEGraphMol(aspirin)
    bad_charge.SetTitle("aspirin (bad charge)")
    carbonyl_oxygen = next(
        a
        for a in bad_charge.GetAtoms()
        if a.IsOxygen() and a.GetDegree() == 1 and a.GetTotalHCount() == 0
    )
    carbonyl_oxygen.SetFormalCharge(1)

    valence_result = MolHealth.ValenceAssessment().Run(bad_charge)
    mo.vstack(
        [
            mo.md(f"Status: **{STATUS[valence_result.status]}**"),
            mo.ui.table(findings(valence_result), selection=None),
        ]
    )
    return (bad_charge,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 3.3 Pose checks

    Merge a ligand into its protein to check a pose, for example from docking.
    The protein's own clashes are reported too, so keep the findings that
    touch a ligand atom; the ligand is appended, so its atom indices follow
    the protein's. Aspirin starts at crambin's center; slide it out until it
    no longer clashes.
    """)
    return


@app.cell
def _(mo):
    offset_slider = mo.ui.slider(
        0, 24, step=1, value=0, label="ligand offset (angstroms)", show_value=True
    )
    offset_slider
    return (offset_slider,)


@app.cell
def _(MolHealth, SEVERITY, aspirin, crambin_h, mo, offset_slider, place_ligand):
    pose = MolHealth.ClashAssessment().Run(place_ligand(crambin_h, aspirin, offset_slider.value))
    ligand_clashes = [
        f for f in pose.findings if any(a.atom_idx >= crambin_h.NumAtoms() for a in f.atoms)
    ]
    worst_overlap = max((f.deviation for f in ligand_clashes), default=0.0)
    mo.vstack(
        [
            mo.md(
                f"**{len(ligand_clashes)}** clashes involve the ligand, "
                f"worst overlap {worst_overlap:.2f} angstroms"
            ),
            mo.ui.table(
                [
                    {
                        "severity": SEVERITY[f.severity],
                        "message": f.message,
                        "overlap": round(f.deviation, 2),
                    }
                    for f in ligand_clashes
                ],
                selection=None,
            ),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 3.4 3D coordinates are required

    A molecule with atoms but no 3D coordinates raises `ValueError`.
    """)
    return


@app.cell
def _(MolHealth, oechem):
    ethanol_2d = oechem.OEGraphMol()
    oechem.OESmilesToMol(ethanol_2d, "CCO")

    def run_or_explain(assessment, mol):
        try:
            return assessment.Run(mol)
        except ValueError as exc:
            return f"ValueError: {exc}"

    run_or_explain(MolHealth.ValenceAssessment(), ethanol_2d)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 3.5 Ligand geometry

    `make_ligand_geometry_suite()` checks every small molecule in a
    structure: ligands, cofactors, glycans, and buffer molecules in a
    complex, or a molecule read from SDF.

    - `ligand_bond_lengths` compares each bond with the first matching row of
      the Allen et al. (1987) table of bond lengths from small-molecule
      crystal structures. It warns at |Z| >= 4 and errors at |Z| >= 10;
      bonds that no row describes are counted in `n_unmatched`.
    - `ligand_planarity` fits a plane to each aromatic ring, non-aromatic
      double bond, and amide-like group with the atoms bonded to it, and
      warns at 0.10 A and errors at 0.25 A from the plane.

    Imatinib (ligand STI, ideal coordinates from the PDB chemical component
    dictionary) ships with the tests. Move one of its pyridine carbons
    outward within the ring plane to stretch its bonds, or out of the plane
    to bend the ring.
    """)
    return


@app.cell
def _(DATA_DIR, oechem, read_mol):
    imatinib = read_mol(DATA_DIR / "STI_ideal.sdf")

    def unit(v):
        norm = sum(c * c for c in v) ** 0.5
        return [c / norm for c in v]

    def distort_ring_atom(mol, outward, out_of_plane):
        """Move atom 0, a pyridine carbon, outward in its ring plane and along the ring normal."""
        moved = oechem.OEGraphMol(mol)
        atom = moved.GetAtom(oechem.OEHasAtomIdx(0))
        here = moved.GetCoords(atom)
        a, b = (moved.GetCoords(n) for n in atom.GetAtoms() if n.IsInRing())
        u = [a[i] - here[i] for i in range(3)]
        v = [b[i] - here[i] for i in range(3)]
        radial = unit([-(u[i] + v[i]) for i in range(3)])
        normal = unit(
            [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        )
        moved.SetCoords(
            atom, [here[i] + outward * radial[i] + out_of_plane * normal[i] for i in range(3)]
        )
        return moved

    return distort_ring_atom, imatinib


@app.cell
def _(mo):
    outward_slider = mo.ui.slider(
        0.0, 0.5, step=0.05, value=0.25, label="outward in plane (A)", show_value=True
    )
    normal_slider = mo.ui.slider(
        0.0, 0.6, step=0.05, value=0.0, label="out of plane (A)", show_value=True
    )
    mo.hstack([outward_slider, normal_slider], justify="start")
    return normal_slider, outward_slider


@app.cell
def _(
    MolHealth,
    STATUS,
    distort_ring_atom,
    findings,
    imatinib,
    mo,
    normal_slider,
    outward_slider,
    summary,
):
    ligand_geometry = MolHealth.make_ligand_geometry_suite()
    distorted = ligand_geometry.Run(
        distort_ring_atom(imatinib, outward_slider.value, normal_slider.value)
    )
    mo.vstack(
        [
            mo.md(f"Overall status: **{STATUS[distorted.status]}**"),
            mo.ui.table(summary(distorted), selection=None),
            mo.ui.table(findings(distorted), selection=None),
        ]
    )
    return (ligand_geometry,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    Run on a complex, the suite finds the small molecules itself. PDB 1IEP
    has imatinib bound to both chains of the Abl kinase domain; its single
    chloride ions are skipped because a small molecule needs at least two
    heavy atoms that are not metals. The crystal poses pass but have a larger
    `rmsz` than the ideal coordinates.
    """)
    return


@app.cell
def _(DATA_DIR, ligand_geometry, mo, read_mol, summary):
    mo.ui.table(summary(ligand_geometry.Run(read_mol(DATA_DIR / "1IEP.pdb"))), selection=None)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 4. Suites and reports

    ### 4.1 Custom suites

    An `AssessmentSuite` is itself an assessment: it runs its children in
    order and takes the worst status. Suites nest, and a child that raises is
    recorded as `ERROR` while the rest still run.
    """)
    return


@app.cell
def _(MolHealth):
    strict_clashes = MolHealth.ClashOptions()
    strict_clashes.warning_overlap = 0.3

    ligand_suite = MolHealth.AssessmentSuite(
        "ligand_checks",
        "Clash and valence checks for ligands",
        [MolHealth.ClashAssessment(strict_clashes), MolHealth.ValenceAssessment()],
    )
    return (ligand_suite,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 4.2 Screening a set of molecules

    Results are plain data, so batch runs reduce to a table. Under the
    stricter 0.3 angstrom clash threshold, a mild methyl hydrogen to carbonyl
    oxygen contact in caffeine's conformer now warns.
    """)
    return


@app.cell
def _(STATUS, aspirin, bad_charge, from_smiles, ligand_suite, mo):
    library = [
        aspirin,
        bad_charge,
        from_smiles("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "caffeine"),
        from_smiles("CC(C)Cc1ccc(cc1)C(C)C(=O)O", "ibuprofen"),
    ]

    def screen(mol):
        report = ligand_suite.Run(mol)
        metrics = {m.name: m.value for child in report.children for m in child.metrics}
        return {
            "molecule": mol.GetTitle(),
            "status": STATUS[report.status],
            "n_clashes": metrics["n_clashes"],
            "n_invalid": metrics["n_invalid"],
        }

    mo.ui.table([screen(mol) for mol in library], selection=None)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### 4.3 JSON

    `result.to_dict()` and `MolHealth.to_json(result)` serialize the whole
    result tree, with the schema and library versions at the root. Pass
    `indent=-1` to `to_json` for compact output.
    """)
    return


@app.cell
def _(bad_charge, ligand_suite, mo):
    mo.json(ligand_suite.Run(bad_charge).to_dict())
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## 5. Findings in the structure

    Every finding records what it refers to (`finding.kind`: an atom, bond,
    angle, torsion, contact, link, group or residue) and why each atom is
    listed (`atom.role`: `SUBJECT` atoms are at fault, `CONTEXT` atoms locate
    the problem, a `PARTNER` is the other end of a missing interaction).
    `MolHealth.view` draws them with cnotebook; install it with
    `pip install "vallis-chem[view]"`.
    """)
    return


@app.cell
def _(crambin, health_result):
    from vallis.chem.MolHealth import view

    crambin_view = view.show_3d(crambin, health_result, name="crambin")
    crambin_view
    return (view,)


@app.cell
def _(DATA_DIR, StructureHealth, delete_atoms, oechem, read_mol, view):
    # Section 2.7's cell does not export its structures, so build the dry copy here.
    dry_myoglobin = delete_atoms(
        read_mol(DATA_DIR / "1A6M.pdb"),
        lambda atom: oechem.OEGetResidueIndex(atom) == oechem.OEResidueIndex_HOH,
    )
    myoglobin_view = view.show_3d(
        dry_myoglobin, StructureHealth.make_protein_health_suite().Run(dry_myoglobin), name="myoglobin"
    )
    myoglobin_view
    return


@app.cell
def _(DATA_DIR, StructureHealth, read_mol, view):
    altloc_myoglobin = read_mol(DATA_DIR / "1A6M.pdb", altloc=True)
    altloc_view = view.show_3d(
        altloc_myoglobin,
        StructureHealth.make_protein_health_suite().Run(altloc_myoglobin),
        name="myoglobin_altloc",
    )
    altloc_view
    return


@app.cell
def _(
    MolHealth,
    distort_ring_atom,
    imatinib,
    normal_slider,
    outward_slider,
    view,
):
    distorted_imatinib = distort_ring_atom(imatinib, outward_slider.value, normal_slider.value)
    view.depict_2d(distorted_imatinib, MolHealth.make_ligand_geometry_suite().Run(distorted_imatinib))
    return


@app.cell
def _(MolHealth, SEVERITY, health_result, mo):
    mo.ui.table(
        [
            {
                "residue": f"{r.chain_id} {r.residue_name} {r.residue_number}{r.insert_code}",
                "worst severity": SEVERITY[r.severity],
            }
            for r in MolHealth.FindingIndex(health_result).ResidueSeverities()
        ],
        selection=None,
        label="Worst severity per residue",
    )
    return


@app.cell
def _(MolHealth, crambin, health_result, mo, oechem):
    import tempfile
    from pathlib import Path

    annotated = oechem.OEGraphMol(crambin)
    options = MolHealth.AnnotationOptions()
    options.by_residue = True
    MolHealth.annotate_molecule(annotated, health_result, options)
    annotated_path = Path(tempfile.mkdtemp()) / "crambin_health.pdb"
    oechem.OEWriteMolecule(oechem.oemolostream(str(annotated_path)), annotated)
    mo.md(
        f"Wrote `{annotated_path}` with each atom's severity (0 to 3) in the B-factor "
        "column. In PyMOL: `spectrum b, blue_white_red, minimum=0, maximum=3`."
    )
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Cheat sheet

    ```python
    result = StructureHealth.make_protein_health_suite().Run(mol)    # mol: any 3D OEMolBase
    StructureHealth.make_protein_health_suite(MolHealth.Severity_INFO)  # completeness as information
    StructureHealth.make_protein_geometry_suite()                    # geometry checks only
    MolHealth.make_ligand_geometry_suite()                     # small molecules in mol
    result.status, result.metrics, result.findings, result.children
    finding.code, finding.severity, finding.message, finding.atoms, finding.details
    MolHealth.ClashAssessment(options).Run(mol)                # one assessment, custom thresholds
    StructureHealth.BuriedUnsatisfiedHBondAssessment(options)        # options validated, ValueError
    MolHealth.AssessmentSuite(name, description, [a, b, ...])  # your own suite
    result.to_dict(); MolHealth.to_json(result)                # serialize
    MolHealth.FindingIndex(result)                             # findings by atom, residue, severity
    MolHealth.annotate_molecule(copy, result, options)         # severity and codes as atom tags
    view.show_3d(mol, result)                                 # MolHealth.view, cnotebook 3D viewer
    view.depict_2d(mol, result, residue=None)                 # MolHealth.view, OEDepict highlighting
    ```

    Read a PDB file with every alternate location:

    ```python
    stream = oechem.oemolistream(path)
    stream.SetFlavor(
        oechem.OEFormat_PDB,
        oechem.OEIFlavor_Generic_Default | oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_ALTLOC,
    )
    ```
    """)
    return


if __name__ == "__main__":
    app.run()
