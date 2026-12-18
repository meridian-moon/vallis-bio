"""Tests for the protein health assessments and suite in the Python bindings.

AtomIntegrityAssessment is vallis-chem's; its own cases live in vallis-chem's
tests/python/MolHealth/test_atom_integrity.py, and here it appears only as a
child of the protein health suite.
"""

import gc
from pathlib import Path

import pytest

from vallis.bio import StructureHealth
from vallis.chem import MolHealth

HEALTH_ASSESSMENTS = [
    (StructureHealth.MissingAtomAssessment, "missing_atoms"),
    (StructureHealth.ChainBreakAssessment, "chain_breaks"),
    (StructureHealth.PeptideOmegaAssessment, "peptide_omega"),
    (StructureHealth.CaChiralityAssessment, "ca_chirality"),
    (StructureHealth.CbetaDeviationAssessment, "cbeta_deviation"),
]

SUITE_CHILDREN = [
    "protein_geometry",
    "missing_atoms",
    "atom_integrity",
    "chain_breaks",
    "peptide_omega",
    "ca_chirality",
    "cbeta_deviation",
    "buried_unsatisfied_hbonds",
    "metal_coordination",
    "metal_ligand_residues",
]

CRAMBIN_PDB = Path(__file__).resolve().parents[2] / "data" / "1crn.pdb"


def crambin_without(residue_number, atom_name):
    """Read crambin from its PDB text with one atom line left out.

    :param residue_number: Residue number of the atom to leave out.
    :param atom_name: Trimmed name of the atom to leave out.
    :returns: The molecule, as a structure deposited without that atom reads.
    """
    from openeye import oechem

    kept = [
        line
        for line in CRAMBIN_PDB.read_text().splitlines(keepends=True)
        if not (
            line.startswith("ATOM  ")
            and int(line[22:26]) == residue_number
            and line[12:16].strip() == atom_name
        )
    ]
    stream = oechem.oemolistream()
    stream.SetFormat(oechem.OEFormat_PDB)
    assert stream.openstring("".join(kept))
    mol = oechem.OEGraphMol()
    assert oechem.OEReadMolecule(stream, mol)
    return mol


class TestHealthAssessments:
    """Each health assessment runs on crambin and passes."""

    @pytest.mark.parametrize(("factory", "name"), HEALTH_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().Run(crambin)
        assert result.assessment == name
        assert result.status == MolHealth.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.Run(crambin).metrics}

        assert metrics(StructureHealth.MissingAtomAssessment())["n_residues_checked"] == 46
        assert metrics(StructureHealth.ChainBreakAssessment())["n_links_checked"] == 45
        assert metrics(StructureHealth.PeptideOmegaAssessment())["n_peptides"] == 45
        assert metrics(StructureHealth.CaChiralityAssessment())["n_assessed"] == 42
        assert metrics(StructureHealth.CbetaDeviationAssessment())["n_assessed"] == 42


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (StructureHealth.MissingAtomAssessment, StructureHealth.MissingAtomOptions),
            (StructureHealth.ChainBreakAssessment, StructureHealth.ChainBreakOptions),
        ],
    )
    def test_finding_severity(self, factory, options_type):
        assert factory().GetOptions().finding_severity == MolHealth.Severity_WARNING
        options = options_type()
        options.finding_severity = MolHealth.Severity_INFO
        assessment = factory(options)
        returned = assessment.GetOptions()
        gc.collect()
        assert returned.this.own()
        assert returned.finding_severity == MolHealth.Severity_INFO
        returned.finding_severity = MolHealth.Severity_ERROR
        assert assessment.GetOptions().finding_severity == MolHealth.Severity_INFO

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (StructureHealth.MissingAtomAssessment, StructureHealth.MissingAtomOptions),
            (StructureHealth.ChainBreakAssessment, StructureHealth.ChainBreakOptions),
        ],
    )
    def test_invalid_severity_raises_value_error(self, factory, options_type):
        options = options_type()
        options.finding_severity = 7
        with pytest.raises(ValueError):
            factory(options)

    def test_cbeta_deviation_options(self):
        assessment = StructureHealth.CbetaDeviationAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_deviation == pytest.approx(0.25)
        options.warning_deviation = 0.3
        assert assessment.GetOptions().warning_deviation == pytest.approx(0.25)
        assert StructureHealth.CbetaDeviationAssessment(options).GetOptions().warning_deviation == (
            pytest.approx(0.3)
        )
        options.warning_deviation = 0.0
        with pytest.raises(ValueError):
            StructureHealth.CbetaDeviationAssessment(options)


class TestBuriedUnsatisfiedHBonds:
    """The buried hydrogen-bond check runs from Python and keeps its options by value."""

    def test_run_on_crambin(self, crambin):
        result = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        assert result.assessment == "buried_unsatisfied_hbonds"
        # Crambin's file has no waters: five buried backbone atoms find no partner.
        assert result.status == MolHealth.Status_WARN
        metrics = {m.name: m.value for m in result.metrics}
        assert metrics == {
            "n_polar_atoms": 114,
            "n_buried": 49,
            "n_unsatisfied": 5,
            "n_highly_unsatisfied": 5,
        }
        assert {finding.code for finding in result.findings} == {"buried_highly_unsatisfied"}

    def test_options(self):
        assessment = StructureHealth.BuriedUnsatisfiedHBondAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.max_buried_sasa == pytest.approx(1.0)
        assert options.relaxed_max_hydrogen_acceptor_distance == pytest.approx(3.0)
        assert options.highly_unsatisfied_severity == MolHealth.Severity_WARNING
        assert options.unsatisfied_severity == MolHealth.Severity_INFO
        options.max_buried_sasa = 0.0
        assert assessment.GetOptions().max_buried_sasa == pytest.approx(1.0)
        copied = StructureHealth.BuriedUnsatisfiedHBondAssessment(options).GetOptions()
        assert copied.max_buried_sasa == pytest.approx(0.0)

    def test_invalid_options_raise_value_error(self):
        options = StructureHealth.BuriedUnsatisfiedHBondOptions()
        options.relaxed_min_hbond_angle = 120.0
        with pytest.raises(ValueError):
            StructureHealth.BuriedUnsatisfiedHBondAssessment(options)
        options = StructureHealth.BuriedUnsatisfiedHBondOptions()
        options.highly_unsatisfied_severity = MolHealth.Severity_INFO
        options.unsatisfied_severity = MolHealth.Severity_WARNING
        with pytest.raises(ValueError):
            StructureHealth.BuriedUnsatisfiedHBondAssessment(options)


class TestMetalChecks:
    """The two metal checks run from Python and keep their options by value."""

    def test_metal_checks_on_myoglobin(self, myoglobin):
        result = StructureHealth.MetalCoordinationAssessment().Run(myoglobin)
        assert result.assessment == "metal_coordination"
        assert [f.code for f in result.findings].count("metal_site") == 1
        residues = StructureHealth.MetalLigandResidueAssessment().Run(myoglobin)
        assert residues.assessment == "metal_ligand_residues"
        assert "metal_ligand_modified" not in [f.code for f in residues.findings]

    def test_metal_options_round_trip_and_validate(self):
        options = StructureHealth.MetalCoordinationOptions()
        options.max_procrustes_distance = 0.25
        assessment = StructureHealth.MetalCoordinationAssessment(options)
        assert assessment.GetOptions().max_procrustes_distance == 0.25
        bad = StructureHealth.MetalLigandResidueOptions()
        bad.cys_min_angle = 130.0
        with pytest.raises(ValueError):
            StructureHealth.MetalLigandResidueAssessment(bad)


class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the nine checks."""

    def test_children(self):
        suite = StructureHealth.make_protein_health_suite()
        assert suite.GetName() == "protein_health"
        assert [child.GetName() for child in suite.GetChildren()] == SUITE_CHILDREN

    @pytest.mark.parametrize("severity", [MolHealth.Severity_WARNING, MolHealth.Severity_INFO])
    def test_run_on_crambin(self, crambin, severity):
        result = StructureHealth.make_protein_health_suite(severity).Run(crambin)
        assert [child.assessment for child in result.children] == SUITE_CHILDREN
        assert all(child.status == MolHealth.Status_PASS for child in result.children[1:7])
        assert result.children[7].status == MolHealth.Status_WARN
        assert result.children[8].status == MolHealth.Status_NOT_APPLICABLE
        assert result.children[9].status == MolHealth.Status_NOT_APPLICABLE
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 10
        assert len(data["children"][0]["children"]) == 5

    def test_info_severity_reaches_missing_atoms(self):
        mol = crambin_without(1, "OG1")
        result = StructureHealth.make_protein_health_suite(MolHealth.Severity_INFO).Run(mol)
        (missing,) = (child for child in result.children if child.assessment == "missing_atoms")
        assert missing.status == MolHealth.Status_PASS
        assert [finding.severity for finding in missing.findings] == [MolHealth.Severity_INFO]
