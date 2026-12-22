"""Tests for the protein health assessments and suite in the Python bindings.

AtomIntegrityAssessment is vallis-chem's; its own cases live in vallis-chem's
tests/python/health/test_atom_integrity.py, and here it appears only as a
child of the protein health suite.
"""

import gc
from pathlib import Path

import pytest

from vallis.bio import health
from vallis.chem import health as chem_health

HEALTH_ASSESSMENTS = [
    (health.MissingAtomAssessment, "missing_atoms"),
    (health.ChainBreakAssessment, "chain_breaks"),
    (health.PeptideOmegaAssessment, "peptide_omega"),
    (health.CaChiralityAssessment, "ca_chirality"),
    (health.CbetaDeviationAssessment, "cbeta_deviation"),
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
        result = factory().run(crambin)
        assert result.assessment == name
        assert result.status == chem_health.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.run(crambin).metrics}

        assert metrics(health.MissingAtomAssessment())["n_residues_checked"] == 46
        assert metrics(health.ChainBreakAssessment())["n_links_checked"] == 45
        assert metrics(health.PeptideOmegaAssessment())["n_peptides"] == 45
        assert metrics(health.CaChiralityAssessment())["n_assessed"] == 42
        assert metrics(health.CbetaDeviationAssessment())["n_assessed"] == 42


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (health.MissingAtomAssessment, health.MissingAtomOptions),
            (health.ChainBreakAssessment, health.ChainBreakOptions),
        ],
    )
    def test_finding_severity(self, factory, options_type):
        assert factory().get_options().finding_severity == chem_health.Severity_WARNING
        options = options_type()
        options.finding_severity = chem_health.Severity_INFO
        assessment = factory(options)
        returned = assessment.get_options()
        gc.collect()
        assert returned.this.own()
        assert returned.finding_severity == chem_health.Severity_INFO
        returned.finding_severity = chem_health.Severity_ERROR
        assert assessment.get_options().finding_severity == chem_health.Severity_INFO

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (health.MissingAtomAssessment, health.MissingAtomOptions),
            (health.ChainBreakAssessment, health.ChainBreakOptions),
        ],
    )
    def test_invalid_severity_raises_value_error(self, factory, options_type):
        options = options_type()
        options.finding_severity = 7
        with pytest.raises(ValueError):
            factory(options)

    def test_cbeta_deviation_options(self):
        assessment = health.CbetaDeviationAssessment()
        options = assessment.get_options()
        assert options.this.own()
        assert options.warning_deviation == pytest.approx(0.25)
        options.warning_deviation = 0.3
        assert assessment.get_options().warning_deviation == pytest.approx(0.25)
        assert health.CbetaDeviationAssessment(options).get_options().warning_deviation == (
            pytest.approx(0.3)
        )
        options.warning_deviation = 0.0
        with pytest.raises(ValueError):
            health.CbetaDeviationAssessment(options)


class TestBuriedUnsatisfiedHBonds:
    """The buried hydrogen-bond check runs from Python and keeps its options by value."""

    def test_run_on_crambin(self, crambin):
        result = health.BuriedUnsatisfiedHBondAssessment().run(crambin)
        assert result.assessment == "buried_unsatisfied_hbonds"
        # Crambin's file has no waters: five buried backbone atoms find no partner.
        assert result.status == chem_health.Status_WARN
        metrics = {m.name: m.value for m in result.metrics}
        assert metrics == {
            "n_polar_atoms": 114,
            "n_buried": 49,
            "n_unsatisfied": 5,
            "n_highly_unsatisfied": 5,
        }
        assert {finding.code for finding in result.findings} == {"buried_highly_unsatisfied"}

    def test_options(self):
        assessment = health.BuriedUnsatisfiedHBondAssessment()
        options = assessment.get_options()
        assert options.this.own()
        assert options.max_buried_sasa == pytest.approx(1.0)
        assert options.relaxed_max_hydrogen_acceptor_distance == pytest.approx(3.0)
        assert options.highly_unsatisfied_severity == chem_health.Severity_WARNING
        assert options.unsatisfied_severity == chem_health.Severity_INFO
        options.max_buried_sasa = 0.0
        assert assessment.get_options().max_buried_sasa == pytest.approx(1.0)
        copied = health.BuriedUnsatisfiedHBondAssessment(options).get_options()
        assert copied.max_buried_sasa == pytest.approx(0.0)

    def test_invalid_options_raise_value_error(self):
        options = health.BuriedUnsatisfiedHBondOptions()
        options.relaxed_min_hbond_angle = 120.0
        with pytest.raises(ValueError):
            health.BuriedUnsatisfiedHBondAssessment(options)
        options = health.BuriedUnsatisfiedHBondOptions()
        options.highly_unsatisfied_severity = chem_health.Severity_INFO
        options.unsatisfied_severity = chem_health.Severity_WARNING
        with pytest.raises(ValueError):
            health.BuriedUnsatisfiedHBondAssessment(options)


class TestMetalChecks:
    """The two metal checks run from Python and keep their options by value."""

    def test_metal_checks_on_myoglobin(self, myoglobin):
        result = health.MetalCoordinationAssessment().run(myoglobin)
        assert result.assessment == "metal_coordination"
        assert [f.code for f in result.findings].count("metal_site") == 1
        residues = health.MetalLigandResidueAssessment().run(myoglobin)
        assert residues.assessment == "metal_ligand_residues"
        assert "metal_ligand_modified" not in [f.code for f in residues.findings]

    def test_metal_options_round_trip_and_validate(self):
        options = health.MetalCoordinationOptions()
        options.max_procrustes_distance = 0.25
        assessment = health.MetalCoordinationAssessment(options)
        assert assessment.get_options().max_procrustes_distance == 0.25
        bad = health.MetalLigandResidueOptions()
        bad.cys_min_angle = 130.0
        with pytest.raises(ValueError):
            health.MetalLigandResidueAssessment(bad)


class TestProteinHealthSuite:
    """protein_health_suite nests protein_geometry and the nine checks."""

    def test_children(self):
        suite = health.protein_health_suite()
        assert suite.get_name() == "protein_health"
        assert [child.get_name() for child in suite.get_children()] == SUITE_CHILDREN

    @pytest.mark.parametrize("severity", [chem_health.Severity_WARNING, chem_health.Severity_INFO])
    def test_run_on_crambin(self, crambin, severity):
        result = health.protein_health_suite(severity).run(crambin)
        assert [child.assessment for child in result.children] == SUITE_CHILDREN
        assert all(child.status == chem_health.Status_PASS for child in result.children[1:7])
        assert result.children[7].status == chem_health.Status_WARN
        assert result.children[8].status == chem_health.Status_NOT_APPLICABLE
        assert result.children[9].status == chem_health.Status_NOT_APPLICABLE
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 10
        assert len(data["children"][0]["children"]) == 5

    def test_info_severity_reaches_missing_atoms(self):
        mol = crambin_without(1, "OG1")
        result = health.protein_health_suite(chem_health.Severity_INFO).run(mol)
        (missing,) = (child for child in result.children if child.assessment == "missing_atoms")
        assert missing.status == chem_health.Status_PASS
        assert [finding.severity for finding in missing.findings] == [chem_health.Severity_INFO]
