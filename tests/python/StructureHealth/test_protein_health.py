"""Tests for the protein health assessments and suite in the Python bindings."""

import gc
from pathlib import Path

import pytest

import oehealth

HEALTH_ASSESSMENTS = [
    (oehealth.MissingAtomAssessment, "missing_atoms"),
    (oehealth.AtomIntegrityAssessment, "atom_integrity"),
    (oehealth.ChainBreakAssessment, "chain_breaks"),
    (oehealth.PeptideOmegaAssessment, "peptide_omega"),
    (oehealth.CaChiralityAssessment, "ca_chirality"),
    (oehealth.CbetaDeviationAssessment, "cbeta_deviation"),
]

SUITE_CHILDREN = [
    "protein_geometry",
    *(name for _, name in HEALTH_ASSESSMENTS),
    "buried_unsatisfied_hbonds",
]

CRAMBIN_PDB = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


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
        assert result.status == oehealth.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.Run(crambin).metrics}

        assert metrics(oehealth.MissingAtomAssessment())["n_residues_checked"] == 46
        assert metrics(oehealth.AtomIntegrityAssessment())["n_atoms_checked"] == 327
        assert metrics(oehealth.ChainBreakAssessment())["n_links_checked"] == 45
        assert metrics(oehealth.PeptideOmegaAssessment())["n_peptides"] == 45
        assert metrics(oehealth.CaChiralityAssessment())["n_assessed"] == 42
        assert metrics(oehealth.CbetaDeviationAssessment())["n_assessed"] == 42


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_finding_severity(self, factory, options_type):
        assert factory().GetOptions().finding_severity == oehealth.Severity_WARNING
        options = options_type()
        options.finding_severity = oehealth.Severity_INFO
        assessment = factory(options)
        returned = assessment.GetOptions()
        gc.collect()
        assert returned.this.own()
        assert returned.finding_severity == oehealth.Severity_INFO
        returned.finding_severity = oehealth.Severity_ERROR
        assert assessment.GetOptions().finding_severity == oehealth.Severity_INFO

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_invalid_severity_raises_value_error(self, factory, options_type):
        options = options_type()
        options.finding_severity = 7
        with pytest.raises(ValueError):
            factory(options)

    def test_cbeta_deviation_options(self):
        assessment = oehealth.CbetaDeviationAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_deviation == pytest.approx(0.25)
        options.warning_deviation = 0.3
        assert assessment.GetOptions().warning_deviation == pytest.approx(0.25)
        assert oehealth.CbetaDeviationAssessment(options).GetOptions().warning_deviation == (
            pytest.approx(0.3)
        )
        options.warning_deviation = 0.0
        with pytest.raises(ValueError):
            oehealth.CbetaDeviationAssessment(options)

    def test_atom_integrity_options(self):
        assessment = oehealth.AtomIntegrityAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.coincident_distance == pytest.approx(0.5)
        options.coincident_distance = 0.3
        assert assessment.GetOptions().coincident_distance == pytest.approx(0.5)
        assert oehealth.AtomIntegrityAssessment(options).GetOptions().coincident_distance == (
            pytest.approx(0.3)
        )
        options.coincident_distance = 0.0
        with pytest.raises(ValueError):
            oehealth.AtomIntegrityAssessment(options)


class TestBuriedUnsatisfiedHBonds:
    """The buried hydrogen-bond check runs from Python and keeps its options by value."""

    def test_run_on_crambin(self, crambin):
        result = oehealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        assert result.assessment == "buried_unsatisfied_hbonds"
        # Crambin's file has no waters: five buried backbone atoms find no partner.
        assert result.status == oehealth.Status_WARN
        metrics = {m.name: m.value for m in result.metrics}
        assert metrics == {
            "n_polar_atoms": 114,
            "n_buried": 49,
            "n_unsatisfied": 5,
            "n_highly_unsatisfied": 5,
        }
        assert {finding.code for finding in result.findings} == {"buried_highly_unsatisfied"}

    def test_options(self):
        assessment = oehealth.BuriedUnsatisfiedHBondAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.max_buried_sasa == pytest.approx(1.0)
        assert options.relaxed_max_hydrogen_acceptor_distance == pytest.approx(3.0)
        assert options.highly_unsatisfied_severity == oehealth.Severity_WARNING
        assert options.unsatisfied_severity == oehealth.Severity_INFO
        options.max_buried_sasa = 0.0
        assert assessment.GetOptions().max_buried_sasa == pytest.approx(1.0)
        assert oehealth.BuriedUnsatisfiedHBondAssessment(options).GetOptions().max_buried_sasa == (
            pytest.approx(0.0)
        )

    def test_invalid_options_raise_value_error(self):
        options = oehealth.BuriedUnsatisfiedHBondOptions()
        options.relaxed_min_hbond_angle = 120.0
        with pytest.raises(ValueError):
            oehealth.BuriedUnsatisfiedHBondAssessment(options)
        options = oehealth.BuriedUnsatisfiedHBondOptions()
        options.highly_unsatisfied_severity = oehealth.Severity_INFO
        options.unsatisfied_severity = oehealth.Severity_WARNING
        with pytest.raises(ValueError):
            oehealth.BuriedUnsatisfiedHBondAssessment(options)


class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the seven checks."""

    def test_children(self):
        suite = oehealth.make_protein_health_suite()
        assert suite.GetName() == "protein_health"
        assert [child.GetName() for child in suite.GetChildren()] == SUITE_CHILDREN

    @pytest.mark.parametrize("severity", [oehealth.Severity_WARNING, oehealth.Severity_INFO])
    def test_run_on_crambin(self, crambin, severity):
        result = oehealth.make_protein_health_suite(severity).Run(crambin)
        assert [child.assessment for child in result.children] == SUITE_CHILDREN
        assert all(child.status == oehealth.Status_PASS for child in result.children[1:-1])
        assert result.children[-1].status == oehealth.Status_WARN
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 8
        assert len(data["children"][0]["children"]) == 5

    def test_info_severity_reaches_missing_atoms(self):
        mol = crambin_without(1, "OG1")
        result = oehealth.make_protein_health_suite(oehealth.Severity_INFO).Run(mol)
        (missing,) = (child for child in result.children if child.assessment == "missing_atoms")
        assert missing.status == oehealth.Status_PASS
        assert [finding.severity for finding in missing.findings] == [oehealth.Severity_INFO]
