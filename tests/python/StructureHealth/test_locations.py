"""Tests for finding locations, the finding index and annotation on protein checks.

The data model, FindingIndex and annotate_molecule are vallis-chem's, and
vallis-chem's tests/python/MolHealth/test_locations.py checks their rules on
hand-built results. The cases here check the values the protein checks and
the protein health suite give on crambin.
"""

import gc

import pytest

from vallis.bio import StructureHealth, _build_info
from vallis.chem import MolHealth

# Generic data written by the extension is visible to openeye.oechem only when both
# use the same OpenEye libraries, as wheels do; a static development build keeps its
# own tag table.
SHARED_RUNTIME = getattr(_build_info, "OPENEYE_LIBRARY_TYPE", "STATIC") == "SHARED"


def atom_named(mol, residue_number, name):
    """Return the atom of a residue with a trimmed name."""
    from openeye import oechem

    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


class TestDataModel:
    """Kinds, roles, points and missing names as the protein checks fill them."""

    def test_partner_and_kind_survive_collection(self, crambin):
        findings = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).findings
        gc.collect()
        first = findings[0]
        assert [atom.role for atom in first.atoms] == [
            MolHealth.AtomRole_SUBJECT,
            MolHealth.AtomRole_PARTNER,
        ]
        assert (first.atoms[1].residue_name, first.atoms[1].atom_name) == ("CYS", "O")

    def test_missing_atom_names_and_points(self, crambin):
        from openeye import oechem

        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        finding = StructureHealth.MissingAtomAssessment().Run(crambin).findings[0]
        assert finding.kind == MolHealth.FindingKind_RESIDUE
        assert finding.missing_atom_names == ("CZ", "NH1", "NH2")
        assert finding.atoms[0].role == MolHealth.AtomRole_CONTEXT

        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = oechem.OEFloatArray(3)
        beta = oechem.OEFloatArray(3)
        cb = atom_named(crambin, 45, "CB")
        crambin.GetCoords(atom_named(crambin, 45, "CA"), alpha)
        crambin.GetCoords(cb, beta)
        length = sum((beta[k] - alpha[k]) ** 2 for k in range(3)) ** 0.5
        moved = [beta[k] + 0.3 * (beta[k] - alpha[k]) / length for k in range(3)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        found = StructureHealth.CbetaDeviationAssessment().Run(crambin).findings
        assert len(found) == 1
        assert [point.name for point in found[0].points] == ["ideal_cb"]

    def test_json_has_the_new_fields(self, crambin):
        data = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(crambin).to_dict()
        finding = data["findings"][0]
        assert [atom["role"] for atom in finding["atoms"]] == ["subject", "partner"]


class TestFindingIndex:
    """FindingIndex looks protein findings up by atom and residue."""

    def test_located_values_are_owning_copies(self, crambin):
        result = StructureHealth.BuriedUnsatisfiedHBondAssessment().Run(crambin)
        finding = MolHealth.FindingIndex(result).Findings()[0].finding
        atom = MolHealth.FindingIndex(result).AtomSeverities()[0].atom
        gc.collect()
        assert len(finding.atoms) == 2
        assert (atom.residue_number, atom.atom_name) == (6, "N")

    def test_lookup_on_crambin(self, crambin):
        index = MolHealth.FindingIndex(StructureHealth.make_protein_health_suite().Run(crambin))
        gc.collect()
        findings = index.Findings()
        assert len(findings) == 10
        assert findings[0].assessment == "bond_lengths"
        partner = atom_named(crambin, 4, "O").GetIdx()
        assert [located.finding.atoms[0].residue_number for located in index.ForAtom(partner)] == [
            6,
            45,
        ]
        assert len(index.ForResidue("A", 45)) == 2
        assert all(entry.severity == MolHealth.Severity_WARNING for entry in index.AtomSeverities())
        assert [entry.residue_number for entry in index.ResidueSeverities()] == [
            6, 8, 10, 23, 29, 37, 39, 44, 45,
        ]  # fmt: skip


class TestAnnotateMolecule:
    """annotate_molecule writes the protein suite's severities onto crambin."""

    def test_bfactors(self, crambin):
        from openeye import oechem

        result = StructureHealth.make_protein_health_suite().Run(crambin)
        MolHealth.annotate_molecule(crambin, result)
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "N")).GetBFactor() == 2.0
        assert oechem.OEAtomGetResidue(atom_named(crambin, 4, "O")).GetBFactor() == 0.0

    def test_by_residue_option(self, crambin):
        from openeye import oechem

        options = MolHealth.AnnotationOptions()
        options.by_residue = True
        result = StructureHealth.make_protein_health_suite().Run(crambin)
        MolHealth.annotate_molecule(crambin, result, options)
        assert oechem.OEAtomGetResidue(atom_named(crambin, 45, "C")).GetBFactor() == 2.0

    @pytest.mark.skipif(not SHARED_RUNTIME, reason="needs the shared OpenEye libraries")
    def test_tags(self, crambin):
        result = StructureHealth.make_protein_health_suite().Run(crambin)
        MolHealth.annotate_molecule(crambin, result)
        atom = atom_named(crambin, 45, "N")
        assert atom.GetIntData("oehealth_severity") == 2
        assert atom.GetStringData("oehealth_codes") == (
            "bond_angle_outlier,buried_highly_unsatisfied"
        )
