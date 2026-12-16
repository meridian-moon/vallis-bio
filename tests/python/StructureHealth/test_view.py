"""Tests for vallis.chem.MolHealth.view on protein findings.

The viewer is vallis-chem's, and vallis-chem's tests/python/MolHealth/test_view.py
checks its rules on hand-built and vallis-chem findings. The cases here draw
the findings of the protein checks and the protein health suite.
"""

import re

import pytest

pytest.importorskip("cnotebook")

from openeye import oechem

from vallis.bio import StructureHealth
from vallis.chem import MolHealth
from vallis.chem.MolHealth import view

INDEX = re.compile(r"index (\d+)")


def atom_named(mol, residue_number, name):
    for atom in mol.GetAtoms():
        residue = oechem.OEAtomGetResidue(atom)
        if residue.GetResidueNumber() == residue_number and atom.GetName().strip() == name:
            return atom
    raise LookupError(f"no atom {name} in residue {residue_number}")


def records(viewer, entry):
    """Map serial to (chain, residue number, residue name, atom name, altloc, x) for an entry."""
    data = next(mol for mol in viewer._molecules if mol.name == entry).data
    table = {}
    for line in data.splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            table[int(line[6:11])] = (
                line[21:22].strip(),
                int(line[22:26]),
                line[17:20].strip(),
                line[12:16].strip(),
                line[16:17].strip(),
                float(line[30:38]),
            )
    return table


def operations(viewer, op):
    return [operation for operation in viewer._operations if operation["op"] == op]


def serials(selection):
    return {int(number) for number in INDEX.findall(selection)}


class TestShow3d:
    """show_3d records selections that name the right atoms."""

    def test_colors_distances_and_zoom_on_crambin(self, crambin):
        result = StructureHealth.make_protein_health_suite().Run(crambin)
        viewer = view.show_3d(crambin, result)
        table = records(viewer, "CRAMBIN")
        # Four buried atoms have a partner; THR 39 N has none.
        distances = operations(viewer, "distance")
        assert len(distances) == 4
        pairs = {
            (table[serials(op["a"]).pop()][:4], table[serials(op["b"]).pop()][:4])
            for op in distances
        }
        assert (("A", 6, "SER", "N"), ("A", 4, "CYS", "O")) in pairs

    def test_residue_findings_are_labelled(self, crambin):
        for name in ("CZ", "NH1", "NH2"):
            crambin.DeleteAtom(atom_named(crambin, 10, name))
        oechem.OEAssignMDLHydrogens(crambin)
        result = StructureHealth.MissingAtomAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="damaged")
        labels = operations(viewer, "label")
        assert [label["template"] for label in labels] == ["ARG10 missing CZ, NH1, NH2"]
        anchor = serials(labels[0]["selection"]).pop()
        assert records(viewer, "damaged")[anchor][1:4] == (10, "ARG", "N")
        # The only atom is CONTEXT, so nothing is coloured.
        assert operations(viewer, "color") == []

    def test_points_entry(self, crambin):
        # Stretch ALA 45 CB 0.3 A along CA-CB, as the C++ test does.
        alpha = crambin.GetCoords(atom_named(crambin, 45, "CA"))
        cb = atom_named(crambin, 45, "CB")
        beta = crambin.GetCoords(cb)
        length = sum((b - a) ** 2 for a, b in zip(alpha, beta, strict=True)) ** 0.5
        moved = [b + 0.3 * (b - a) / length for a, b in zip(alpha, beta, strict=True)]
        crambin.SetCoords(cb, oechem.OEFloatArray(moved))
        result = StructureHealth.CbetaDeviationAssessment().Run(crambin)
        viewer = view.show_3d(crambin, result, name="cb")
        assert [mol.name for mol in viewer._molecules] == ["cb", "cb_points"]
        assert viewer._molecules[1].format == "sdf"
        assert viewer._molecules[1].num_atoms == 1

    def test_extended_chain_ids(self, crambin):
        # A PDB record keeps one character of an extended chain id: cnotebook
        # writes "AA" and "AB" as "A" and "B". Serials must still find every atom.
        for atom in crambin.GetAtoms():
            residue = oechem.OEAtomGetResidue(atom)
            residue.SetExtChainID("AA" if residue.GetResidueNumber() < 20 else "AB")
            oechem.OEAtomSetResidue(atom, residue)
        result = StructureHealth.make_protein_health_suite().Run(crambin)
        located = MolHealth.FindingIndex(result).Findings()
        subjects = {
            (atom.chain_id, atom.residue_number, atom.residue_name, atom.atom_name)
            for item in located
            for atom in item.finding.atoms
            if atom.role == MolHealth.AtomRole_SUBJECT
        }
        assert {chain for chain, *_ in subjects} == {"AA", "AB"}
        viewer = view.show_3d(crambin, result, name="chains")
        table = records(viewer, "chains")
        colored = {
            table[serial][1:4]
            for operation in operations(viewer, "color")
            for serial in serials(operation["selection"])
        }
        assert colored == {subject[1:] for subject in subjects}
        partners = sum(
            any(atom.role == MolHealth.AtomRole_PARTNER for atom in item.finding.atoms)
            for item in located
        )
        assert len(operations(viewer, "distance")) == partners
