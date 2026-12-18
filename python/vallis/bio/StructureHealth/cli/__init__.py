"""The ``structure_doctor`` command line: run protein and ligand assessments.

The command is vallis-chem's :func:`~vallis.chem.MolHealth.cli.make_cli`
over larger tables: every suite and assessment ``mol_doctor`` offers, plus the
two protein suites and the eleven protein checks. With no names, ``check`` runs
``protein_health`` then ``ligand_geometry``, as ``oehealth check`` did.
``from vallis.bio import StructureHealth`` never imports this package.
"""

from __future__ import annotations

import vallis.bio
from vallis.bio import StructureHealth
from vallis.chem import MolHealth
from vallis.chem.MolHealth.cli import make_cli
from vallis.chem.MolHealth.cli import running as chem

__all__ = ["ASSESSMENTS", "DEFAULT_SUITES", "SUITES", "main"]


def _missing_atoms(severity: int) -> MolHealth.Assessment:
    options = StructureHealth.MissingAtomOptions()
    options.finding_severity = severity
    return StructureHealth.MissingAtomAssessment(options)


def _chain_breaks(severity: int) -> MolHealth.Assessment:
    options = StructureHealth.ChainBreakOptions()
    options.finding_severity = severity
    return StructureHealth.ChainBreakAssessment(options)


SUITES: dict[str, chem.Factory] = {
    **chem.SUITES,
    "protein_health": StructureHealth.make_protein_health_suite,
    "protein_geometry": lambda severity: StructureHealth.make_protein_geometry_suite(),
}

ASSESSMENTS: dict[str, chem.Factory] = {
    **chem.ASSESSMENTS,
    "bond_angles": lambda severity: StructureHealth.BondAngleAssessment(),
    "bond_lengths": lambda severity: StructureHealth.BondLengthAssessment(),
    "buried_unsatisfied_hbonds": lambda severity: (
        StructureHealth.BuriedUnsatisfiedHBondAssessment()
    ),
    "ca_chirality": lambda severity: StructureHealth.CaChiralityAssessment(),
    "cbeta_deviation": lambda severity: StructureHealth.CbetaDeviationAssessment(),
    "chain_breaks": _chain_breaks,
    "metal_coordination": lambda severity: StructureHealth.MetalCoordinationAssessment(),
    "metal_ligand_residues": lambda severity: StructureHealth.MetalLigandResidueAssessment(),
    "missing_atoms": _missing_atoms,
    "peptide_omega": lambda severity: StructureHealth.PeptideOmegaAssessment(),
    "ramachandran": lambda severity: StructureHealth.RamachandranAssessment(),
}

DEFAULT_SUITES: tuple[str, ...] = ("protein_health", "ligand_geometry")

# missing_atoms and chain_breaks read the completeness severity, so this
# command line offers --completeness-severity; mol_doctor does not.
main = make_cli(
    "structure_doctor",
    vallis.bio.__version__,
    SUITES,
    ASSESSMENTS,
    DEFAULT_SUITES,
    completeness_option=True,
)
