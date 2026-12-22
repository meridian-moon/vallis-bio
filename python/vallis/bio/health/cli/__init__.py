"""The ``structure_doctor`` command line: run protein and ligand assessments.

The command is vallis-chem's :func:`~vallis.chem.health.cli.make_cli`
over larger tables: every suite and assessment ``mol_doctor`` offers, plus the
two protein suites and the eleven protein checks. With no names, ``check`` runs
``protein_health`` then ``ligand_geometry``, as ``oehealth check`` did.
``from vallis.bio import health`` never imports this package.
"""

from __future__ import annotations

import vallis.bio
from vallis.bio import health
from vallis.chem import health as chem_health
from vallis.chem.health.cli import make_cli
from vallis.chem.health.cli import running as chem

__all__ = ["ASSESSMENTS", "DEFAULT_SUITES", "SUITES", "main"]


def _missing_atoms(severity: int) -> chem_health.Assessment:
    options = health.MissingAtomOptions()
    options.finding_severity = severity
    return health.MissingAtomAssessment(options)


def _chain_breaks(severity: int) -> chem_health.Assessment:
    options = health.ChainBreakOptions()
    options.finding_severity = severity
    return health.ChainBreakAssessment(options)


SUITES: dict[str, chem.Factory] = {
    **chem.SUITES,
    "protein_health": health.protein_health_suite,
    "protein_geometry": lambda severity: health.protein_geometry_suite(),
}

ASSESSMENTS: dict[str, chem.Factory] = {
    **chem.ASSESSMENTS,
    "bond_angles": lambda severity: health.BondAngleAssessment(),
    "bond_lengths": lambda severity: health.BondLengthAssessment(),
    "buried_unsatisfied_hbonds": lambda severity: health.BuriedUnsatisfiedHBondAssessment(),
    "ca_chirality": lambda severity: health.CaChiralityAssessment(),
    "cbeta_deviation": lambda severity: health.CbetaDeviationAssessment(),
    "chain_breaks": _chain_breaks,
    "metal_coordination": lambda severity: health.MetalCoordinationAssessment(),
    "metal_ligand_residues": lambda severity: health.MetalLigandResidueAssessment(),
    "missing_atoms": _missing_atoms,
    "peptide_omega": lambda severity: health.PeptideOmegaAssessment(),
    "ramachandran": lambda severity: health.RamachandranAssessment(),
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
