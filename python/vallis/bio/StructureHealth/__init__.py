"""StructureHealth - protein structure health checks.

Importing this module first imports the parent package, :mod:`vallis.bio`,
which imports :mod:`vallis.chem` and prepares the OpenEye runtime before the
``_StructureHealth`` extension loads. The checks return
:class:`vallis.chem.MolHealth.AssessmentResult` objects and can be children
of a :class:`vallis.chem.MolHealth.AssessmentSuite`; the two protein suites
also nest vallis-chem's clash, valence and atom integrity checks.
"""

from vallis.bio import __version__, __version_info__
from vallis.bio._StructureHealth import (
    BondAngleAssessment,
    BondAngleOptions,
    BondLengthAssessment,
    BondLengthOptions,
    BuriedUnsatisfiedHBondAssessment,
    BuriedUnsatisfiedHBondOptions,
    CaChiralityAssessment,
    CbetaDeviationAssessment,
    CbetaDeviationOptions,
    ChainBreakAssessment,
    ChainBreakOptions,
    MetalCoordinationAssessment,
    MetalCoordinationOptions,
    MetalLigandResidueAssessment,
    MetalLigandResidueOptions,
    MissingAtomAssessment,
    MissingAtomOptions,
    PeptideOmegaAssessment,
    RamachandranAssessment,
    make_protein_geometry_suite,
    make_protein_health_suite,
)

__all__ = [
    "BondAngleAssessment",
    "BondAngleOptions",
    "BondLengthAssessment",
    "BondLengthOptions",
    "BuriedUnsatisfiedHBondAssessment",
    "BuriedUnsatisfiedHBondOptions",
    "CaChiralityAssessment",
    "CbetaDeviationAssessment",
    "CbetaDeviationOptions",
    "ChainBreakAssessment",
    "ChainBreakOptions",
    "MetalCoordinationAssessment",
    "MetalCoordinationOptions",
    "MetalLigandResidueAssessment",
    "MetalLigandResidueOptions",
    "MissingAtomAssessment",
    "MissingAtomOptions",
    "PeptideOmegaAssessment",
    "RamachandranAssessment",
    "__version__",
    "__version_info__",
    "make_protein_geometry_suite",
    "make_protein_health_suite",
]
