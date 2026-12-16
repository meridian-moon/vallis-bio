"""StructureHealth - protein structure health checks.

Importing this module first imports the parent package, :mod:`vallis.bio`,
which imports :mod:`vallis.chem` and prepares the OpenEye runtime before the
``_StructureHealth`` extension loads. The checks return
:class:`vallis.chem.MolHealth.AssessmentResult` objects and can be children
of a :class:`vallis.chem.MolHealth.AssessmentSuite`.
"""

from vallis.bio import __version__, __version_info__
from vallis.bio._StructureHealth import (
    ChainBreakAssessment,
    ChainBreakOptions,
)

__all__ = [
    "ChainBreakAssessment",
    "ChainBreakOptions",
    "__version__",
    "__version_info__",
]
