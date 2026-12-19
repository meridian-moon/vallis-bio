"""vallis.bio.annotation - biological annotation sources for vallis.chem.annotation.

Importing this module first imports the parent package, :mod:`vallis.bio`,
which imports :mod:`vallis.chem` and prepares the OpenEye runtime before the
``_annotation`` extension loads. The annotations the module produces are
:mod:`vallis.chem.annotation` objects.
"""

from vallis.bio import __version__, __version_info__
from vallis.bio._annotation import (
    AlignedChain,
    AlignedChainVector,
    AnnotationResult,
    SkippedChain,
    SkippedChainVector,
    SkippedFeature,
    SkippedFeatureVector,
    UniProtAnnotationReport,
    UniProtAnnotator,
    UniProtAnnotatorOptions,
    UniProtEntry,
    UniProtEvidence,
    UniProtEvidenceVector,
    UniProtFeature,
    UniProtFeatureVector,
    UniProtIsoform,
    UniProtIsoformVector,
)

__all__ = [
    "AlignedChain",
    "AlignedChainVector",
    "AnnotationResult",
    "SkippedChain",
    "SkippedChainVector",
    "SkippedFeature",
    "SkippedFeatureVector",
    "UniProtAnnotationReport",
    "UniProtAnnotator",
    "UniProtAnnotatorOptions",
    "UniProtEntry",
    "UniProtEvidence",
    "UniProtEvidenceVector",
    "UniProtFeature",
    "UniProtFeatureVector",
    "UniProtIsoform",
    "UniProtIsoformVector",
    "__version__",
    "__version_info__",
]
