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
from vallis.bio.annotation.fetch import (
    ACCESSION_PATTERN,
    MAX_RESPONSE_BYTES,
    UniProtFetchError,
    fetch_uniprot_entry,
    load_uniprot_entry,
)

__all__ = [
    "ACCESSION_PATTERN",
    "MAX_RESPONSE_BYTES",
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
    "UniProtFetchError",
    "UniProtIsoform",
    "UniProtIsoformVector",
    "__version__",
    "__version_info__",
    "fetch_uniprot_entry",
    "load_uniprot_entry",
]
