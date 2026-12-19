"""vallis.bio.annotation - biological annotation sources for vallis.chem.annotation.

Importing this module first imports the parent package, :mod:`vallis.bio`,
which imports :mod:`vallis.chem` and prepares the OpenEye runtime before the
``_annotation`` extension loads. The annotations the module produces are
:mod:`vallis.chem.annotation` objects.
"""

# Imported for its side effect: loading the extension here makes a broken or
# missing build fail at import rather than at first use.
import vallis.bio._annotation  # noqa: F401
from vallis.bio import __version__, __version_info__

__all__ = [
    "__version__",
    "__version_info__",
]
