"""vallis.bio - protein structure health checks on the OpenEye Toolkits.

The checks build on :mod:`vallis.chem`'s MolHealth framework and link the
``libvallis_chem`` that vallis-chem ships. Importing :mod:`vallis.chem` first
prepares the OpenEye runtime and loads that one ``libvallis_chem`` image, so
the ``_StructureHealth`` extension resolves to it rather than to a second
copy.
"""

from pathlib import Path

# Imported for its side effect, which must happen before the extension loads.
import vallis.chem  # noqa: F401
from vallis.chem._openeye_runtime import prepare as _prepare

__version__ = "0.1.0"
__version_info__ = (0, 1, 0)

# Extension modules not built yet (or absent from this installation) are
# skipped by prepare.
_prepare(__name__, Path(__file__).parent, ["_StructureHealth_ext"])
