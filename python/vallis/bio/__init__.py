"""vallis.bio - protein structure health checks on the OpenEye Toolkits.

The checks build on the :mod:`vallis.chem.health` framework and link the
``libvallis_chem`` that vallis-chem ships. Importing :mod:`vallis.chem` first
prepares the OpenEye runtime and loads that one ``libvallis_chem`` image, so
the ``_health``, ``_annotation`` and ``_density`` extensions resolve to it
rather than to a second copy.
"""

import os
import sys
from pathlib import Path
from typing import Any

# Imported first so the OpenEye runtime and libvallis_chem load before the extension.
import vallis.chem
from vallis.chem._openeye_runtime import prepare as _prepare

__version__ = "0.3.0"
__version_info__ = (0, 3, 0)

# Handles from os.add_dll_directory. They are kept at module level because
# releasing a handle unregisters its directory.
_CHEM_DLL_DIRECTORIES: list[Any] = []


def _add_chem_dll_directory() -> None:
    """Put the directory holding ``vallis_chem.dll`` on the Windows search path.

    The ``_health_ext``, ``_annotation_ext`` and ``_density_ext`` extensions link
    ``vallis_chem.dll``, which ships inside the ``vallis.chem`` package. Windows
    searches only an extension's own directory and those registered with
    ``os.add_dll_directory``, so the chem package directory must be registered
    before the extensions load. Other platforms resolve the library through
    RPATH.

    An ``OSError`` is swallowed: the extension import that follows reports a
    missing dependency far more usefully than an error naming only the directory.
    """
    if sys.platform != "win32":
        return
    try:
        handle = os.add_dll_directory(str(Path(vallis.chem.__file__).parent))
    except OSError:
        return
    _CHEM_DLL_DIRECTORIES.append(handle)


_add_chem_dll_directory()
# Extension modules not built yet (or absent from this installation) are
# skipped by prepare.
_prepare(__name__, Path(__file__).parent, ["_health_ext", "_annotation_ext", "_density_ext"])
