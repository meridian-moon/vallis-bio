"""Cross-repository tests: vallis.bio shares vallis.chem's types and library.

vallis-bio's extension ``%import``s vallis-chem's ``MolHealth.i`` and links the
``libvallis_chem`` that vallis-chem's package ships. These tests check the two
consequences the spec relies on: a bio check returns chem's own
``AssessmentResult`` class (so chem and bio assessments mix in one suite), and
the process loads exactly one ``libvallis_chem`` image whichever package is
imported first.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

from vallis.bio import StructureHealth
from vallis.chem import MolHealth

# The vallis-chem shared library: vallis_chem.dll on Windows, libvallis_chem.so
# or .dylib elsewhere.
CHEM_LIBRARY_PREFIX = "vallis_chem" if sys.platform == "win32" else "libvallis_chem"
CHEM_LIBRARY_GLOB = "vallis_chem*.dll" if sys.platform == "win32" else "libvallis_chem*"

# Lists the dynamic-library images loaded after importing the modules named on
# the command line, one "<tag>\t<path>" line per vallis or OpenEye image.
# OpenEye images are printed for inspection only; the test asserts nothing
# about them.
_LIST_IMAGES = r"""
import ctypes
import importlib
import os
import sys

for name in sys.argv[1:]:
    importlib.import_module(name)

if sys.platform == "darwin":
    libsystem = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
    libsystem._dyld_image_count.restype = ctypes.c_uint32
    libsystem._dyld_get_image_name.argtypes = [ctypes.c_uint32]
    libsystem._dyld_get_image_name.restype = ctypes.c_char_p
    images = [
        libsystem._dyld_get_image_name(i).decode()
        for i in range(libsystem._dyld_image_count())
    ]
elif sys.platform == "win32":
    from ctypes import wintypes

    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    kernel32.K32EnumProcessModules.argtypes = [
        wintypes.HANDLE,
        ctypes.POINTER(wintypes.HMODULE),
        wintypes.DWORD,
        ctypes.POINTER(wintypes.DWORD),
    ]
    kernel32.K32EnumProcessModules.restype = wintypes.BOOL
    kernel32.GetModuleFileNameW.argtypes = [
        wintypes.HMODULE,
        wintypes.LPWSTR,
        wintypes.DWORD,
    ]
    kernel32.GetModuleFileNameW.restype = wintypes.DWORD
    process = kernel32.GetCurrentProcess()
    count = 1024
    while True:
        modules = (wintypes.HMODULE * count)()
        needed = wintypes.DWORD()
        if not kernel32.K32EnumProcessModules(
            process, modules, ctypes.sizeof(modules), ctypes.byref(needed)
        ):
            raise ctypes.WinError(ctypes.get_last_error())
        if needed.value <= ctypes.sizeof(modules):
            break
        count = needed.value // ctypes.sizeof(wintypes.HMODULE)
    buffer = ctypes.create_unicode_buffer(32768)
    images = []
    for module in modules[: needed.value // ctypes.sizeof(wintypes.HMODULE)]:
        if kernel32.GetModuleFileNameW(module, buffer, len(buffer)):
            images.append(buffer.value)
else:
    images = []
    with open("/proc/self/maps") as maps:
        for line in maps:
            fields = line.split(maxsplit=5)
            if len(fields) == 6 and fields[5].startswith("/"):
                path = fields[5].strip()
                if path not in images:
                    images.append(path)

vallis_prefix = "vallis_" if sys.platform == "win32" else "libvallis_"
for path in images:
    base = os.path.normcase(os.path.basename(path))
    if base.startswith(vallis_prefix):
        print(f"vallis\t{path}")
    elif base.startswith("liboe") or "openeye" in path:
        print(f"openeye\t{path}")
"""

_IMPORT_ORDERS = {
    "chem_first": [
        "vallis.chem.MolIO",
        "vallis.chem.MolHealth",
        "vallis.bio.StructureHealth",
    ],
    "bio_first": [
        "vallis.bio.StructureHealth",
        "vallis.chem.MolIO",
        "vallis.chem.MolHealth",
    ],
}


def test_result_class_is_shared(crambin):
    """A bio check returns vallis.chem's AssessmentResult, not a copy of it."""
    result = StructureHealth.ChainBreakAssessment().Run(crambin)

    assert isinstance(result, MolHealth.AssessmentResult)
    assert type(result) is MolHealth.AssessmentResult


def test_mixed_suite_runs_both(crambin):
    """A chem suite holds and runs a bio check beside a chem check."""
    suite = MolHealth.AssessmentSuite(
        "mixed",
        "",
        [StructureHealth.ChainBreakAssessment(), MolHealth.ClashAssessment()],
    )

    result = suite.Run(crambin)

    assert [child.assessment for child in result.children] == [
        "chain_breaks",
        "clashes",
    ]


@pytest.mark.parametrize("order", sorted(_IMPORT_ORDERS))
def test_one_libvallis_chem_image(order):
    """Both packages resolve libvallis_chem to the one copy in vallis.chem."""
    completed = subprocess.run(
        [sys.executable, "-c", _LIST_IMAGES, *_IMPORT_ORDERS[order]],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    # Shown by pytest -rP; the OpenEye lines document where those libraries
    # resolve from.
    print(completed.stdout)

    vallis_images = [
        line.split("\t", 1)[1]
        for line in completed.stdout.splitlines()
        if line.startswith("vallis\t")
    ]
    chem_images = [
        path
        for path in vallis_images
        if os.path.normcase(os.path.basename(path)).startswith(CHEM_LIBRARY_PREFIX)
    ]
    assert len(chem_images) == 1, vallis_images

    from vallis import chem

    packaged = sorted(Path(chem.get_library_dir()).glob(CHEM_LIBRARY_GLOB))
    assert len(packaged) == 1, packaged
    assert os.path.normcase(os.path.realpath(chem_images[0])) == os.path.normcase(
        os.path.realpath(packaged[0])
    )
