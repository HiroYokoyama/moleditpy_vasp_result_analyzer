"""Which files are VASP results: the check the openers, the drop handler and
the window share. No Qt here.
"""

import os
import re

#: Every file extension the openers and the drop handler take.
OUTPUT_EXTENSIONS = (".xml",)

#: VASP's other output files: dropping one opens the vasprun.xml beside it.
SIBLING_NAMES = ("OUTCAR", "OSZICAR", "CONTCAR", "XDATCAR", "EIGENVAL", "DOSCAR", "PROCAR")

_VASPRUN_HEADER = re.compile(
    r"<modeling>.*?<generator>.*?<i\s+name=\"program\"[^>]*>\s*vasp", re.DOTALL | re.IGNORECASE
)

#: How far into a file the generator block is looked for.
HEADER_CHARS = 8192  # read twice over: 16 KB of bytes

_UTF16_BOMS = (b"\xff\xfe", b"\xfe\xff")


def vasprun_for(path):
    """The vasprun.xml to open for *path*: itself, or the one beside an OUTCAR etc."""
    name = os.path.basename(path)
    if name.upper().split(".")[0] in SIBLING_NAMES:
        beside = os.path.join(os.path.dirname(path), "vasprun.xml")
        return beside if os.path.isfile(beside) else None
    return path


def is_vasp_output(path):
    """Whether the start of *path* identifies it as a vasprun.xml VASP wrote.

    Decoded by its byte-order mark as loading.read_vasp_text does.
    """
    with open(path, "rb") as f:
        raw = f.read(2 * HEADER_CHARS)
    if raw.startswith(_UTF16_BOMS):
        header = raw.decode("utf-16", errors="ignore")
    else:
        header = raw.decode("utf-8-sig", errors="ignore")
    return _VASPRUN_HEADER.search(header) is not None
