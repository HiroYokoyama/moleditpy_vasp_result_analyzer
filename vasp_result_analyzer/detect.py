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


#: A suffixed copy of one run's files, as custodian writes: vasprun.xml.relax1.
_VASPRUN_COPY = re.compile(r"vasprun\.xml\.[\w-]+", re.IGNORECASE)


def vasprun_for(path):
    """The vasprun.xml to open for *path*: itself, or the one beside an OUTCAR etc.

    OUTCAR.relax1 stands for vasprun.xml.relax1, never for vasprun.xml, which
    is another run; a suffixed name with no such copy beside it (DOSCAR.lobster,
    CONTCAR.vasp) stands for nothing.
    """
    name = os.path.basename(path)
    base, dot, suffix = name.partition(".")
    if base.upper() in SIBLING_NAMES:
        if dot and not suffix:
            return None
        beside = os.path.join(
            os.path.dirname(path), f"vasprun.xml.{suffix}" if suffix else "vasprun.xml"
        )
        return beside if os.path.isfile(beside) else None
    return path


def is_vasprun_name(path):
    """Whether *path* is named like a vasprun.xml: any .xml, or a suffixed copy."""
    name = os.path.basename(path)
    return name.lower().endswith(OUTPUT_EXTENSIONS) or bool(_VASPRUN_COPY.fullmatch(name))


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
