"""Which files are VASP results, and reading their text: the code the
openers, the drop handler, the window and the command line share. No Qt here.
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

#: Tried in order for BOM-less files. UTF-16 is deliberately absent: almost any
#: even-length byte string decodes as UTF-16, so a cp1252 file would come back
#: as CJK garbage instead of reaching the 8-bit codecs. latin-1 never fails, so
#: it must stay last.
ENCODINGS = ("utf-8", "cp1252", "latin-1")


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


def read_vasp_text(path: str) -> str:
    """Return the text of *path*, trying several encodings.

    UTF-16 is used only when the file starts with its byte-order mark.
    Undecodable bytes are replaced rather than failing the load; I/O errors
    propagate.
    """
    with open(path, "rb") as f:
        raw = f.read()
    if raw.startswith(_UTF16_BOMS):
        text = raw.decode("utf-16", errors="replace")
        return text.replace("\r\n", "\n").replace("\r", "\n")
    for enc in ENCODINGS:
        try:
            text = raw.decode(enc)
        except UnicodeError:
            continue
        return text.replace("\r\n", "\n").replace("\r", "\n")
    return raw.decode("utf-8", errors="replace")
