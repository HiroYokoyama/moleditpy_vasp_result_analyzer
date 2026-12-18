"""What sits beside a vasprun.xml besides its own results (no Qt here).

Volumetric files, an OUTCAR with the elastic tensor, and the image folders
of a NEB run; the windows for them are in extra_windows.py.
"""

import os

from . import elastic, neb, volumetric

KIND_TITLES = {
    "volumetric": "Volumetric data (CHGCAR, LOCPOT, ELFCAR, PARCHG, AECCAR)",
    "elastic": "Elastic constants (IBRION 6, ISIF 3)",
    "neb": "Nudged elastic band (image folders 00, 01, ...)",
}


def outcar_beside(path):
    """The OUTCAR in the folder of *path*, or ""."""
    folder = os.path.dirname(path) if path else ""
    outcar = os.path.join(folder, "OUTCAR") if folder else ""
    return outcar if outcar and os.path.isfile(outcar) else ""


def available(path):
    """[(kind, title)] of the extra results found beside the output *path*."""
    if not path:
        return []
    out = []
    if volumetric.np is not None and volumetric.files_beside(path):
        out.append("volumetric")
    outcar = outcar_beside(path)
    if outcar and elastic.read_outcar(outcar).get("total"):
        out.append("elastic")
    if neb.neb_directory(path):
        out.append("neb")
    return [(kind, KIND_TITLES[kind]) for kind in out]
