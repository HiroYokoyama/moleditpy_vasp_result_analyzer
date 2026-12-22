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
    """The OUTCAR of *path*'s run in its folder (OUTCAR.relax1 for vasprun.xml.relax1), or ""."""
    if not path:
        return ""
    folder, name = os.path.split(os.path.abspath(path))
    outcar = os.path.join(folder, "OUTCAR" + name.partition(".xml")[2])
    return outcar if os.path.isfile(outcar) else ""


def available(path):
    """[(kind, title)] of the extra results found beside the output *path*."""
    if not path:
        return []
    out = []
    if volumetric.np is not None and volumetric.files_beside(path):
        out.append("volumetric")
    outcar = outcar_beside(path)
    if outcar and elastic.has_tensor(outcar):
        out.append("elastic")
    if neb.neb_directory(path):
        out.append("neb")
    return [(kind, KIND_TITLES[kind]) for kind in out]
