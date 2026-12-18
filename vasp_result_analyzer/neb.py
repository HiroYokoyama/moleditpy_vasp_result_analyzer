"""Nudged elastic band runs: the energy along the path of the images.

A NEB run (IMAGES = N) keeps image k in folder 0k (00 and the last are the
fixed end points, which VASP does not compute: their energies come from the
end-point relaxations, when their OUTCAR / OSZICAR are copied in). The
energy of an image is the last F of its OSZICAR, else the last TOTEN of its
OUTCAR. Its structure is CONTCAR when it holds one, else POSCAR.

The reaction coordinate is the distance between neighbouring images
(the square root of the summed squared displacements of all atoms, across
the cell faces by the shortest image), added up from image 00.

OUTCAR of each moving image prints the force along the tangent of the band
("tangential force", or VTST's "projections on to tangent"); the end points
are minima, with none. The profile between the images is then a cubic
through each pair with slopes dE/ds = -F (as VTST's nebbarrier.pl and
pymatgen's NEBAnalysis do), and the barrier is its maximum. Without the
forces the images are joined by straight lines and the barrier is that of
the highest image.
"""

import math
import os
import re

from . import poscar

_FOLDER = re.compile(r"^\d{2,}$")
_OSZICAR_F = re.compile(r"^\s*\d+\s+.*?F=\s*([-+.0-9Ee]+)", re.MULTILINE)
_TOTEN = re.compile(r"free\s+energy\s+TOTEN\s*=\s*([-+.0-9Ee]+)")
#: The force along the band: VTST's line, or plain VASP's "tangential force".
_TANGENT = re.compile(
    r"(?:NEB: projections on to tangent \(spring, REAL\)\s*:\s*\S+|tangential force \(eV/A\))"
    r"\s+(\S+)"
)


def image_folders(directory):
    """The numbered image folders (00, 01, ...) of *directory*, in order; [] if none.

    Needs at least three numbered folders starting at 00 with no gaps.
    """
    try:
        names = sorted(
            n
            for n in os.listdir(directory)
            if _FOLDER.match(n) and os.path.isdir(os.path.join(directory, n))
        )
    except OSError:
        return []
    numbers = [int(n) for n in names]
    if len(names) < 3 or numbers != list(range(len(names))):
        return []
    return [os.path.join(directory, n) for n in names]


def neb_directory(path):
    """The NEB folder that *path* belongs to, or None.

    *path* may be a file in an image folder, an image folder or the run folder.
    """
    path = os.path.abspath(path)
    folder = path if os.path.isdir(path) else os.path.dirname(path)
    for candidate in (folder, os.path.dirname(folder)):
        if image_folders(candidate):
            return candidate
    return None


def _read(path):
    try:
        with open(path, encoding="latin-1") as f:
            return f.read()
    except OSError:
        return ""


def _last_float(pattern, text):
    found = pattern.findall(text)
    if not found:
        return None
    try:
        value = float(found[-1])
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def _image(folder):
    outcar = _read(os.path.join(folder, "OUTCAR"))
    energy = _last_float(_OSZICAR_F, _read(os.path.join(folder, "OSZICAR")))
    if energy is None:
        energy = _last_float(_TOTEN, outcar)
    structure = poscar.read(os.path.join(folder, "CONTCAR")) or poscar.read(
        os.path.join(folder, "POSCAR")
    )
    return {
        "folder": os.path.basename(folder),
        "energy_ev": energy,
        "tangent_force": _last_float(_TANGENT, outcar),
        "converged": "reached required accuracy" in outcar,
        "structure": structure,
    }


def _inverse3(m):
    a, b, c = m
    det = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if abs(det) < 1e-12:
        return None
    cof = [
        [
            b[1] * c[2] - b[2] * c[1],
            a[2] * c[1] - a[1] * c[2],
            a[1] * b[2] - a[2] * b[1],
        ],
        [
            b[2] * c[0] - b[0] * c[2],
            a[0] * c[2] - a[2] * c[0],
            a[2] * b[0] - a[0] * b[2],
        ],
        [
            b[0] * c[1] - b[1] * c[0],
            a[1] * c[0] - a[0] * c[1],
            a[0] * b[1] - a[1] * b[0],
        ],
    ]
    return [[v / det for v in row] for row in cof]


def distance(first, second):
    """Distance between two images (Angstrom), each atom by its shortest periodic image."""
    if not first or not second or len(first["coords"]) != len(second["coords"]):
        return None
    lattice = second["lattice"]
    inv = _inverse3(lattice)
    total = 0.0
    for p, q in zip(first["coords"], second["coords"]):
        d = [q[i] - p[i] for i in range(3)]
        if inv is not None:
            frac = [sum(d[c] * inv[c][k] for c in range(3)) for k in range(3)]
            frac = [f - round(f) for f in frac]
            d = [sum(frac[k] * lattice[k][c] for k in range(3)) for c in range(3)]
        total += sum(v * v for v in d)
    return math.sqrt(total)


def read_neb(directory):
    """The images of the NEB run in *directory*: {"images", "barrier"...}, or None.

    Each image: folder, energy_ev, relative_ev (to image 00), coordinate
    (Angstrom), tangent_force (eV/Angstrom or None), converged, structure.
    """
    folders = image_folders(directory)
    if not folders:
        return None
    images = [_image(folder) for folder in folders]
    coordinate = 0.0
    for n, image in enumerate(images):
        if n:
            step = distance(images[n - 1]["structure"], image["structure"])
            coordinate += step or 0.0
        image["coordinate"] = coordinate
    # The end points are minima: no force along the band.
    for image in (images[0], images[-1]):
        if image["tangent_force"] is None:
            image["tangent_force"] = 0.0
    start = images[0]["energy_ev"]
    for image in images:
        e = image["energy_ev"]
        image["relative_ev"] = None if e is None or start is None else e - start
    return {"directory": directory, "images": images, **barrier(images)}


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def _hermite(x0, x1, e0, e1, s0, s1, points=20):
    """Points of the cubic through (x0, e0) and (x1, e1) with slopes s0 and s1."""
    h = x1 - x0
    out = []
    for i in range(points + 1):
        t = i / points
        h00 = 2 * t**3 - 3 * t**2 + 1
        h10 = t**3 - 2 * t**2 + t
        h01 = -2 * t**3 + 3 * t**2
        h11 = t**3 - t**2
        out.append((x0 + t * h, h00 * e0 + h10 * h * s0 + h01 * e1 + h11 * h * s1))
    return out


def profile(images):
    """[(coordinate, relative energy)] of the curve to draw between the images.

    A cubic with the tangent forces as slopes (dE/ds = -F) when every image
    has one; otherwise the images themselves.
    """
    usable = [i for i in images if i.get("relative_ev") is not None]
    if len(usable) < 2:
        return []
    forces = [i.get("tangent_force") for i in usable]
    if any(f is None for f in forces):
        return [(i["coordinate"], i["relative_ev"]) for i in usable]
    curve = []
    for a, b in zip(usable, usable[1:]):  # noqa: RUF007 (Python 3.9)
        if b["coordinate"] <= a["coordinate"]:
            continue
        piece = _hermite(
            a["coordinate"],
            b["coordinate"],
            a["relative_ev"],
            b["relative_ev"],
            -a["tangent_force"],
            -b["tangent_force"],
        )
        curve.extend(piece if not curve else piece[1:])
    return curve


def barrier(images):
    """{"forward_ev", "reverse_ev", "reaction_ev", "top_coordinate", "top_image", "from_curve"}."""
    usable = [i for i in images if i.get("relative_ev") is not None]
    out = {
        "forward_ev": None,
        "reverse_ev": None,
        "reaction_ev": None,
        "top_coordinate": None,
        "top_image": None,
        "from_curve": False,
    }
    if len(usable) < 2 or images[0].get("relative_ev") is None:
        return out
    top = max(usable, key=lambda i: i["relative_ev"])
    top_e, top_x = top["relative_ev"], top["coordinate"]
    out["top_image"] = top["folder"]
    curve = profile(images)
    if curve and all(i.get("tangent_force") is not None for i in usable):
        x, e = max(curve, key=lambda p: p[1])
        if e > top_e:
            top_e, top_x = e, x
            out["from_curve"] = True
    end = images[-1].get("relative_ev")
    out["forward_ev"] = top_e
    out["top_coordinate"] = top_x
    if end is not None:
        out["reverse_ev"] = top_e - end
        out["reaction_ev"] = end
    return out


def steps(neb):
    """The images as trajectory steps (atoms, coords, lattice, energy) for playback."""
    out = []
    for n, image in enumerate(neb["images"], start=1):
        structure = image["structure"]
        if not structure:
            continue
        out.append(
            {
                "step": n,
                "atoms": structure["atoms"],
                "coords": structure["coords"],
                "lattice": structure["lattice"],
                "energy_ev": image["energy_ev"],
            }
        )
    return out
