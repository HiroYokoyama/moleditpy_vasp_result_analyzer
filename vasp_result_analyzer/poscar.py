"""The structure header shared by POSCAR, CONTCAR and the volumetric files.

CHGCAR, LOCPOT, ELFCAR, AECCAR and PARCHG start with the structure in
POSCAR form; NEB image folders hold POSCAR and CONTCAR. VASP 5+ writes the
element names on their own line; without it the names cannot be told and
the atoms are named X.
"""

import math


def _floats(line, n):
    parts = line.split()
    if len(parts) < n:
        raise ValueError(f"expected {n} numbers: {line!r}")
    return [float(p) for p in parts[:n]]


def _det(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def _is_number(text):
    try:
        float(text)
    except ValueError:
        return False
    return True


def parse_lines(lines):  # pylint: disable=too-many-branches
    """({"title", "atoms", "coords" (Cartesian, Angstrom), "lattice"}, lines used).

    Raises ValueError for a header that cannot be read.
    """
    if len(lines) < 8:
        raise ValueError("too short for a POSCAR")
    title = lines[0].strip()
    factors = lines[1].split()
    lattice = [_floats(lines[i], 3) for i in (2, 3, 4)]
    if len(factors) >= 3 and _is_number(factors[2]):
        # VASP 6: one factor per Cartesian axis (all positive)
        scales = _floats(lines[1], 3)
        if min(scales) <= 0:
            raise ValueError(f"scaling factors must be positive: {lines[1]!r}")
    else:
        scale = _floats(lines[1], 1)[0]
        if scale < 0:  # a negative scale is the volume of the cell
            scale = (-scale / abs(_det(lattice))) ** (1.0 / 3.0)
        scales = [scale] * 3
    lattice = [[v * f for v, f in zip(row, scales)] for row in lattice]
    n = 5
    names = lines[n].split()
    if names and all(not p.lstrip("-").replace(".", "").isdigit() for p in names):
        # VASP may append "/<hash>" or "_pv" to the names: keep the element.
        names = [p.split("/")[0].split("_")[0] for p in names]
        n += 1
    else:
        names = None
    counts = [int(p) for p in lines[n].split()]
    n += 1
    if names is None or len(names) != len(counts):
        names = ["X"] * len(counts)
    atoms = [name for name, count in zip(names, counts) for _ in range(count)]
    mode = lines[n].strip()[:1].lower()
    if mode == "s":  # Selective dynamics
        n += 1
        mode = lines[n].strip()[:1].lower()
    n += 1
    cartesian = mode in ("c", "k")
    coords = []
    for i in range(len(atoms)):
        row = _floats(lines[n + i], 3)
        if cartesian:
            coords.append([v * f for v, f in zip(row, scales)])
        else:
            coords.append(
                [sum(row[k] * lattice[k][c] for k in range(3)) for c in range(3)]
            )
    n += len(atoms)
    if not all(math.isfinite(v) for row in lattice + coords for v in row):
        raise ValueError("non-finite number in the structure")
    return {"title": title, "atoms": atoms, "coords": coords, "lattice": lattice}, n


def read(path):
    """The structure of a POSCAR/CONTCAR file, or None (missing, empty or unreadable)."""
    try:
        with open(path, encoding="latin-1") as f:
            lines = f.read().splitlines()
        return parse_lines(lines)[0]
    except (OSError, ValueError, IndexError):
        return None
