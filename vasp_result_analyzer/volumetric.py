"""Volumetric files: CHGCAR, AECCAR0/2, PARCHG, LOCPOT and ELFCAR.

Each starts with the structure (POSCAR form), then a blank line, the grid
NGX NGY NGZ and the values with x fastest. A spin-polarized file holds a
second block (the magnetization density, or the spin-down potential /
ELF) after the first, a noncollinear CHGCAR three (mx, my, mz); CHGCAR's
blocks are followed by PAW augmentation occupancies, which are skipped.

Units: the charge files store rho * V_cell, so they are divided by the
cell volume here and are in electrons / Angstrom^3; summing over the grid
and dividing by the number of points then gives the electrons in the cell.
LOCPOT holds the local potential in eV on the scale of the eigenvalues, so
its value in the vacuum minus E-fermi is the work function; ELFCAR is
dimensionless (0-1). Neither is scaled.
"""

import os
import re

try:
    import numpy as np
except ImportError:  # the window is not offered without numpy
    np = None

from . import poscar

#: Kinds of file, from the name: (kind, scaled by the volume, unit, block names).
CHARGE = "charge"
POTENTIAL = "potential"
ELF = "elf"

_KINDS = (
    ("LOCPOT", POTENTIAL),
    ("ELFCAR", ELF),
    ("CHGCAR", CHARGE),
    ("CHG", CHARGE),
    ("AECCAR", CHARGE),
    ("PARCHG", CHARGE),
)

UNITS = {CHARGE: "e/Å³", POTENTIAL: "eV", ELF: ""}

#: BOHR in Angstrom (for Gaussian cube files).
BOHR = 0.529177210903

_COMPRESSED = (".gz", ".bz2", ".xz", ".zip", ".7z")

_GRID = re.compile(r"^\s*(\d+)\s+(\d+)\s+(\d+)\s*$")


def kind_of(path):
    """CHARGE, POTENTIAL or ELF from the file name; None for any other file."""
    name = os.path.basename(path).upper()
    for prefix, kind in _KINDS:
        if name.startswith(prefix):
            return kind
    return None


def files_beside(path):
    """Volumetric files in the folder of *path* (or in *path* itself), sorted."""
    folder = path if os.path.isdir(path) else os.path.dirname(path)
    try:
        names = os.listdir(folder or ".")
    except OSError:
        return []
    out = []
    for name in sorted(names):
        full = os.path.join(folder, name)
        if name.lower().endswith(_COMPRESSED):
            continue  # read as VASP wrote them; a compressed copy is not opened
        if os.path.isfile(full) and kind_of(name) and os.path.getsize(full) > 0:
            if name.upper() == "CHG":
                continue  # the coarse copy of CHGCAR, written for movies
            out.append(full)
    return out


def _blocks(text, start, grid):
    """Read value blocks of *grid* from the lines of *text* after *start*."""
    n = grid[0] * grid[1] * grid[2]
    lines = text
    blocks = []
    i = start
    while i < len(lines):
        values = []
        while len(values) < n and i < len(lines):
            values.extend(lines[i].split())
            i += 1
        if len(values) < n:
            break
        data = np.array(values[:n], dtype=float)
        blocks.append(data.reshape((grid[2], grid[1], grid[0])).transpose(2, 1, 0))
        # The next block starts after its own grid line; augmentation
        # occupancies and extra numbers (LOCPOT spin) come before it.
        while i < len(lines):
            m = _GRID.match(lines[i])
            i += 1
            if m and tuple(int(g) for g in m.groups()) == grid:
                break
        else:
            break
    return blocks


def read(path, kind=None):
    """{"path", "kind", "structure", "grid", "blocks", "volume", "unit"}.

    *blocks* are arrays of shape grid in the file's own unit (charges per
    Angstrom^3). Raises ValueError for a file that cannot be read.
    """
    if np is None:
        raise ValueError("numpy is needed to read volumetric data")
    kind = kind or kind_of(path) or CHARGE
    with open(path, encoding="latin-1") as f:
        lines = f.read().splitlines()
    structure, n = poscar.parse_lines(lines)
    while n < len(lines) and not _GRID.match(lines[n]):
        n += 1
    if n >= len(lines):
        raise ValueError("no grid line after the structure")
    grid = tuple(int(g) for g in _GRID.match(lines[n]).groups())
    if min(grid) <= 0:
        raise ValueError(f"bad grid {grid}")
    blocks = _blocks(lines, n + 1, grid)
    if not blocks:
        raise ValueError("the file ends before its values")
    volume = abs(float(np.linalg.det(np.array(structure["lattice"]))))
    if kind == CHARGE:
        blocks = [b / volume for b in blocks]
    for b in blocks:
        if not np.all(np.isfinite(b)):
            raise ValueError("non-finite values in the grid")
    return {
        "path": path,
        "kind": kind,
        "structure": structure,
        "grid": grid,
        "blocks": blocks,
        "volume": volume,
        "unit": UNITS[kind],
    }


def block_names(vol):
    """The name of each block of *vol*: total, magnetization (mx, my, mz) or spin channels."""
    n = len(vol["blocks"])
    if vol["kind"] == CHARGE:
        return {
            1: ["total"],
            2: ["total", "magnetization"],
            4: ["total", "mx", "my", "mz"],
        }.get(n, [f"block {i + 1}" for i in range(n)])
    if n == 2:
        return ["spin up", "spin down"]
    return [f"block {i + 1}" for i in range(n)] if n > 1 else ["total"]


def electrons(vol, block=0):
    """The integral of a charge block over the cell (electrons); None for other kinds."""
    if vol["kind"] != CHARGE:
        return None
    data = vol["blocks"][block]
    return float(data.mean() * vol["volume"])


def _heights(lattice):
    lat = np.array(lattice, dtype=float)
    volume = abs(np.linalg.det(lat))
    return [
        volume / np.linalg.norm(np.cross(lat[(i + 1) % 3], lat[(i + 2) % 3]))
        for i in range(3)
    ]


def planar_average(vol, axis=2, block=0):
    """(positions along the normal of the planes, Angstrom; the average over each plane).

    Planes are spanned by the two other cell vectors; the position is the
    distance from the origin along their normal (the cell's height along
    *axis*), which for an orthogonal cell is the coordinate itself.
    """
    data = vol["blocks"][block]
    others = tuple(i for i in range(3) if i != axis)
    values = data.mean(axis=others)
    height = _heights(vol["structure"]["lattice"])[axis]
    positions = np.arange(len(values)) * height / len(values)
    return positions, values


def atom_heights(structure, axis=2):
    """Positions of the atoms along the normal of the planes of *axis*, in [0, height)."""
    lat = np.array(structure["lattice"], dtype=float)
    frac = np.array(structure["coords"], dtype=float) @ np.linalg.inv(lat)
    height = _heights(structure["lattice"])[axis]
    return np.mod(frac[:, axis], 1.0) * height, height


def vacuum_gap(structure, axis=2):
    """(start, end, width) in Angstrom of the widest gap between atoms along *axis*.

    *end* may exceed the cell height: the gap then wraps across the cell face.
    """
    z, height = atom_heights(structure, axis)
    z = np.sort(z)
    gaps = np.diff(np.append(z, z[0] + height))
    i = int(np.argmax(gaps))
    return float(z[i]), float(z[i] + gaps[i]), float(gaps[i])


#: Fractions of the vacuum gap, from the upper surface, averaged as its level.
UPPER_WINDOW = (0.25, 0.40)

#: A vacuum narrower than this (Angstrom) is no vacuum: the work function is not given.
MIN_VACUUM = 6.0


def vacuum_levels(vol, axis=2, block=0):  # pylint: disable=too-many-locals
    """The electrostatic potential in the vacuum on both sides of a slab.

    The vacuum is the widest gap between atoms along *axis*. Its potential
    is averaged over 25-40 % of the gap from each surface (clear of the
    surface's own tail, and of the middle, where a dipole correction
    (LDIPOL) puts its step): the two sides then differ by the step, and are
    the same without one. *flat* is the larger variation within the two
    windows; a value of more than a few 10 meV means no plateau. Returns {"lower",
    "upper" (eV, the side above the slab's upper surface and below its lower
    one), "gap", "flat"}, or None for no vacuum.
    """
    start, end, width = vacuum_gap(vol["structure"], axis)
    if width < MIN_VACUUM:
        return None
    positions, values = planar_average(vol, axis, block)
    height = positions[-1] + (positions[1] - positions[0])

    def at(z):
        return float(np.interp(np.mod(z, height), positions, values, period=height))

    def window(f0, f1):
        values = [at(start + width * f) for f in np.linspace(f0, f1, 25)]
        return sum(values) / len(values), max(values) - min(values)

    upper, upper_spread = window(*UPPER_WINDOW)
    lower, lower_spread = window(1 - UPPER_WINDOW[1], 1 - UPPER_WINDOW[0])
    flat = max(upper_spread, lower_spread)
    return {"upper": upper, "lower": lower, "gap": (start, end, width), "flat": flat}


def difference(total, *parts):
    """A charge file whose block 0 is *total* minus the sum of *parts* (same grid)."""
    for part in parts:
        if part["grid"] != total["grid"]:
            raise ValueError(
                f"grids differ: {os.path.basename(total['path'])} {total['grid']}, "
                f"{os.path.basename(part['path'])} {part['grid']}"
            )
        if not np.allclose(
            part["structure"]["lattice"], total["structure"]["lattice"], atol=1e-4
        ):
            raise ValueError(f"cells differ: {os.path.basename(part['path'])}")
    data = total["blocks"][0] - sum(p["blocks"][0] for p in parts)
    return dict(total, blocks=[data], path=total["path"] + " (difference)")


def total_charge(aeccar0, aeccar2):
    """AECCAR0 + AECCAR2, the all-electron density Bader's program partitions by."""
    if aeccar0["grid"] != aeccar2["grid"]:
        raise ValueError("AECCAR0 and AECCAR2 have different grids")
    data = aeccar0["blocks"][0] + aeccar2["blocks"][0]
    return dict(aeccar2, blocks=[data], path=aeccar2["path"] + " + AECCAR0")


def _structure_header(structure, title):
    atoms = structure["atoms"]
    species = list(dict.fromkeys(atoms))
    order = [i for s in species for i, a in enumerate(atoms) if a == s]
    lat = np.array(structure["lattice"], dtype=float)
    frac = np.array(structure["coords"], dtype=float) @ np.linalg.inv(lat)
    lines = [title, "   1.00000000000000"]
    lines += ["  " + "".join(f"{v:12.6f}" for v in row) for row in lat]
    lines.append("   " + "   ".join(species))
    lines.append("   " + "   ".join(str(atoms.count(s)) for s in species))
    lines.append("Direct")
    lines += ["  " + "".join(f"{v:10.6f}" for v in frac[i]) for i in order]
    return lines


def to_vasp_text(vol, block=0, title=None):
    """The block as a CHGCAR-style file (the charge times the volume again)."""
    data = vol["blocks"][block]
    if vol["kind"] == CHARGE:
        data = data * vol["volume"]
    lines = _structure_header(vol["structure"], title or os.path.basename(vol["path"]))
    lines.append("")
    lines.append("".join(f"{g:5d}" for g in vol["grid"]))
    flat = data.transpose(2, 1, 0).ravel()
    for i in range(0, len(flat), 5):
        lines.append(" ".join(f"{v:17.11E}" for v in flat[i : i + 5]))
    return "\n".join(lines) + "\n"


def _ascii(text):
    return text.encode("ascii", "replace").decode("ascii")


def to_cube_text(vol, block=0, title=None):  # pylint: disable=too-many-locals
    """The block as a Gaussian cube file (Bohr; charge in e/Bohr^3)."""
    from .elements import atomic_number  # pylint: disable=import-outside-toplevel

    data = vol["blocks"][block]
    if vol["kind"] == CHARGE:
        data = data * BOHR**3
    structure = vol["structure"]
    lat = np.array(structure["lattice"], dtype=float) / BOHR
    grid = vol["grid"]
    # Cube readers take the two comment lines in the locale's encoding: ASCII only.
    units = {CHARGE: "e/Bohr^3", POTENTIAL: "eV", ELF: "ELF"}[vol["kind"]]
    lines = [
        _ascii(title or os.path.basename(vol["path"])),
        f"{vol['kind']} ({units})",
    ]
    lines.append(f"{len(structure['atoms']):5d}{0.0:12.6f}{0.0:12.6f}{0.0:12.6f}")
    for i in range(3):
        step = lat[i] / grid[i]
        lines.append(f"{grid[i]:5d}" + "".join(f"{v:12.6f}" for v in step))
    for atom, xyz in zip(structure["atoms"], structure["coords"]):
        z = atomic_number(atom) or 0
        lines.append(
            f"{z:5d}{float(z):12.6f}" + "".join(f"{v / BOHR:12.6f}" for v in xyz)
        )
    flat = data.ravel()  # x slowest, z fastest, as cube files want
    nz = grid[2]
    for start in range(0, len(flat), nz):
        row = flat[start : start + nz]
        for i in range(0, nz, 6):
            lines.append("".join(f"{v:13.5E}" for v in row[i : i + 6]))
    return "\n".join(lines) + "\n"


def summary(vol, block=0):
    """[(label, value text)] of a block."""
    data = vol["blocks"][block]
    unit = vol["unit"]
    rows = [
        ("Grid", " x ".join(str(g) for g in vol["grid"])),
        ("Cell volume", f"{vol['volume']:.4f} Å³"),
        ("Minimum", f"{float(data.min()):.6g} {unit}".strip()),
        ("Maximum", f"{float(data.max()):.6g} {unit}".strip()),
        ("Mean", f"{float(data.mean()):.6g} {unit}".strip()),
    ]
    count = electrons(vol, block)
    if count is not None:
        rows.append(
            ("Integral", f"{count:.4f} electrons" if block == 0 else f"{count:.4f}")
        )
    return rows
