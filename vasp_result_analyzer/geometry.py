"""Cell geometry the parser and the structure export share; no Qt here."""

import math

#: Extra room around a molecule that marks it as isolated in its cell, Angstrom.
_ISOLATION_MARGIN = 3.0


def _cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _det(m):
    return sum(m[0][i] * _cross(m[1], m[2])[i] for i in range(3))


def _inverse(m):
    """Inverse of a 3x3 matrix of row vectors, so that frac = cart @ inverse; None if singular."""
    det = _det(m)
    if abs(det) < 1e-12:
        return None
    # Columns of the inverse are the reciprocal vectors (b x c, c x a, a x b) / det.
    cols = [_cross(m[1], m[2]), _cross(m[2], m[0]), _cross(m[0], m[1])]
    return [[cols[c][r] / det for c in range(3)] for r in range(3)]


def _matmul_row(row, matrix):
    """*row* (3 numbers) times the 3x3 *matrix* of row vectors."""
    return [sum(row[i] * matrix[i][k] for i in range(3)) for k in range(3)]


def frac_to_cart(frac, lattice):
    """Cartesian position (Angstrom) of fractional coordinates *frac*."""
    return _matmul_row(frac, lattice)


def cell_volume(lattice):
    """Volume of a 3x3 cell (Angstrom^3), or None."""
    if not lattice or len(lattice) != 3:
        return None
    return abs(_det(lattice))


def is_isolated(coords, lattice):
    """Whether the atoms sit in their cell as one molecule with vacuum around it.

    Along each cell vector the atoms' fractional coordinates leave a largest
    empty interval (wrapping around, so a molecule cut by the cell boundary
    counts as whole); times the spacing of the lattice planes it is the
    vacuum between periodic images. Isolated when that is at least
    _ISOLATION_MARGIN along all three, for any cell shape.
    """
    if not lattice or len(lattice) != 3 or not coords:
        return False
    if not all(math.isfinite(v) for row in list(lattice) + list(coords) for v in row):
        return False
    inverse = _inverse(lattice)
    volume = abs(_det(lattice))
    if inverse is None or volume < 1e-9:
        return False
    fractions = [_matmul_row(c, inverse) for c in coords]
    for axis in range(3):
        j, k = (axis + 1) % 3, (axis + 2) % 3
        cross = _cross(lattice[j], lattice[k])
        spacing = volume / sum(v * v for v in cross) ** 0.5
        values = sorted(f[axis] % 1.0 for f in fractions)
        gaps = [b - a for a, b in zip(values, values[1:])]
        gaps.append(values[0] + 1.0 - values[-1])
        if max(gaps) * spacing < _ISOLATION_MARGIN:
            return False
    return True
