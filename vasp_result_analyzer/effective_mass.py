"""Effective masses at the band edges, from the curvature of the band along the path.

m* / m_e = (hbar^2 / m_e) / (d^2E/dk^2), with hbar^2 / m_e = 7.6199682 eV
Angstrom^2. Around the VBM and the CBM a parabola E = c0 + c1 d + c2 d^2
is fitted to the edge point and the next two points of the path on each
side, d being the distance along the path in 1/Angstrom; each side is one
direction. The value therefore depends on the spacing of the path: the
points must lie in the parabolic part of the band, within some tens of meV
of the edge. A side whose path turns before the third point has no value. The mass of a hole is given positive (the band curves down).

A point where the path jumps, or a degenerate edge (two bands touching),
is handled as it is: the band index of the edge is followed, which at a
degeneracy is the upper (VBM) or lower (CBM) of the touching bands.
"""

import math

#: hbar^2 / m_e in eV Angstrom^2.
HBAR2_OVER_ME = 7.6199682

#: Points on each side of the edge used for the fit (the edge itself is added).
FIT_POINTS = 2

#: A direction whose fitted points span more than this (eV) is flagged: the
#: path is too coarse for the parabolic part of the band.
NONPARABOLIC_EV = 0.25


#: The path turns where the cosine between two steps is below this.
_STRAIGHT = 0.999


def _turns(first, step):
    """Whether *step* points another way than *first*."""
    dot = sum(a * b for a, b in zip(first, step))
    return dot < _STRAIGHT * math.hypot(*first) * math.hypot(*step)


def _kdist(a, b, scale):
    return math.dist(a, b) * scale


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def _side(kpoints, values, edge, step, jumps, scale):
    """[(d, E)] from the edge point along the path in direction *step* (+1 / -1)."""
    out = [(0.0, values[edge])]
    d = 0.0
    i = edge
    first = None
    while len(out) <= FIT_POINTS:
        j = i + step
        if j < 0 or j >= len(kpoints):
            break
        # A jump lies between point p and p + 1 when p is in *jumps*.
        if min(i, j) in jumps:
            break
        gap = _kdist(kpoints[i], kpoints[j], scale)
        if gap < 1e-9:  # a repeated point (end of one segment, start of the next)
            i = j
            continue
        # A corner: past it the curvature is that of another direction.
        vector = [b - a for a, b in zip(kpoints[i], kpoints[j])]
        if first is None:
            first = vector
        elif _turns(first, vector):
            break
        d += gap
        out.append((d, values[j]))
        i = j
    return out


def _fit(points):
    """(c2, spread) of E = c0 + c1 d + c2 d^2 through *points*; None if under 3."""
    if len(points) < 3:
        return None
    # Normal equations of the 3-parameter least squares, solved by Cramer's rule.
    s = [sum(d**p for d, _e in points) for p in range(5)]
    t = [sum(e * d**p for d, e in points) for p in range(3)]
    m = [[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]]

    def det(a):
        return (
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        )

    full = det(m)
    if abs(full) < 1e-30:
        return None
    m2 = [row[:2] + [t[i]] for i, row in enumerate(m)]
    energies = [e for _d, e in points]
    return det(m2) / full, max(energies) - min(energies)


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def edge_masses(kpoints, band_values, edge, scale, jumps=(), hole=False):
    """[{"direction": +1/-1, "mass": m*/m_e, "points", "spread_ev", "to_index",
    "reliable"}] at one edge.

    *kpoints* are Cartesian, *scale* turns their unit into 1/Angstrom.
    """
    out = []
    for step in (-1, 1):
        points = _side(kpoints, band_values, edge, step, set(jumps), scale)
        fit = _fit(points)
        if fit is None:
            continue
        c2, spread = fit
        curvature = 2.0 * c2
        if abs(curvature) < 1e-9:
            mass = math.inf
        else:
            mass = HBAR2_OVER_ME / curvature
            if hole:
                mass = -mass
        out.append(
            {
                "direction": step,
                "mass": mass,
                "points": len(points),
                "spread_ev": spread,
                "to_index": edge + step * (len(points) - 1),
                # A negative mass: the band is not at its extremum along this
                # direction (the true edge lies between two path points).
                "reliable": 0 < mass < math.inf and spread <= NONPARABOLIC_EV,
            }
        )
    return out


#: Bands within this of the edge energy at the edge k point touch there (eV);
#: vasprun.xml prints eigenvalues to 0.1 meV.
DEGENERATE_EV = 1e-3


def _edge_band(per_k, k_index, band, hole):
    """The band followed at an edge, and how many bands touch there.

    Where bands touch at the edge (the VBM of a cubic semiconductor at Gamma)
    the band that stays outermost is followed: the highest valence band (the
    heavy hole) at the VBM, the lowest conduction band at the CBM. The gap
    search returns either of the touching bands, depending on its method.
    """
    row = per_k[k_index]
    energy = row[band]
    touching = [i for i, e in enumerate(row) if abs(e - energy) <= DEGENERATE_EV]
    return (max(touching) if hole else min(touching)), len(touching)


def masses(data, view, jumps=()):  # pylint: disable=too-many-locals
    """Effective masses at the VBM and CBM found along the band path *view*.

    *view* is the bands dict drawn as the path (``path_view`` or the
    KPOINTS_OPT set), with k points in 2 pi / alat; the edges are those of
    the path itself, which for a path through the true extrema are the
    run's. Returns {"vbm": [...], "cbm": [...], "gap": band_gap of the
    path, "degenerate": {"vbm": n, "cbm": n} bands touching at the edge}
    (see ``edge_masses`` and ``_edge_band``), or None for a metal, no path
    or no lattice.
    """
    from .bandgap import band_gap  # pylint: disable=import-outside-toplevel

    gap = band_gap(dict(data, bands=view))
    if not gap or gap.get("metal") or not gap.get("vbm") or not gap.get("cbm"):
        return None
    alat_bohr = data.get("alat_bohr")
    if not alat_bohr:
        return None
    alat = alat_bohr * 0.529177210903
    scale = 2.0 * math.pi / alat
    kpoints = view["kpoints"]
    if len(kpoints) < 3:
        return None
    out = {"gap": gap, "degenerate": {}}
    for key, hole in (("vbm", True), ("cbm", False)):
        edge = gap[key]
        per_k = view["eigenvalues"].get(edge["channel"])
        if not per_k or edge["k_index"] >= len(per_k):
            return None
        index, out["degenerate"][key] = _edge_band(
            per_k, edge["k_index"], edge["band"], hole
        )
        band = [row[index] for row in per_k]
        out[key] = edge_masses(kpoints, band, edge["k_index"], scale, jumps, hole)
    return out
