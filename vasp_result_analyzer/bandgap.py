"""Band gap and band edges from the eigenvalues in vasprun.xml (no Qt).

Which bands are occupied comes from, in order:

1. the Fermi energy of a self-consistent run: below it is occupied, and a
   band with eigenvalues on both sides of it makes the run metallic;
2. the number of electrons (each spin's, where NUPDOWN fixes the moment and
   only one of the two Fermi energies is known; else a spin-unpolarized run
   with no Fermi energy, as
   a non-SCF run with ICHARG >= 10 has: its E-fermi was bisected again on its
   own k points, a path's spacing in line mode, and is not the Fermi level):
   the lowest N/2 bands, or N bands in a noncollinear run;
3. the E-fermi of such a non-SCF run, which still lies in the gap of an
   insulator and inside the bands of a metal.

The gap is only as good as the k points: a ``bands`` path or an SCF grid may
miss the true band edges, which is why the k point of each edge is given.
"""

import math

#: Eigenvalues within this of the reference level count as at it (eV).
_TOLERANCE = 1e-4
#: Gaps of two spin channels closer than this are the same one (eV): the
#: eigenvalues are printed with four decimals.
_SPIN_TIE = 1e-3


def _finite(value):
    return value is not None and math.isfinite(value)


def _channels(data):
    bands = data.get("bands") or {}
    return {
        channel: per_k
        for channel, per_k in (bands.get("eigenvalues") or {}).items()
        if per_k
    }


def _electrons(data):
    for label, value in data.get("settings") or []:
        if label == "Electrons":
            try:
                return float(value)
            except (TypeError, ValueError):
                return None
    return None


def _references(data, channels):
    """{channel: level (eV)} below which bands are occupied, or {}."""
    if data.get("fermi_of_one_spin"):
        return {}
    fermi = data.get("fermi_energy_ev")
    if fermi is not None and math.isfinite(fermi):
        return {channel: fermi for channel in channels}
    both = data.get("fermi_energies_ev") or []
    if len(both) == 2 and all(v is not None and math.isfinite(v) for v in both):
        return {"up": both[0], "down": both[1], "none": max(both)}
    return {}


#: The method name of a gap found with the E-fermi of a non-SCF run.
NSCF_FERMI = "E-fermi of this non-SCF run"


def _occupied_count(data, channels):
    """{channel: occupied bands per k point} from the electron count, or None."""
    electrons = _electrons(data)
    if electrons is None:
        return None
    if set(channels) == {"none"}:
        counts = {"none": electrons / (1 if data.get("noncollinear") else 2)}
    elif data.get("fermi_of_one_spin"):
        moment = data["parameters"]["NUPDOWN"]
        counts = {"up": (electrons + moment) / 2, "down": (electrons - moment) / 2}
    else:
        return None  # spin-polarized: the split between spins is not printed
    if any(abs(count - round(count)) > 1e-6 for count in counts.values()):
        return None  # half-filled band: a metal, which needs smearing
    return {channel: int(round(count)) for channel, count in counts.items()}


#: The method name of a gap found with the bands filled on the SCF's k points.
MESH_COUNT = "bands filled on the weighted k points"


def filled_on_mesh(data):
    """{channel: bands below the Fermi energy at every k point with a weight}.

    Only for a run whose band path is not part of the k points that gave the
    Fermi energy (weight-0 points, KPOINTS_OPT). That energy is then anywhere
    in the gap of the mesh, so the path's VBM may lie above it, or its CBM
    below. A channel with a band crossing it on the mesh is left out.
    """
    path = set(data.get("band_path_indices") or [])
    if not path and not data.get("bands_kpoints_opt"):
        return {}
    channels = _channels(data)
    references = _references(data, channels)
    if not references:
        return {}
    electrons = _occupied_count(data, channels) or {}
    out = {}
    for channel, per_k in channels.items():
        counts = {
            sum(e <= references[channel] + _TOLERANCE for e in values)
            for k, values in enumerate(per_k)
            if k not in path
        }
        if len(counts) == 1:
            count = counts.pop()
            if count and electrons.get(channel, count) == count:
                out[channel] = count
    return out


def _highest(edges):
    """The edge (energy, k index, band index) of highest energy, or None."""
    # Of touching bands the top one: "band 4" of silicon, not 2.
    return max(edges, key=lambda e: (e[0], e[2])) if edges else None


def _lowest(edges):
    """The edge (energy, k index, band index) of lowest energy, or None."""
    return min(edges, key=lambda e: e[0]) if edges else None


def _edges_by_level(per_k, level):
    """(vbm, cbm, crossing) with each edge (energy, k index, band index) or None."""
    tops, bottoms = [], []
    crossing = False
    n_bands = min((len(v) for v in per_k), default=0)
    for band in range(n_bands):
        values = [
            (per_k[k][band], k) for k in range(len(per_k)) if math.isfinite(per_k[k][band])
        ]
        below = [(e, k, band) for e, k in values if e <= level + _TOLERANCE]
        above = [(e, k, band) for e, k in values if e > level + _TOLERANCE]
        crossing = crossing or bool(below and above)
        if below:
            tops.append(_highest(below))
        if above:
            bottoms.append(_lowest(above))
    return _highest(tops), _lowest(bottoms), crossing


def _edges_by_count(per_k, occupied):
    """(vbm, cbm, overlap) with the lowest *occupied* bands filled."""
    tops, bottoms = [], []
    for k, values in enumerate(per_k):
        if 0 < occupied <= len(values) and math.isfinite(values[occupied - 1]):
            tops.append((values[occupied - 1], k, occupied - 1))
        if occupied < len(values) and math.isfinite(values[occupied]):
            bottoms.append((values[occupied], k, occupied))
    vbm, cbm = _highest(tops), _lowest(bottoms)
    if vbm is None or cbm is None:
        return vbm, cbm, False
    # pylint: disable-next=unsubscriptable-object
    overlap = cbm[0] < vbm[0] - _TOLERANCE
    return vbm, cbm, overlap


def _smallest_direct(per_k, vbm_band, cbm_band, level=None):
    """(gap, k index) of the smallest gap at one k point, or None."""
    gaps = []
    for k, values in enumerate(per_k):
        if level is None:
            if cbm_band >= len(values):
                continue
            top, bottom = values[vbm_band], values[cbm_band]
        else:
            low = [e for e in values if e <= level + _TOLERANCE]
            high = [e for e in values if e > level + _TOLERANCE]
            if not low or not high:
                continue
            top, bottom = max(low), min(high)
        if math.isfinite(bottom - top):
            gaps.append((bottom - top, k))
    return min(gaps, key=lambda g: g[0]) if gaps else None


def band_gap(data):
    """The band gap of the run, or None when the occupations cannot be told.

    Returns a dict:

    - ``metal``: True when a band crosses the occupation level;
    - ``gap``: CBM - VBM in eV over every channel (None for a metal or with
      no empty band computed);
    - ``direct``: whether the VBM and CBM are at the same k point and spin;
    - ``spin_flip``: whether the VBM and CBM are in different spin channels;
    - ``vbm`` / ``cbm``: {"energy", "k_index", "band", "channel"};
    - ``direct_gap``: {"gap", "k_index", "channel"}, the smallest gap at one
      k point within one spin channel;
    - ``channels``: per spin channel, the same keys without ``channels``;
    - ``method``: "Fermi energy", "electron count", MESH_COUNT or NSCF_FERMI.
    """
    channels = _channels(data)
    if not channels:
        return None
    references = _references(data, channels)
    occupied = None
    if references:
        method = "Fermi energy"
    else:
        occupied = _occupied_count(data, channels)
        if occupied is not None:
            method = "electron count"
        elif _finite(data.get("nscf_fermi_energy_ev")):
            references = dict.fromkeys(channels, data["nscf_fermi_energy_ev"])
            method = NSCF_FERMI
        else:
            return None
    result = {"method": method, "channels": {}}
    for channel, per_k in channels.items():
        if occupied is not None:
            vbm, cbm, crossing = _edges_by_count(per_k, occupied[channel])
        else:
            vbm, cbm, crossing = _edges_by_level(per_k, references[channel])
        level = references.get(channel)
        filled = (data.get("filled_on_mesh") or {}).get(channel)
        if crossing and level is not None and filled:
            # The Fermi energy is the mesh's; the path only passes it.
            vbm, cbm, crossing = _edges_by_count(per_k, filled)
            level = None
            result["method"] = MESH_COUNT
        result["channels"][channel] = _summary(channel, per_k, vbm, cbm, crossing, level)
    _overall(result)
    return result


def _edge(channel, edge):
    if edge is None:
        return None
    energy, k, band = edge
    return {"energy": energy, "k_index": k, "band": band, "channel": channel}


# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def _summary(channel, per_k, vbm, cbm, crossing, level):
    out = {
        "metal": crossing,
        "vbm": _edge(channel, vbm),
        "cbm": _edge(channel, cbm),
        "gap": None,
        "direct": False,
        "direct_gap": None,
    }
    if crossing or vbm is None or cbm is None:
        return out
    out["gap"] = max(0.0, cbm[0] - vbm[0])
    out["direct"] = vbm[1] == cbm[1]
    direct = _smallest_direct(per_k, vbm[2], cbm[2], level)
    if direct:
        out["direct_gap"] = {"gap": direct[0], "k_index": direct[1], "channel": channel}
    return out


def _settle_spin_tie(result):
    """Take both edges from one spin channel when the other is no better.

    The channels of a non-magnetic or antiferromagnetic run are degenerate,
    and the last printed digit alone would put the VBM in one and the CBM in
    the other: a "spin-flip" gap that is only rounding.
    """
    if result["vbm"]["channel"] == result["cbm"]["channel"]:
        return
    own = [p for p in result["channels"].values() if p["gap"] is not None]
    best = min(own, key=lambda p: p["gap"], default=None)
    if best is not None and best["gap"] <= result["gap"] + _SPIN_TIE:
        for key in ("vbm", "cbm", "gap"):
            result[key] = best[key]


def _overall(result):
    """The run's edges: the highest VBM and lowest CBM over every channel."""
    parts = list(result["channels"].values())
    result["metal"] = any(p["metal"] for p in parts)
    vbms = [p["vbm"] for p in parts if p["vbm"]]
    cbms = [p["cbm"] for p in parts if p["cbm"]]
    result["vbm"] = max(vbms, key=lambda e: e["energy"]) if vbms else None
    result["cbm"] = min(cbms, key=lambda e: e["energy"]) if cbms else None
    result["gap"] = None
    result["direct"] = False
    result["spin_flip"] = False
    result["direct_gap"] = None
    if result["metal"] or not result["vbm"] or not result["cbm"]:
        return
    if result["cbm"]["energy"] < result["vbm"]["energy"] - _TOLERANCE:
        result["metal"] = True
        return
    result["gap"] = max(0.0, result["cbm"]["energy"] - result["vbm"]["energy"])
    _settle_spin_tie(result)
    result["spin_flip"] = result["vbm"]["channel"] != result["cbm"]["channel"]
    result["direct"] = (
        not result["spin_flip"]
        and result["vbm"]["k_index"] == result["cbm"]["k_index"]
    )
    # An optical transition keeps the spin: the smallest gap within one channel.
    directs = [p["direct_gap"] for p in parts if p["direct_gap"]]
    if directs:
        result["direct_gap"] = min(directs, key=lambda d: d["gap"])


def gap_kind(result):
    """"direct", "indirect" or "spin-flip" (VBM and CBM in different spin channels)."""
    if result.get("spin_flip"):
        return "spin-flip"
    return "direct" if result.get("direct") else "indirect"


def metal_text(result):
    """Why the run counts as a metal, for the gap rows and the Bands window."""
    if result.get("method") in ("electron count", MESH_COUNT):
        return "none: the occupied and empty bands overlap (metal)"
    if result.get("method") == NSCF_FERMI:
        return f"none: bands cross the {NSCF_FERMI} (metal)"
    return "none: bands cross the Fermi energy (metal)"


def kpoint_text(data, k_index):
    """The k point's coordinates in 2pi/alat, as text."""
    kpoints = (data.get("bands") or {}).get("kpoints") or []
    if 0 <= k_index < len(kpoints):
        return "(" + ", ".join(f"{v:.4f}" for v in kpoints[k_index]) + ")"
    return f"k point {k_index + 1}"


def gap_name(data):
    """"Band gap", or what the eigenvalues of a GW run make it."""
    return "Quasiparticle gap (GW)" if data.get("calculation") == "gw" else "Band gap"


def gap_rows(data):
    """[label, value] rows for the Properties table; empty without a gap to give."""
    result = band_gap(data)
    if not result:
        return []
    name = gap_name(data)
    if result["metal"]:
        return [[name, metal_text(result)]]
    rows = []
    if result["gap"] is None:
        if result["vbm"] and not result["cbm"]:
            rows.append([name, "no empty band computed (raise NBANDS)"])
        return rows
    rows.append([name, f"{result['gap']:.4f} eV ({gap_kind(result)})"])
    for name, key in (("Valence band maximum", "vbm"), ("Conduction band minimum", "cbm")):
        edge = result[key]
        text = (
            f"{edge['energy']:.4f} eV, band {edge['band'] + 1}, "
            f"k = {kpoint_text(data, edge['k_index'])}"
        )
        if edge["channel"] in ("up", "down"):
            text += f", spin {edge['channel']}"
        rows.append([name, text])
    direct = result.get("direct_gap")
    if direct and not result["direct"]:
        label, where = "Smallest direct gap", ""
        if direct.get("channel") in ("up", "down"):
            label, where = "Smallest direct gap (same spin)", f", spin {direct['channel']}"
        at = kpoint_text(data, direct["k_index"])
        rows.append([label, f"{direct['gap']:.4f} eV at k = {at}{where}"])
    if len(result["channels"]) > 1:
        for channel, part in result["channels"].items():
            if part["metal"]:
                value = "none (metallic)"
            elif part["gap"] is None:
                continue
            else:
                value = f"{part['gap']:.4f} eV ({'direct' if part['direct'] else 'indirect'})"
            rows.append([f"Band gap (spin {channel})", value])
    rows.append(["Band gap from", f"the {result['method']}, over the k points computed"])
    return rows
