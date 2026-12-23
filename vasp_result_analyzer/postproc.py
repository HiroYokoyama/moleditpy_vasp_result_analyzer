"""VASP's own post-processing results, read from the parsed vasprun.xml.

Quantum ESPRESSO leaves the projected DOS, phonons and optics to separate
programs (projwfc.x, ph.x, epsilon.x); VASP writes them into vasprun.xml:

* ``<dos><partial>``  the projected DOS (LORBIT >= 10)
* ``<projected>``     the projection of every band on each atom's orbitals
* ``<dynmat>``        the Gamma-point modes of IBRION 5-8, with the Born
                      charges of LEPSILON / LCALCEPS (``born_charges``)
* ``<dielectricfunction>``  the frequency-dependent dielectric function
                      (LOPTICS), or the ionic one of IBRION 7/8 with LEPSILON

Every reader takes the VASPParser after parsing and returns plain lists and
dicts in the shapes the windows of postproc_windows.py draw; nothing here
imports Qt. The readers use the ionic step the parser shows the run by: the
last complete one, or the undisplaced first one of a finite-difference
phonon run (IBRION 5, 6).
"""

import logging
import math

#: THz to cm^-1 and meV.
THZ_TO_CM1 = 33.35641
THZ_TO_MEV = 4.135667
#: sqrt(eV / Angstrom^2 / amu) in THz, for a dynmat without a unit
#: (VASP 5); VASP 6 writes its eigenvalues in THz^2.
VASP_TO_THZ = 15.633302

#: The orbital fields of <partial> and <projected>, by angular momentum.
L_OF_FIELD = {
    "s": "s",
    "p": "p",
    "py": "p",
    "pz": "p",
    "px": "p",
    "d": "d",
    "dxy": "d",
    "dyz": "d",
    "dz2": "d",
    "dxz": "d",
    "x2-y2": "d",
    "dx2": "d",
    "f": "f",
}
L_VALUE = {"s": 0, "p": 1, "d": 2, "f": 3}

KIND_TITLES = {
    "pdos": "Projected DOS (LORBIT)",
    "fatbands": "Fat bands / projections (LORBIT)",
    "modes": "Gamma-point modes (IBRION 5-8)",
    "optics": "Dielectric function (LOPTICS, or ionic of IBRION 7/8)",
}


# --------------------------------------------------------------------------
# Shared helpers


def _floats(element):
    """The numbers of *element*, NaN for a token that is not one (``****``)."""
    out = []
    bad = 0
    for token in (element.text or "").split():
        try:
            out.append(float(token))
        except ValueError:
            out.append(math.nan)
            bad += 1
    if bad:
        logging.warning(
            "vasprun.xml: %d unreadable number(s) in <%s> %r, read as NaN",
            bad,
            element.tag,
            (element.text or "").strip()[:80],
        )
    return out


def _rows(set_element, width):
    """The ``<r>`` rows of *set_element*, each *width* long.

    A row with a different number of numbers (two of VASP's fixed-width
    fields run together on overflow) becomes NaNs, so the rows keep their
    place and the columns of parallel arrays stay aligned.
    """
    rows = []
    for r in set_element.findall("r"):
        values = _floats(r)
        if len(values) != width:
            logging.warning(
                "vasprun.xml: a row of <%s> has %d numbers, not %d; read as NaN",
                set_element.tag,
                len(values),
                width,
            )
            values = [math.nan] * width
        rows.append(values)
    return rows


def _last_calculation(parser):
    """The parser's reference ionic step (see the module docstring), or None."""
    reference = getattr(parser, "reference_calculation", None)
    if callable(reference):
        return reference()
    calculations = getattr(parser, "_calculations", None) or []
    return calculations[-1] if calculations else None


def _calculations_from_reference(parser):
    """Every ionic step, the reference one first, then the latest first."""
    calculations = list(getattr(parser, "_calculations", None) or [])
    first = _last_calculation(parser)
    rest = [c for c in reversed(calculations) if c is not first]
    return ([first] if first is not None else []) + rest


def _fields(array):
    return [(f.text or "").strip() for f in array.findall("field")]


def _l_of(field):
    name = field.strip().lower()
    if name in L_OF_FIELD:
        return L_OF_FIELD[name]
    if name.startswith("f"):
        return "f"
    return name


def _channel_names(parser, n_sets):
    """The DOS channels: up/down for ISPIN = 2; else the total only.

    A noncollinear run writes four sets (total, mx, my, mz); the first is
    the density of states.
    """
    spin = (parser.data.get("parameters") or {}).get("ISPIN") or 1
    if spin == 2 and n_sets >= 2 and not parser.data.get("noncollinear"):
        return ["up", "down"]
    return ["none"]


def _atoms(parser):
    return list(getattr(parser, "_atoms", None) or parser.data.get("atoms") or [])


def _scf_dos(calc):
    """The <dos> of the run's own k points, or None.

    With KPOINTS_OPT, VASP 6 writes the DOS of those k points (often a band
    path) first, marked by its comment.
    """
    for dos in calc.findall("dos"):
        if dos.get("comment") != "kpoints_opt":
            return dos
    return None


def available(parser):
    """[(kind, title)] of what the loaded vasprun.xml holds."""
    calc = _last_calculation(parser)
    if calc is None:
        return []
    out = []
    dos = _scf_dos(calc)
    if dos is not None and dos.find("partial") is not None:
        out.append("pdos")
    if calc.find("projected") is not None:
        out.append("fatbands")
    if _dynmat(parser) is not None:
        out.append("modes")
    if calc.find("dielectricfunction") is not None:
        out.append("optics")
    return [(kind, KIND_TITLES[kind]) for kind in out]


# --------------------------------------------------------------------------
# Projected DOS


def read_pdos(parser):
    """The projected DOS in the shape of postproc_windows.PDOSDialog.

    Returns {"energies", "spin": bool, "total": {channel: [..]},
    "sum": {channel: [..]}, "projections": [{atom, element, wfc, l, j,
    channel: [..]}]}, one projection per atom and angular momentum (the m
    components summed).
    """
    calc = _last_calculation(parser)
    dos = _scf_dos(calc) if calc is not None else None
    if dos is None or dos.find("partial") is None:
        raise ValueError("This vasprun.xml has no projected DOS (set LORBIT)")
    total_sets = dos.find("total/array/set").findall("set")
    channels = _channel_names(parser, len(total_sets))
    energies = []
    total = {}
    total_width = len(_fields(dos.find("total/array")))
    for channel, spin_set in zip(channels, total_sets):
        rows = _rows(spin_set, total_width)
        if not energies:
            energies = [r[0] for r in rows]
        total[channel] = [r[1] for r in rows]
    array = dos.find("partial/array")
    fields = _fields(array)[1:]  # after "energy"
    l_names = [_l_of(f) for f in fields]
    order = list(dict.fromkeys(l_names))
    atoms = _atoms(parser)
    projections = []
    for ion_index, ion in enumerate(array.find("set").findall("set")):
        element = atoms[ion_index] if ion_index < len(atoms) else "X"
        by_l = {l: {} for l in order}
        for channel, spin_set in zip(channels, ion.findall("set")):
            rows = [r[1:] for r in _rows(spin_set, len(fields) + 1)]
            for l in order:
                columns = [i for i, name in enumerate(l_names) if name == l]
                by_l[l][channel] = [sum(row[i] for i in columns) for row in rows]
        for wfc, l in enumerate(order, start=1):
            entry = {
                "atom": ion_index + 1,
                "element": element,
                "wfc": wfc,
                "l": l,
                "j": None,
            }
            entry.update(by_l[l])
            projections.append(entry)
    summed = {
        c: [sum(p[c][i] for p in projections) for i in range(len(energies))]
        for c in channels
    }
    return {
        "energies": energies,
        "spin": channels == ["up", "down"],
        "total": total,
        "sum": summed,
        "projections": projections,
        "fields": fields,
    }


# --------------------------------------------------------------------------
# Fat bands


def read_projections(parser):
    """The band projections in the shape of postproc_windows.FatBandsDialog.

    Returns {"states": {n: (atom, element, wfc, l)}, "kpoints": [..],
    "energies": [[per band] per k], "weights": [[{state: weight} per band]
    per k], "spin": bool, "charges": [(atom, element, total, {l: charge})]}.
    A spin-polarized run lists the spin-up k points, then the spin-down
    ones. The charges are the projections summed over the occupied states,
    with the k-point weights (OUTCAR's "total charge" table).
    """
    calc = _last_calculation(parser)
    projected = calc.find("projected") if calc is not None else None
    if projected is None:
        raise ValueError("This vasprun.xml has no band projections (set LORBIT)")
    array = projected.find("array")
    fields = _fields(array)
    l_names = [_l_of(f) for f in fields]
    order = list(dict.fromkeys(l_names))
    atoms = _atoms(parser)
    spin_sets = array.find("set").findall("set")
    channels = _channel_names(parser, len(spin_sets))
    spin_sets = spin_sets[: len(channels)]
    n_ions = len(atoms)
    states = {}
    for ion in range(n_ions):
        for wfc, l in enumerate(order, start=1):
            states[len(states) + 1] = (ion + 1, atoms[ion], wfc, L_VALUE.get(l, 4))
    eigen = projected.find("eigenvalues/array/set").findall("set")[: len(channels)]
    eig_width = len(_fields(projected.find("eigenvalues/array")))
    data = parser.data
    k_cart = (data.get("bands") or {}).get("kpoints") or []
    k_weights = [kp["weight"] for kp in data.get("kpoint_list") or []]
    energies, weights, kpoints = [], [], []
    charge = [dict.fromkeys(order, 0.0) for _ in range(n_ions)]
    # Unpolarized weights already hold the factor 2 (parse_bands).
    for spin_set, eig_set in zip(spin_sets, eigen):
        for k, (kset, ekset) in enumerate(
            zip(spin_set.findall("set"), eig_set.findall("set"))
        ):
            rows = _rows(ekset, eig_width)
            energies.append([r[0] for r in rows])
            occ = [r[1] if len(r) > 1 else 0.0 for r in rows]
            kpoints.append(k_cart[k] if k < len(k_cart) else [0.0, 0.0, float(k)])
            w_k = k_weights[k] if k < len(k_weights) else 0.0
            per_band = []
            for b, band in enumerate(kset.findall("set")):
                entry = {}
                n = 0
                for ion, values in enumerate(_rows(band, len(fields))[:n_ions]):
                    for l in order:
                        n += 1
                        w = sum(v for v, name in zip(values, l_names) if name == l)
                        entry[n] = w
                        if b < len(occ):
                            charge[ion][l] += w_k * occ[b] * w
                per_band.append(entry)
            weights.append(per_band)
    charges = [
        (ion + 1, atoms[ion], sum(charge[ion].values()), charge[ion])
        for ion in range(n_ions)
    ]
    return {
        "states": states,
        "kpoints": kpoints,
        "energies": energies,
        "weights": weights,
        "spin": channels == ["up", "down"],
        "charges": charges,
    }


def fat_weights(proj, by):
    """{label: [[weight per band] per k]} summed by "element", "atom", "element_l", "atom_l"."""
    l_names = "spdf"
    labels = {}
    for n, (atom, element, _wfc, l_value) in proj["states"].items():
        l_name = l_names[l_value] if l_value < 4 else str(l_value)
        labels[n] = {
            "element": element,
            "atom": f"{element}{atom}",
            "element_l": f"{element} {l_name}",
            "atom_l": f"{element}{atom} {l_name}",
        }[by]
    names = list(dict.fromkeys(labels.values()))
    out = {label: [] for label in names}
    # One pass over each band's states; sum() of each group's list adds the
    # same numbers in the same order (and so rounds) as a per-label scan.
    for per_k in proj["weights"]:
        rows = {label: [] for label in names}
        for band in per_k:
            groups = {label: [] for label in names}
            for s, w in band.items():
                label = labels.get(s)
                if label is not None:
                    groups[label].append(w)
            for label, values in groups.items():
                rows[label].append(sum(values))
        for label in names:
            out[label].append(rows[label])
    return out


def group_pdos(pdos, by):
    """{label: {channel: [..]}} summed by "element", "atom", "element_l" or "atom_l"."""
    groups = {}
    channels = ("up", "down") if pdos["spin"] else ("none",)
    for p in pdos["projections"]:
        if by == "element":
            label = p["element"]
        elif by == "atom":
            label = f"{p['element']}{p['atom']}"
        elif by == "element_l":
            label = f"{p['element']} {p['l']}"
        else:
            label = f"{p['element']}{p['atom']} {p['l']}"
        target = groups.setdefault(
            label, {c: [0.0] * len(pdos["energies"]) for c in channels}
        )
        for c in channels:
            target[c] = [a + b for a, b in zip(target[c], p[c])]
    return groups


# --------------------------------------------------------------------------
# Gamma-point modes


def _dynmat(parser):
    for calc in _calculations_from_reference(parser):
        if calc.find("dynmat") is not None:
            return calc.find("dynmat")
    root = getattr(parser, "root", None)
    return root.find("dynmat") if root is not None else None


def _masses(parser):
    """Mass (amu) of each atom, from atominfo's atom types."""
    root = parser.root
    info = root.find("atominfo") if root is not None else None
    types, masses = [], []
    if info is None:
        return []
    for array in info.findall("array"):
        if array.get("name") == "atoms":
            for rc in array.iter("rc"):
                cells = rc.findall("c")
                if len(cells) > 1:
                    types.append(int((cells[1].text or "0").strip()))
        elif array.get("name") == "atomtypes":
            for rc in array.iter("rc"):
                cells = rc.findall("c")
                if len(cells) > 2:
                    masses.append(float((cells[2].text or "0").strip()))
    return [masses[t - 1] if 0 < t <= len(masses) else 1.0 for t in types]


def _free_components(parser, n_atoms):
    """(atom, axis) of each row of the dynamical matrix.

    Selective dynamics leaves the fixed coordinates out of it.
    """
    free = parser.data.get("free_axes")
    out = []
    for atom in range(n_atoms):
        for axis in range(3):
            if free and atom < len(free) and not free[atom][axis]:
                continue
            out.append((atom, axis))
    return out


def _born_charges(parser):
    for calc in _calculations_from_reference(parser):
        for array in calc.findall("array"):
            if array.get("name") == "born_charges":
                return [
                    [_floats(v) for v in ion.findall("v")]
                    for ion in array.findall("set")
                ]
    return []


def _tensor(parser, name):
    for calc in _calculations_from_reference(parser):
        for varray in calc.findall("varray"):
            if varray.get("name") == name:
                rows = [_floats(v) for v in varray.findall("v")]
                if len(rows) == 3 and all(len(r) == 3 for r in rows):
                    return rows
    return None


def read_modes(parser):
    """The Gamma-point modes in the shape of postproc_windows.ModesDialog.

    Returns {"structure": {"lattice", "alat", "atoms": [(element, xyz)],
    "masses"}, "q": [0, 0, 0], "modes": [{"index", "thz", "cm1", "vector",
    "ir"?}], "epsilon", "epsilon_ion", "unit"}. Modes go from the lowest
    frequency up; an imaginary one has a negative frequency. The vector of
    each mode is its displacement per atom (eigenvector / sqrt(mass)); the
    IR intensity, with Born charges, is sum_a |sum_kb Z*_k,ab u_kb|^2 in
    e^2/amu. "warning" says why the displacements are left out when the
    matrix does not match the structure's free coordinates (else "").
    """
    dynmat = _dynmat(parser)
    if dynmat is None:
        raise ValueError("This vasprun.xml has no dynamical matrix (IBRION 5-8)")
    unit = ""
    eigenvalues, vectors = [], []
    for child in dynmat:
        name = child.get("name")
        if child.tag == "i" and name == "unit":
            unit = (child.text or "").strip()
        elif child.tag == "v" and name == "eigenvalues":
            eigenvalues = _floats(child)
        elif child.tag == "varray" and name == "eigenvectors":
            vectors = [_floats(v) for v in child.findall("v")]
    data = parser.data
    atoms = list(data.get("atoms") or [])
    coords = list(data.get("coords") or [])
    masses = _masses(parser)
    rows = _free_components(parser, len(atoms))
    warning = ""
    if len(rows) != len(eigenvalues):
        if len(eigenvalues) == 3 * len(atoms):
            # The matrix covers every atom although selective dynamics fixes some.
            rows = [(a, x) for a in range(len(atoms)) for x in range(3)]
        else:
            warning = (
                f"The dynamical matrix has {len(eigenvalues)} rows, but the "
                f"structure has {len(rows)} free coordinates: which atom moves in "
                "each mode is unknown, so no displacements or IR intensities are shown"
            )
            logging.warning("vasprun.xml modes: %s", warning)
            rows = []
    born = _born_charges(parser) if rows else []
    factor = 1.0 if "THz" in unit else VASP_TO_THZ
    modes = []
    for value, vector in zip(eigenvalues, vectors):
        # Negative eigenvalues are real modes (VASP diagonalizes -D).
        thz = math.sqrt(abs(value)) * factor * (1.0 if value <= 0 else -1.0)
        displacement = [[0j, 0j, 0j] for _ in atoms]
        for (atom, axis), e in zip(rows, vector):
            mass = masses[atom] if atom < len(masses) else 1.0
            displacement[atom][axis] = complex(e / math.sqrt(mass), 0.0)
        mode = {
            "thz": thz,
            "cm1": thz * THZ_TO_CM1,
            "mev": thz * THZ_TO_MEV,
            "vector": displacement,
        }
        if len(born) == len(atoms):
            dipole = [
                sum(
                    born[k][a][b] * displacement[k][b].real
                    for k in range(len(atoms))
                    for b in range(3)
                )
                for a in range(3)
            ]
            mode["ir"] = sum(d * d for d in dipole)
        modes.append(mode)
    modes.sort(key=lambda m: m["thz"])
    for n, mode in enumerate(modes, start=1):
        mode["index"] = n
    structure = {
        "lattice": data.get("lattice") or None,
        "alat": 1.0,
        "atoms": list(zip(atoms, coords)),
        "masses": masses,
    }
    return {
        "structure": structure,
        "q": [0.0, 0.0, 0.0],
        "modes": modes,
        "epsilon": _tensor(parser, "epsilon"),
        "epsilon_ion": _tensor(parser, "epsilon_ion"),
        "unit": unit or "eV/Angstrom^2/amu",
        "warning": warning,
    }


def displacements(mode):
    """Displacement of each atom (complex x, y, z), the largest scaled to 1."""
    largest = max(
        (math.sqrt(sum(abs(c) ** 2 for c in d)) for d in mode["vector"]), default=0.0
    )
    scale = 1.0 / largest if largest > 0 else 0.0
    return [[c * scale for c in d] for d in mode["vector"]]


def supercell_translations(lattice, repeats):
    """The lattice vectors (Angstrom) of an a x b x c block of cells."""
    out = []
    for i in range(repeats[0]):
        for j in range(repeats[1]):
            for k in range(repeats[2]):
                out.append(
                    [
                        i * lattice[0][c] + j * lattice[1][c] + k * lattice[2][c]
                        for c in range(3)
                    ]
                )
    return out


def mode_frame(structure, mode, q, phase, amplitude, repeats=(1, 1, 1)):
    """(elements, coords, lattice) of the structure moved along *mode*.

    The atom of a cell at R moves by amplitude * Re(u exp(i(2 pi q.R/alat + phase))).
    VASP's modes are at Gamma (q = 0): every cell moves alike. *amplitude*
    is in Angstrom, *phase* in radians.
    """
    lattice = structure["lattice"] or [[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]]
    if not structure["lattice"]:
        repeats = (1, 1, 1)
    shifts = displacements(mode)
    shifts += [[0j, 0j, 0j]] * (len(structure["atoms"]) - len(shifts))
    alat = structure["alat"] or 1.0
    elements, coords = [], []
    for t in supercell_translations(lattice, repeats):
        arg = 2 * math.pi * sum(qc * tc for qc, tc in zip(q, t)) / alat + phase
        factor = complex(math.cos(arg), math.sin(arg))
        for (element, pos), u in zip(structure["atoms"], shifts):
            elements.append(element)
            coords.append(
                [pos[c] + t[c] + amplitude * (u[c] * factor).real for c in range(3)]
            )
    big = (
        [[v * n for v in row] for row, n in zip(lattice, repeats)]
        if structure["lattice"]
        else []
    )
    return elements, coords, big


def lorentzian_spectrum(xs, centres, heights, width):
    """Sum of Lorentzians (FWHM *width*) with peak *heights* at *centres*."""
    half = width / 2.0
    return [
        sum(
            h * half * half / ((x - c) ** 2 + half * half)
            for c, h in zip(centres, heights)
        )
        for x in xs
    ]


# --------------------------------------------------------------------------
# Dielectric function


EPS_QUANTITIES = (
    ("epsr", "Re ε"),
    ("epsi", "Im ε"),
    ("eels", "EELS"),
)
_AXES = ("x", "y", "z")
#: The x axis of a variant: the electronic functions' energy, and the ionic
#: one's frequency (VASP writes it in 2 pi THz; it is converted to cm^-1).
X_ENERGY = "Energy (eV)"
X_FREQUENCY = "Frequency (cm⁻¹)"
IONIC_NAME = "Ionic ε(ω), lattice only (no ε∞)"
TOTAL_NAME = "Total ε∞ + ionic ε(ω)"


def is_screened_coulomb_label(comment):
    """True for VASP's "screened Coulomb potential" block (ALGO=CHI, GW).

    It holds ε⁻¹ - 1 (W/v - 1 of the head): in si_chi_inverse it is exactly
    1/ε - 1 of the "INVERSE MACROSCOPIC DIELECTRIC TENSOR" block at every
    frequency. That block, despite its name, is ε itself (15.35 at 0 eV for
    Si), the macroscopic ε got by inverting the microscopic matrix.
    """
    return "SCREENED COULOMB" in (comment or "").upper()


def _follows_dielectric_ion(children, pos):
    """True when the element before *children[pos]* is the dielectric_ion tensor.

    IBRION 7/8 with LEPSILON writes the ionic dielectric function, without a
    comment, right after that tensor.
    """
    if pos == 0:
        return False
    before = children[pos - 1]
    return before.tag == "varray" and before.get("name") == "dielectric_ion"


def _read_part(block, tag):
    """{"energies", "components"} of the <real> or <imag> part, or None."""
    array = block.find(f"{tag}/array")
    if array is None:
        return None
    fields = _fields(array)
    rows = _rows(array.find("set"), len(fields))
    index = {f: i for i, f in enumerate(fields)}
    comps = {
        axis: [r[index[axis * 2]] for r in rows] for axis in _AXES if axis * 2 in index
    }
    return {"energies": [r[0] for r in rows], "components": comps}


def _loss(re_part, im_part):
    """Im(-1/ε) = ε2 / (ε1² + ε2²) point by point; NaN where an input is NaN."""
    out = []
    for a, b in zip(re_part, im_part):
        norm = a * a + b * b
        if math.isnan(norm):
            out.append(math.nan)
        else:
            out.append(b / norm if norm > 0 else 0.0)
    return out


def _with_eels(entry, name):
    """Add the EELS of *entry*'s Re and Im parts, when their energies agree."""
    re_part, im_part = entry.get("epsr"), entry.get("epsi")
    if re_part is None or im_part is None:
        return
    e_re, e_im = re_part["energies"], im_part["energies"]
    if len(e_re) != len(e_im):
        logging.warning(
            "vasprun.xml: the dielectric function %r has %d real and %d imaginary "
            "rows; no EELS is built from it",
            name,
            len(e_re),
            len(e_im),
        )
        return
    energies = [b if math.isnan(a) else a for a, b in zip(e_re, e_im)]
    comps = {
        axis: _loss(values, im_part["components"].get(axis, []))
        for axis, values in re_part["components"].items()
    }
    entry["eels"] = {
        "energies": energies,
        "components": comps,
        "x_label": re_part["x_label"],
    }


def _ionic_variants(parts, eps_inf):
    """The ionic function on a cm^-1 axis, and ε∞ + it when ε∞ is known."""
    to_cm1 = THZ_TO_CM1 / (2 * math.pi)
    ionic = {}
    for key, part in parts.items():
        ionic[key] = {
            "energies": [x * to_cm1 for x in part["energies"]],
            "components": part["components"],
            "x_label": X_FREQUENCY,
        }
    out = {IONIC_NAME: ionic}
    if eps_inf and "epsr" in ionic and "epsi" in ionic:
        total = {
            "epsr": {
                "energies": ionic["epsr"]["energies"],
                "components": {
                    axis: [
                        v + eps_inf[_AXES.index(axis)][_AXES.index(axis)]
                        for v in values
                    ]
                    for axis, values in ionic["epsr"]["components"].items()
                },
                "x_label": X_FREQUENCY,
            },
            "epsi": ionic["epsi"],
        }
        _with_eels(total, TOTAL_NAME)
        out[TOTAL_NAME] = total
    return out


def read_optics(parser):
    """{variant: {quantity: {"energies", "components": {axis: [..]}, "x_label"}}}.

    One variant per ``<dielectricfunction>``. VASP 6's LOPTICS writes a
    "density-density" and a "current-current" one; VASP 5 writes them with
    no label, and they are named by their place ("Unlabelled block 1", "2").
    The unlabelled block that follows the dielectric_ion tensor (IBRION 7/8
    with LEPSILON) is the ionic ε(ω) on an angular-frequency axis (2 pi THz):
    it becomes the variant IONIC_NAME in cm^-1, without EELS, and with the
    ``epsilon`` tensor also the variant TOTAL_NAME, ε∞ + ionic ε(ω), with its
    EELS. VASP's "screened Coulomb potential" block (ALGO=CHI and the GW
    algorithms) holds ε⁻¹ - 1: its parts carry "inverse" and "minus_one" and
    get no EELS; its "INVERSE MACROSCOPIC ..." block is ε and is read as any
    other. The components are the diagonal (xx, yy, zz); EELS is
    Im(-1/ε) of each. "energies" holds the x values in the unit of "x_label".
    """
    calc = _last_calculation(parser)
    children = list(calc) if calc is not None else []
    blocks = [
        (pos, child)
        for pos, child in enumerate(children)
        if child.tag == "dielectricfunction"
    ]
    if not blocks:
        raise ValueError("This vasprun.xml has no dielectric function (LOPTICS)")
    unlabelled = [
        pos
        for pos, block in blocks
        if not (block.get("comment") or "").strip()
        and not _follows_dielectric_ion(children, pos)
    ]
    out = {}
    for pos, block in blocks:
        parts = {}
        for key, tag in (("epsr", "real"), ("epsi", "imag")):
            part = _read_part(block, tag)
            if part is not None:
                part["x_label"] = X_ENERGY
                parts[key] = part
        if not parts:
            continue
        comment = (block.get("comment") or "").strip()
        if not comment and _follows_dielectric_ion(children, pos):
            variants = _ionic_variants(parts, _tensor(parser, "epsilon"))
        else:
            if comment:
                name = comment
            elif len(unlabelled) == 1:
                name = "Unlabelled block"
            else:
                name = f"Unlabelled block {unlabelled.index(pos) + 1}"
            if is_screened_coulomb_label(comment):
                # ε⁻¹ - 1, so Im(-1/x) of it would not be the loss.
                for part in parts.values():
                    part["inverse"] = True
                    part["minus_one"] = True
            else:
                _with_eels(parts, name)
            variants = {name: parts}
        for name, entry in variants.items():
            key, n = name, 2
            while key in out:
                key = f"{name} ({n})"
                n += 1
            out[key] = entry
    if not out:
        raise ValueError("The dielectric function in this vasprun.xml is empty")
    return out
