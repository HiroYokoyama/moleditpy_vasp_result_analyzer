"""Energy terms: the last electronic step's terms in vasprun.xml.

Shown as the Energy Terms tab of the Properties window. VASP writes them in
eV (Ewald, Hartree and xc double counting, PAW double counting, the entropy
term -TS, the band energy, the atomic reference energy); the parser keeps
them in Ry and the tab shows Ry and eV, each named as OUTCAR names it with
the vasprun.xml key beside it.
"""

from .constants import RY_TO_EV

# vasprun.xml <energy> keys -> OUTCAR's names for the same terms.
TERM_NAMES = {
    "alphaZ": "alpha Z (PSCENC)",
    "ewald": "Ewald energy (TEWEN)",
    "hartreedc": "-Hartree energy (DENC)",
    "XCdc": "-V(xc)+E(xc) (XCENC)",
    "pawpsdc": "PAW double counting, pseudo part",
    "pawaedc": "PAW double counting, all-electron part",
    "eentropy": "Entropy term -TS (EENTRO)",
    "bandstr": "Eigenvalues (EBANDS)",
    "atom": "Atomic energy (EATOM)",
    "e_fr_energy": "Free energy F (TOTEN)",
    "e_wo_entrp": "Energy without entropy",
    "e_0_energy": "Energy (σ→0)",
    "PV": "Pressure times volume (PSTRESS)",
}


def term_label(key):
    """The readable name of a vasprun.xml energy key, with the key in brackets."""
    name = TERM_NAMES.get(key)
    return f"{name} [{key}]" if name else key


#: Terms VASP adds to the ionic step's energy, after the electronic steps.
_IONIC_TERMS = ("Edisp", "Ionic-step energy not in the SCF terms")
_TOTALS = ("e_fr_energy", "e_wo_entrp", "e_0_energy")


def _ionic_part(data):
    """What the ionic step's energy has beyond the electronic steps' (Ry), or None."""
    for c in data.get("energy_components") or []:
        if c["label"] in _IONIC_TERMS:
            return c["value"]
    return None


def energy_rows(data):
    """[term, Ry, eV] rows; F of the ionic step is added when the terms lack it."""
    rows = []
    keys = set()
    beyond = _ionic_part(data)
    for c in data.get("energy_components") or []:
        value = c["value"]
        label = term_label(c["label"])
        if beyond is not None and c["label"] in _TOTALS:
            label += ", SCF only"
        else:
            keys.add(c["label"])
        rows.append([label, f"{value:.8f}", f"{value * RY_TO_EV:.6f}"])
    total = data.get("final_energy_ry")
    pv = data.get("pv_ry")
    if rows and total is not None and pv is not None:
        rows.append(["Enthalpy F + PV", f"{total:.8f}", f"{total * RY_TO_EV:.6f}"])
        total -= pv
    if rows and total is not None and "e_fr_energy" not in keys:
        rows.append(
            [term_label("e_fr_energy"), f"{total:.8f}", f"{total * RY_TO_EV:.6f}"]
        )
    return rows


def sigma0_energy_ry(data):
    """Energy(σ→0) of the last ionic step, Ry, or None when not printed.

    The electronic steps' value, with the van der Waals correction VASP adds
    after them but without the P V of PSTRESS, as OUTCAR's last "energy(sigma->0)" has it.
    """
    for c in data.get("energy_components") or []:
        if c["label"] == "e_0_energy":
            return c["value"] + (_ionic_part(data) or 0.0)
    return None
