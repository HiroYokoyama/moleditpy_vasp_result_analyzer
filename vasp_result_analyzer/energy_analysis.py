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
}


def term_label(key):
    """The readable name of a vasprun.xml energy key, with the key in brackets."""
    name = TERM_NAMES.get(key)
    return f"{name} [{key}]" if name else key


def energy_rows(data):
    """[term, Ry, eV] rows; F of the ionic step is added when the terms lack it."""
    rows = []
    keys = set()
    for c in data.get("energy_components") or []:
        value = c["value"]
        keys.add(c["label"])
        rows.append([term_label(c["label"]), f"{value:.8f}", f"{value * RY_TO_EV:.6f}"])
    total = data.get("final_energy_ry")
    if rows and total is not None and "e_fr_energy" not in keys:
        rows.append(
            [term_label("e_fr_energy"), f"{total:.8f}", f"{total * RY_TO_EV:.6f}"]
        )
    return rows


def sigma0_energy_ry(data):
    """Energy(σ→0) of the last electronic step, Ry, or None when not printed."""
    for c in data.get("energy_components") or []:
        if c["label"] == "e_0_energy":
            return c["value"]
    return None
