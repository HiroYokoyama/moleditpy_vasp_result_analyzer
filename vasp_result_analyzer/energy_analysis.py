"""Energy terms: the last electronic step's terms in vasprun.xml.

Shown as the Energy Terms tab of the Properties window. VASP writes them in
eV (Ewald, Hartree and xc double counting, PAW double counting, the entropy
term -TS, the band energy, the atomic reference energy); the parser keeps
them in Ry and the tab shows Ry and eV.
"""

from .constants import RY_TO_EV


def energy_rows(data):
    """[term, Ry, eV] rows, with the total energy last; empty when none printed."""
    rows = []
    for c in data.get("energy_components") or []:
        value = c["value"]
        rows.append([c["label"], f"{value:.8f}", f"{value * RY_TO_EV:.6f}"])
    total = data.get("final_energy_ry")
    if rows and total is not None:
        rows.append(["Total energy", f"{total:.8f}", f"{total * RY_TO_EV:.6f}"])
    return rows
