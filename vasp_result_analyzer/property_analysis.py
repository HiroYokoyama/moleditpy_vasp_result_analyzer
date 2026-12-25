"""Properties panel: run settings, final values, stress, magnetization, k points, timing.

Copied from the Gaussian Result Analyzer's Properties panel; the rows are the
ones a vasprun.xml has.
"""

from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
)

from .bandgap import gap_rows
from .constants import RY_TO_EV
from .energy_analysis import energy_rows, sigma0_energy_ry
from .symmetry import space_group
from .tables import _make_table


def unconverged_text(data, missed):
    """Which ionic steps used NELM electronic steps without reaching EDIFF."""
    params = data.get("parameters") or {}
    word = "steps" if len(missed) > 1 else "step"
    steps = ", ".join(str(n) for n in missed)
    nelm = params.get("NELM")
    ediff = params.get("EDIFF")
    nelm_text = f"NELM = {nelm}" if nelm is not None else "NELM"
    ediff_text = f"EDIFF = {ediff:g} eV" if isinstance(ediff, float) else "EDIFF"
    return (
        f"ionic {word} {steps}: {nelm_text} electronic steps used "
        f"without reaching {ediff_text}"
    )


def _space_group(data):
    """The space group of the structure shown, when spglib is installed; else None."""
    if data.get("isolated_molecule"):
        return None  # a molecule in a box: the box's group says nothing
    return space_group(data.get("atoms"), data.get("coords"), data.get("lattice"))


def property_rows(data):
    """[label, value] rows for the Properties table."""
    rows = []
    if data.get("version"):
        rows.append(["VASP version", str(data["version"])])
    if data.get("calculation"):
        rows.append(["Calculation", data["calculation"]])
    rows.append(["Status", data.get("termination_status", "")])
    rows.extend([label, value] for label, value in data.get("settings") or [])
    if data.get("symmetry"):
        rows.append(["Symmetry", data["symmetry"]])
    group = _space_group(data)
    if group:
        rows.append(
            [
                "Space group",
                (
                    f"{group['symbol']} (No. {group['number']}, {group['crystal_system']});"
                    " spglib, by element"
                ),
            ]
        )
    final, pv = data.get("final_energy_ry"), data.get("pv_ry")
    if data.get("calculation") == "gw":
        rows.append(["Eigenvalues", "quasiparticle energies of the GW step, not an SCF's"])
    for label, energy in (
        ("Enthalpy F + PV (PSTRESS)", final if pv is not None else None),
        ("Free energy F (TOTEN)", final if pv is None or final is None else final - pv),
        ("Energy (σ→0)", sigma0_energy_ry(data)),
    ):
        if energy is None:
            continue
        text = f"{energy * RY_TO_EV:.6f} eV ({energy:.8f} Ry)"
        if data.get("non_self_consistent"):
            text += "; non-self-consistent (ICHARG >= 10), not a total energy"
        elif data.get("single_diagonalization"):
            text += "; one exact diagonalization (NELM = 1) of the orbitals read in, no SCF"
        rows.append([label, text])
    if data.get("optimized_energy_ry") is not None:
        label = f"Final {data.get('optimized_quantity') or 'energy'}"
        rows.append([label, f"{data['optimized_energy_ry']:.10f} Ry"])
    bfgs = data.get("bfgs")
    if bfgs:
        rows.append(
            ["BFGS steps", f"{bfgs['steps']} ({bfgs['scf_cycles']} SCF cycles)"]
        )
    fermi = data.get("fermi_energy_ev")
    if fermi is not None:
        rows.append(["Fermi energy", f"{fermi:.4f} eV"])
    if data.get("fermi_of_one_spin"):
        text = (
            "NUPDOWN fixes the moment, so each spin has a Fermi energy of its own; "
            "vasprun.xml has only one. The OUTCAR of the run, beside it, has both"
        )
        rows.append(["Fermi energy note", text])
    if data.get("nscf_fermi_energy_ev") is not None:
        text = (
            f"{data['nscf_fermi_energy_ev']:.4f} eV (bisected again on this run's k points;"
            " along a band path not the Fermi level, which the SCF run gives)"
        )
        rows.append(["E-fermi of this non-SCF run", text])
    for spin, value in zip(("up", "down"), data.get("fermi_energies_ev") or []):
        rows.append([f"Fermi energy (spin {spin})", f"{value:.4f} eV"])
    if data.get("homo_ev") is not None:
        rows.append(["Highest occupied level", f"{data['homo_ev']:.4f} eV"])
    if data.get("lumo_ev") is not None:
        rows.append(["Lowest unoccupied level", f"{data['lumo_ev']:.4f} eV"])
    rows.extend(gap_rows(data))
    if data.get("total_force_ev_a") is not None:
        rows.append(
            ["Force norm √ΣF² (all atoms)", f"{data['total_force_ev_a']:.6f} eV/Å"]
        )
    if data.get("pressure_kbar") is not None:
        rows.append(["Pressure", f"{data['pressure_kbar']:.2f} kbar"])
    for axis, row in zip("xyz", data.get("stress_kbar") or []):
        rows.append(
            [
                f"Stress {axis}x {axis}y {axis}z",
                "  ".join(f"{v:9.2f}" for v in row) + " kbar",
            ]
        )
    if data.get("total_magnetization") is not None:
        text = f"{data['total_magnetization']:.2f} Bohr mag/cell"
        vector = data.get("total_magnetization_vector")
        if vector:
            text += " (length of " + " ".join(f"{v:.2f}" for v in vector) + ")"
        rows.append(["Total magnetization", text])
    if data.get("absolute_magnetization") is not None:
        rows.append(
            [
                "Absolute magnetization",
                f"{data['absolute_magnetization']:.2f} Bohr mag/cell",
            ]
        )
    atoms = data.get("atoms") or []
    for site in data.get("site_moments") or []:
        idx = site["atom_idx"]
        name = f"{atoms[idx]}{idx + 1}" if idx < len(atoms) else f"atom {idx + 1}"
        if site.get("vector"):
            moment = (
                f"|m| {site['magnetization']:.4f} ("
                + ", ".join(f"{v:.4f}" for v in site["vector"])
                + ")"
            )
        else:
            moment = f"{site['magnetization']:.4f}"
        # OUTCAR integrates both in a sphere around the atom: Bohr magnetons, electrons.
        rows.append(
            [f"Moment of {name}", f"{moment} Bohr mag (charge {site['charge']:.4f} e)"]
        )
    if data.get("site_moments") and data.get("site_moments_warning"):
        rows.append(["Moments note", data["site_moments_warning"]])
    rows.extend(["Bands note", note] for note in data.get("band_warnings") or [])
    if data.get("force_field_steps"):
        text = f"{data['force_field_steps']} of {len(data['scan_steps'])} (no electronic steps)"
        rows.append(["ML force-field steps", text])
    if data.get("positions_note"):
        rows.append(["Positions note", data["positions_note"]])
    missed = data.get("unconverged_scf") or []
    if missed:
        rows.append(["SCF not converged", unconverged_text(data, missed)])
    unknown = data.get("unknown_scf") or []
    if unknown:
        steps = ", ".join(str(n) for n in unknown)
        text = f"ionic step {steps}: all NELM steps used; needs the run's OUTCAR or OSZICAR"
        rows.append(["SCF convergence unknown", text])
    if data.get("wall_time"):
        rows.append(["Wall time", data["wall_time"]])
    return rows


def kpoint_rows(data):
    """[n, kx, ky, kz, weight] rows of the k-point list (cartesian, 2pi/alat).

    The weight is VASP's (summing to 1), not the one with the spin factor
    that the DOS uses.
    """
    return [
        [n, *(f"{v:.7f}" for v in p["k"]), f"{p.get('vasp_weight', p['weight']):.7f}"]
        for n, p in enumerate(data.get("kpoint_list") or [], start=1)
    ]


def timing_rows(data):
    """[routine, called by, CPU, wall, calls] rows of the timing report."""
    return [
        [
            r["routine"],
            r["group"],
            r["cpu"],
            r["wall"],
            "" if r["calls"] is None else r["calls"],
        ]
        for r in data.get("timing") or []
    ]


class PropertiesDialog(QDialog):
    """Dialog listing the run settings and the scalar results of a VASP run."""

    def __init__(self, parent, data):
        super().__init__(parent)
        self.setWindowTitle("Properties")
        self.resize(560, 560)

        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        rows = property_rows(data)
        if rows:
            tabs.addTab(
                _make_table(["Property", "Value"], rows, weights=[2, 3]), "Summary"
            )
        else:
            tabs.addTab(QLabel("No properties found in this output."), "Summary")
        energy = energy_rows(data)
        if energy:
            tabs.addTab(_make_table(["Term", "Ry", "eV"], energy), "Energy Terms")
        kpoints = kpoint_rows(data)
        if kpoints:
            tabs.addTab(
                _make_table(
                    ["#", "kx (2π/alat)", "ky (2π/alat)", "kz (2π/alat)", "Weight"],
                    kpoints,
                ),
                f"k Points ({len(kpoints)})",
            )
        timing = timing_rows(data)
        if timing:
            tabs.addTab(
                _make_table(["Routine", "Group", "CPU", "Wall", "Calls"], timing),
                "Timing",
            )
        layout.addWidget(tabs)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
