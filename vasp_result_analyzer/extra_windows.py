"""Windows for what sits beside vasprun.xml: volumetric files, elastic constants, NEB.

They are listed in the Post-processing window with the vasprun.xml's own
results, and open from the files in the run's folder.
"""

import logging
import os

from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from . import elastic, extras, neb, postproc_windows, volumetric
from .postproc_windows import PlotDialog, hub_data
from .tables import _make_table
from .utils import get_default_export_path, notify

logger = logging.getLogger(__name__)

#: A vacuum potential that varies more than this (eV) is not a plateau.
FLAT_EV = 0.05


def _folder_of(hub):
    path = getattr(hub, "file_path", "") or ""
    return os.path.dirname(path) if path else ""


def outcar_beside(hub):
    """The OUTCAR beside the hub's vasprun.xml, or ""."""
    return extras.outcar_beside(getattr(hub, "file_path", "") or "")


def available(hub):
    """[(kind, title)] of the extra results found beside the hub's vasprun.xml."""
    return extras.available(getattr(hub, "file_path", "") or "")


# --------------------------------------------------------------------------
# Volumetric data


AXES = (("a (planes of b, c)", 0), ("b (planes of c, a)", 1), ("c (planes of a, b)", 2))


class VolumetricDialog(PlotDialog):  # pylint: disable=too-many-instance-attributes
    """Planar average of a volumetric file, its integral, and the work function of LOCPOT."""

    export_suffix = "_planar"

    def __init__(self, hub, files=None):
        self._files = files
        self.files, self.cache, self.derived, self.vol = [], {}, {}, None
        super().__init__(hub, "Volumetric data", None)

    def build(self, data):
        self.files = self._files or volumetric.files_beside(self.path)
        self.cache = {}
        self.derived = {}
        self.vol = None
        self.combo_file = self.combo(
            "File:", [(os.path.basename(f), f) for f in self.files], self.load_selected
        )
        self.combo_block = self.combo("Block:", [], self.update_plot)
        self.combo_axis = self.combo(
            "Average over planes along:", AXES, self.update_plot
        )
        self.combo_axis.setCurrentIndex(2)
        self.controls.addStretch()
        row = QHBoxLayout()
        for text, slot in (
            ("Difference...", self.make_difference),
            ("AECCAR0 + AECCAR2", self.make_bader_reference),
            ("Export cube...", self.export_cube),
            ("Export as VASP file...", self.export_vasp),
        ):
            button = QPushButton(text)
            button.clicked.connect(slot)
            row.addWidget(button)
            setattr(self, "btn_" + text.split()[0].lower().strip("."), button)
        row.addStretch()
        self.layout_main.insertLayout(1, row)
        self.btn_difference.setToolTip(
            "This file (the whole system) minus the CHGCARs of its parts, chosen "
            "next: the charge moved by bonding. The grids must be the same."
        )
        self.btn_aeccar0.setToolTip(
            "The all-electron density AECCAR0 + AECCAR2, which Bader's program "
            "uses as its reference (chgsum.pl). Export it as a VASP file."
        )
        names = {os.path.basename(f).upper() for f in self.files}
        self.btn_aeccar0.setEnabled({"AECCAR0", "AECCAR2"} <= names)
        self.load_selected()

    # -- loading

    def _read(self, key):
        if key in self.derived:
            return self.derived[key]
        if key not in self.cache:
            self.cache = {key: volumetric.read(key)}  # keep one grid in memory
        return self.cache[key]

    def load_selected(self, *_args):
        """Read the chosen file (or derived grid) and draw it."""
        self.guarded("reading the file", self._load_selected)

    def _load_selected(self):
        key = self.combo_file.currentData()
        # Nothing of the previous file stays: a file that cannot be read must
        # not leave its grid under the new name.
        self.vol = None
        self.table = ([], [])
        self.lbl_info.setText("")
        self.combo_block.blockSignals(True)
        self.combo_block.clear()
        self.combo_block.blockSignals(False)
        if not key:
            self.lbl_info.setText("No volumetric file beside the vasprun.xml.")
            return
        try:
            self.vol = self._read(key)
        except Exception as e:
            self.lbl_info.setText(f"{self.combo_file.currentText()} could not be read: {e}")
            self._update_plot()
            raise
        self.combo_block.blockSignals(True)
        for i, name in enumerate(volumetric.block_names(self.vol)):
            self.combo_block.addItem(name, i)
        self.combo_block.setCurrentIndex(0)
        self.combo_block.blockSignals(False)
        self.update_plot()

    def _add_derived(self, label, vol):
        self.derived[label] = vol
        self.combo_file.addItem(label, label)
        self.combo_file.setCurrentIndex(self.combo_file.count() - 1)
        self.load_selected()

    # -- drawing

    def update_plot(self, *_args):
        """Draw the planar average of the chosen block."""
        self.guarded("drawing", self._update_plot)

    def _update_plot(self):
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        if self.vol is None:
            self.canvas.draw()
            return
        block = self.combo_block.currentData() or 0
        axis = self.combo_axis.currentData()
        axis = 2 if axis is None else axis
        positions, values = volumetric.planar_average(self.vol, axis, block)
        unit = self.vol["unit"]
        name = self.combo_file.currentText()
        ax.plot(positions, values, color="#1f4e9c", label=name)
        z, _height = volumetric.atom_heights(self.vol["structure"], axis)
        for atom_z in z:
            ax.axvline(atom_z, color="#999999", linewidth=0.6, linestyle=":")
        ax.set_xlabel("Position along the plane normal (Å)")
        ax.set_ylabel(f"Planar average ({unit})" if unit else "Planar average")
        ax.grid(True, linestyle="--", alpha=0.4)
        lines = [
            f"{label}: {value}" for label, value in volumetric.summary(self.vol, block)
        ]
        lines.extend(self._potential_lines(ax, axis, block))
        self.lbl_info.setText("; ".join(lines))
        self.table = (
            ["position (Angstrom)", f"planar average ({unit or 'ELF'})"],
            [[float(p) for p in positions], [float(v) for v in values]],
        )
        self.figure.tight_layout()
        self.canvas.draw()

    def _potential_lines(self, ax, axis, block):
        """The vacuum level and work function of a LOCPOT, with what makes them doubtful."""
        if self.vol["kind"] != volumetric.POTENTIAL:
            return []
        levels = volumetric.vacuum_levels(self.vol, axis, block)
        if levels is None:
            return [
                f"No vacuum of {volumetric.MIN_VACUUM:.0f} Å or more along this axis"
            ]
        out = []
        data = hub_data(self.hub)
        same_run = os.path.dirname(self.vol["path"]) == _folder_of(self.hub)
        # With a level for each spin (NUPDOWN), the higher one.
        fermi = data.get("fermi_energy_ev")
        if fermi is None:
            fermi = max(data.get("fermi_energies_ev") or [None])
        fermi = fermi if same_run else None
        for side in ("upper", "lower"):
            ax.axhline(levels[side], color="#c0392b", linewidth=0.8, linestyle="--")
        if abs(levels["upper"] - levels["lower"]) > FLAT_EV:
            out.append(
                f"Vacuum level {levels['upper']:.3f} eV above the slab, "
                f"{levels['lower']:.3f} eV below (a dipole step between them)"
            )
        else:
            out.append(f"Vacuum level {levels['upper']:.3f} eV")
        if fermi is not None:
            if abs(levels["upper"] - levels["lower"]) > FLAT_EV:
                out.append(
                    f"work function {levels['upper'] - fermi:.3f} eV (upper side), "
                    f"{levels['lower'] - fermi:.3f} eV (lower side), E-fermi {fermi:.4f} eV"
                )
            else:
                out.append(
                    f"work function {levels['upper'] - fermi:.3f} eV (E-fermi {fermi:.4f} eV)"
                )
        else:
            out.append("no E-fermi of this run, so no work function")
        if levels["flat"] > FLAT_EV:
            out.append(
                f"WARNING: the potential is not flat in the vacuum (it varies by "
                f"{levels['flat']:.2f} eV): widen the vacuum, or check the run"
            )
        if same_run and data.get("unconverged_scf"):
            out.append(
                "WARNING: the SCF of this run did not converge; the potential is not final"
            )
        return out

    # -- derived grids

    def make_difference(self, *_args):
        """Subtract the CHGCARs of the parts, chosen in a file dialog, from this one."""
        self.guarded("the difference", self._make_difference)

    def _make_difference(self):
        if self.vol is None or self.vol["kind"] != volumetric.CHARGE:
            QMessageBox.information(
                self, "Difference", "Choose the CHGCAR of the whole system first."
            )
            return
        paths, _ = QFileDialog.getOpenFileNames(
            self,
            "CHGCARs of the parts (same cell and grid)",
            os.path.dirname(self.vol["path"]),
            "All Files (*)",
        )
        if not paths:
            return
        parts = [volumetric.read(p, volumetric.CHARGE) for p in paths]
        diff = volumetric.difference(self.vol, *parts)
        label = f"{self.combo_file.currentText()} - " + " - ".join(
            os.path.basename(os.path.dirname(p)) or os.path.basename(p) for p in paths
        )
        self._add_derived(label, diff)

    def make_bader_reference(self, *_args):
        """Add AECCAR0 + AECCAR2 to the list of grids."""
        self.guarded("AECCAR0 + AECCAR2", self._make_bader_reference)

    def _make_bader_reference(self):
        found = {os.path.basename(f).upper(): f for f in self.files}
        total = volumetric.total_charge(
            volumetric.read(found["AECCAR0"]), volumetric.read(found["AECCAR2"])
        )
        self._add_derived("AECCAR0 + AECCAR2", total)

    # -- export

    def _save(self, caption, suffix, extension, pattern, text_of):
        if self.vol is None:
            return
        block = self.combo_block.currentData() or 0
        default = get_default_export_path(
            os.path.join(os.path.dirname(self.vol["path"]), "x"),
            suffix=suffix,
            extension=extension,
        )
        path, _ = QFileDialog.getSaveFileName(self, caption, default, pattern)
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(text_of(self.vol, block))
            notify(self.hub, f"Saved {path}")
        except OSError as e:
            logger.error("Writing %s failed: %s", path, e)
            QMessageBox.critical(self, "Export Error", str(e))

    def export_cube(self, *_args):
        """Save the shown grid as a Gaussian cube file."""
        name = (self.combo_file.currentText().split() or ["grid"])[0]
        self.guarded(
            "exporting the cube file",
            self._save,
            "Export cube",
            "_" + name.lower(),
            ".cube",
            "Gaussian cube (*.cube)",
            volumetric.to_cube_text,
        )

    def export_vasp(self, *_args):
        """Save the shown grid as a VASP volumetric file (CHGCAR form)."""
        self.guarded(
            "exporting the VASP file",
            self._save,
            "Export as VASP volumetric file",
            "_CHGCAR_sum"
            if self.combo_file.currentText().startswith("AECCAR0 +")
            else "_grid",
            ".vasp",
            "All Files (*)",
            volumetric.to_vasp_text,
        )


# --------------------------------------------------------------------------
# Elastic constants


_VOIGT = ("xx", "yy", "zz", "yz", "zx", "xy")
_PART_NAMES = (
    ("total", "Total (clamped ions + ionic relaxation)"),
    ("clamped", "Clamped ions (symmetrized)"),
    ("ionic", "Ionic relaxation contribution"),
)


def moduli_rows(m):
    """[label, value] rows of the moduli dict of elastic.moduli."""

    def gpa(v):
        return "" if v is None else f"{v:.2f} GPa"

    rows = [
        [
            "Bulk modulus K (Voigt / Reuss / Hill)",
            " / ".join(gpa(m[k]) for k in ("K_V", "K_R", "K_VRH")),
        ],
        [
            "Shear modulus G (Voigt / Reuss / Hill)",
            " / ".join(gpa(m[k]) for k in ("G_V", "G_R", "G_VRH")),
        ],
        ["Young's modulus E (Hill)", gpa(m["E"])],
        ["Poisson's ratio (Hill)", "" if m["nu"] is None else f"{m['nu']:.4f}"],
        ["Universal anisotropy A^U", "" if m["A_U"] is None else f"{m['A_U']:.4f}"],
        [
            "Mechanically stable (Born)",
            ("yes" if m["stable"] else "NO")
            + f"; smallest eigenvalue of C {m['eigenvalues'][0]:.2f} GPa",
        ],
    ]
    return rows


class ElasticDialog(QDialog):  # pylint: disable=too-many-instance-attributes
    """The stiffness tensor C_ij (Voigt, GPa) of OUTCAR and the moduli derived from it."""

    def __init__(self, hub, tensors=None, path=None):
        super().__init__(hub)
        self.hub = hub
        self.path = path or outcar_beside(hub)
        self.tensors = (
            tensors if tensors is not None else elastic.read_outcar(self.path)
        )
        if not self.tensors.get("total"):
            raise ValueError("no TOTAL ELASTIC MODULI in OUTCAR")
        self.setWindowTitle("Elastic constants")
        self.resize(720, 520)
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Tensor:"))
        self.combo = QComboBox()
        for key, label in _PART_NAMES:
            if key in self.tensors:
                self.combo.addItem(label, key)
        self.combo.currentIndexChanged.connect(self.update_tables)
        row.addWidget(self.combo)
        row.addStretch()
        layout.addLayout(row)
        self.lbl = QLabel(
            "C_ij in GPa, Voigt order xx yy zz yz zx xy (OUTCAR prints kBar in the "
            "order XX YY ZZ XY YZ ZX). The moduli are from the total tensor."
        )
        self.lbl.setWordWrap(True)
        layout.addWidget(self.lbl)
        self.layout_tables = QVBoxLayout()
        layout.addLayout(self.layout_tables, 1)
        bottom = QHBoxLayout()
        bottom.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        bottom.addWidget(btn_csv)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        bottom.addWidget(btn_close)
        layout.addLayout(bottom)
        self.moduli = elastic.moduli(self.tensors["total"])
        self.matrix_table = None
        self.moduli_table = _make_table(["Quantity", "Value"], moduli_rows(self.moduli))
        self.update_tables()
        self.layout_tables.addWidget(self.moduli_table)

    def current(self):
        """The Voigt matrix of the tensor chosen in the combo box."""
        return self.tensors[self.combo.currentData() or "total"]

    def update_tables(self, *_args):
        """Show the chosen tensor."""
        rows = [
            [name] + [f"{v:.2f}" for v in row]
            for name, row in zip(_VOIGT, self.current())
        ]
        table = _make_table(["C (GPa)", *_VOIGT], rows)
        if self.matrix_table is not None:
            self.layout_tables.replaceWidget(self.matrix_table, table)
            self.matrix_table.deleteLater()
        else:
            self.layout_tables.insertWidget(0, table)
        self.matrix_table = table

    def export_csv(self, *_args):
        """Write every tensor and the moduli to CSV."""
        default = get_default_export_path(
            self.path or "", suffix="_elastic", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", default, "CSV Files (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="") as f:
                import csv  # pylint: disable=import-outside-toplevel

                writer = csv.writer(f)
                for key, label in _PART_NAMES:
                    if key not in self.tensors:
                        continue
                    writer.writerow([f"{label}, GPa", *_VOIGT])
                    for name, row in zip(_VOIGT, self.tensors[key]):
                        writer.writerow([name, *row])
                    writer.writerow([])
                for label, value in moduli_rows(self.moduli):
                    writer.writerow([label, value])
            notify(self.hub, f"Saved {path}")
        except OSError as e:
            logger.error("Writing %s failed: %s", path, e)
            QMessageBox.critical(self, "Export Error", str(e))


# --------------------------------------------------------------------------
# NEB


class NEBDialog(PlotDialog):
    """Energy along the band of images, the barriers, and each image in the 3D view."""

    export_suffix = "_neb"

    def __init__(self, hub, directory=None):
        self._directory = directory
        self._shown = None  # number of the image in the main 3D view
        super().__init__(hub, "Nudged elastic band", None)

    def build(self, data):
        directory = self._directory or neb.neb_directory(self.path)
        self.neb = neb.read_neb(directory) if directory else None
        if not self.neb:
            raise ValueError("no NEB image folders (00, 01, ...) found")
        self.path = os.path.join(directory, "neb")
        self.spin = QSpinBox()
        self.spin.setRange(0, len(self.neb["images"]) - 1)
        self.spin.setToolTip("Show this image in the 3D view")
        self.add_control("Image:", self.spin)
        btn_show = QPushButton("Show in 3D")
        btn_show.clicked.connect(self.show_image)
        self.add_control(None, btn_show)
        self.controls.addStretch()
        self.image_table = _make_table(
            [
                "Image",
                "Coordinate (Å)",
                "E - E(00) (eV)",
                "Tangent force (eV/Å)",
                "Converged",
            ],
            image_rows(self.neb),
        )
        self.layout_main.insertWidget(3, self.image_table)
        self.update_plot()

    def update_plot(self, *_args):
        """Draw the energies of the images, joined by straight lines."""
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        images = [i for i in self.neb["images"] if i["relative_ev"] is not None]
        xs = [i["coordinate"] for i in images]
        ys = [i["relative_ev"] for i in images]
        # Only the images are computed: straight lines between them, no curve.
        ax.plot(xs, ys, "-", color="#1f4e9c", linewidth=1)
        ax.plot(xs, ys, "o", color="#c0392b")
        for image in images:
            ax.annotate(
                image["folder"],
                (image["coordinate"], image["relative_ev"]),
                textcoords="offset points",
                xytext=(0, 6),
                ha="center",
                fontsize=8,
            )
        ax.set_xlabel("Reaction coordinate (Å)")
        ax.set_ylabel("E - E(00) (eV)")
        ax.grid(True, linestyle="--", alpha=0.4)
        self.lbl_info.setText(barrier_text(self.neb))
        self.table = (
            ["image", "coordinate (Angstrom)", "E - E(00) (eV)", "E (eV)"],
            [
                [i["folder"] for i in images],
                xs,
                ys,
                [i["energy_ev"] for i in images],
            ],
        )
        self.figure.tight_layout()
        self.canvas.draw()

    def show_image(self, *_args):
        """Draw the chosen image in the 3D view."""
        self.guarded("showing the image", self._show_image, self.spin.value())

    def redraw_3d(self):
        """Draw the image in the 3D view again; False when none is."""
        if self._shown is None:
            return False
        self.guarded("showing the image", self._show_image, self._shown)
        return True

    def _show_image(self, number):
        image = self.neb["images"][number]
        structure = image["structure"]
        if not structure:
            notify(self.hub, f"Image {image['folder']} has no POSCAR or CONTCAR")
            return
        self._shown = number
        if not self.hub.load_structure_3d(
            structure=(structure["atoms"], structure["coords"], structure["lattice"])
        ):
            self.hub.warn_not_drawn()

    def reject(self):
        """Route Esc through close() so closeEvent cleanup always runs."""
        self.close()

    def closeEvent(self, event):  # pylint: disable=invalid-name
        """Put the run's own structure back in the main window."""
        suppressed = getattr(self.hub, "_suppress_restore", False) is True
        if self._shown is not None and not suppressed:
            self.hub.redraw_structure()
        # accept() not super().closeEvent(): QDialog.closeEvent calls reject(),
        # which is routed back through close() and would recurse.
        event.accept()


def image_rows(neb_result):
    """[folder, coordinate, relative energy, tangent force, converged] per image."""
    rows = []
    for image in neb_result["images"]:
        rel = image["relative_ev"]
        force = image["tangent_force"]
        rows.append(
            [
                image["folder"],
                f"{image['coordinate']:.4f}",
                "" if rel is None else f"{rel:.6f}",
                "" if force is None else f"{force:.4f}",
                "yes" if image["converged"] else "no",
            ]
        )
    return rows


def barrier_text(neb_result):
    """One line: forward and reverse barriers (from the images) and the reaction energy."""
    if neb_result.get("forward_ev") is None:
        return "No energies to give a barrier."
    text = (
        f"Forward barrier {neb_result['forward_ev']:.4f} eV "
        f"(image {neb_result['top_image']})"
    )
    if neb_result.get("reverse_ev") is not None:
        text += (
            f", reverse {neb_result['reverse_ev']:.4f} eV, "
            f"reaction energy {neb_result['reaction_ev']:.4f} eV"
        )
    missing = [i["folder"] for i in neb_result["images"] if i["energy_ev"] is None]
    if missing:
        text += f". No energy for image(s) {', '.join(missing)}"
    unconverged = [
        i["folder"] for i in neb_result["images"][1:-1] if not i["converged"]
    ]
    if unconverged:
        text += f". Not converged: image(s) {', '.join(unconverged)}"
    return text


WINDOWS = {
    "volumetric": VolumetricDialog,
    "elastic": ElasticDialog,
    "neb": NEBDialog,
}

# The Post-processing window lists and opens these with the vasprun.xml's own.
postproc_windows.WINDOWS.update(WINDOWS)
postproc_windows.EXTRA_SOURCES.append(available)
