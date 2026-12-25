"""Windows for VASP's post-processing results (see postproc.py).

The hub's Post-processing button lists what the loaded vasprun.xml holds:
the projected DOS, fat bands, the Gamma-point modes and the dielectric
function. Each opens its own window, ported from the Quantum ESPRESSO
analyzer's windows for projwfc.x, ph.x / dynmat.x and epsilon.x. Every
window plots with matplotlib and exports what it draws as CSV.
"""

import csv
import logging
import math
import os

from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg as FigureCanvas,
)
from matplotlib.backends.backend_qtagg import (
    NavigationToolbar2QT as NavigationToolbar,
)
from matplotlib.figure import Figure
from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from . import klabels, postproc
from .arrow_style import ArrowStyle
from .bandgap import band_gap
from .bands_analysis import (
    NSCF_FERMI_NAME,
    bands_reference,
    path_distances,
    path_jumps,
    reference_level,
    split_at_jumps,
)
from .gif_export import (
    GIF_FPS_TOOLTIP,
    HAS_PIL,
    MAX_GIF_FPS,
    Image,
    encode_frames_to_gif,
)
from .utils import get_default_export_path, notify

COLOURS = (
    "#1f77b4",
    "#d62728",
    "#2ca02c",
    "#ff7f0e",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#17becf",
    "#7f7f7f",
    "#bcbd22",
)
GROUPINGS = (
    ("Element + orbital (s, p, d)", "element_l"),
    ("Element", "element"),
    ("Atom + orbital", "atom_l"),
    ("Atom", "atom"),
)


# --------------------------------------------------------------------------
# Shared helpers


def hub_data(hub):
    """The parsed data of the hub that opened the window, or {}."""
    parser = getattr(hub, "parser", None)
    return getattr(parser, "data", None) or {}


def hub_fermi(hub):
    """(energy eV, source text) of the hub's run, or (None, "")."""
    data = hub_data(hub)
    level, name = reference_level(data)
    if level is not None:
        return level, f"({name} of vasprun.xml)"
    both = hub_fermi_spin(hub)
    if both:
        return (
            max(both.values()),
            f"(higher of spin up {both['up']:.3f} / down {both['down']:.3f} eV of vasprun.xml)",
        )
    return None, ""


def hub_fermi_spin(hub):
    """{"up", "down"} Fermi energies in eV of the hub's run, or None."""
    both = hub_data(hub).get("fermi_energies_ev") or []
    if len(both) == 2 and all(v is not None and math.isfinite(v) for v in both):
        return {"up": both[0], "down": both[1]}
    return None


def path_ticks(
    kpoints, xs, mode="names", input_labels=None, ibrav=None, axes=None, jumps=None
):
    """[(x, label)] at the corners of a k path; both ends of a jump are corners."""
    n = min(len(kpoints), len(xs))
    if n < 2:
        return []
    ends = {e for i in jumps or () for e in (i, i + 1)}
    vertices = sorted(
        set(klabels.path_vertices(kpoints[:n])) | set(input_labels or ()) | ends
    )
    vertices = [i for i in vertices if i < n]
    if len(vertices) > max(12, n // 2):
        return []  # a grid, not a path
    if mode == "none":
        return [(xs[i], "") for i in vertices]
    labels = klabels.vertex_labels(kpoints, vertices, mode, input_labels, ibrav, axes)
    return klabels.merged_ticks(xs, labels)


def plot_zero(data, fermi):
    """(energy, label, note) of the zero, the same as in the Bands window.

    The E-fermi of a non-SCF run is not the Fermi level: an insulator is
    measured from its valence band maximum instead, and a metal's zero is
    named for what it is. *fermi* is the hub's level (``hub_fermi``).
    """
    references, name, note = bands_reference(data, band_gap(data))
    if name == "valence band maximum":
        return references["none"], "E_VBM", note
    return fermi, NSCF_FERMI_NAME if name == NSCF_FERMI_NAME else "E_F", note


def draw_ticks(ax, ticks, lines=True):
    """Vertical lines and labels at the path corners."""
    if not ticks:
        return
    if lines:
        for x, _label in ticks:
            ax.axvline(x, color="#999999", linewidth=0.8, zorder=0)
    if any(label for _x, label in ticks):
        ax.set_xticks([x for x, _label in ticks])
        ax.set_xticklabels([label for _x, label in ticks])
    ax.set_xlim(ticks[0][0], ticks[-1][0])


class PlotDialog(QDialog):
    """A window with controls on top, a matplotlib figure and Export CSV / Close."""

    export_suffix = "_postproc"

    def __init__(self, parent, title, data=None):
        super().__init__(parent)
        try:
            self._build_frame(parent, title)
            self.build(data)
        # The half-built window must not stay parented to the hub; re-raised.
        except Exception:  # pylint: disable=broad-exception-caught
            self.deleteLater()
            raise

    def build(self, data):
        """Fill the window with *data*, what the reader of postproc.py returned."""

    def _build_frame(self, parent, title):
        self.hub = parent
        self.title = title
        self.path = getattr(parent, "file_path", "") or ""
        self.setWindowTitle(title)
        self.resize(900, 620)
        self.table = ([], [])  # (headers, columns) of what is drawn, for CSV
        self.layout_main = QVBoxLayout(self)
        self.controls = QHBoxLayout()
        self.layout_main.addLayout(self.controls)
        self.lbl_info = QLabel("")
        self.lbl_info.setWordWrap(True)
        self.layout_main.addWidget(self.lbl_info)
        self.figure = Figure(figsize=(7, 4.5), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.layout_main.addWidget(NavigationToolbar(self.canvas, self))
        self.layout_main.addWidget(self.canvas, 1)
        bottom = QHBoxLayout()
        bottom.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        bottom.addWidget(btn_csv)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        bottom.addWidget(btn_close)
        self.layout_main.addLayout(bottom)

    def guarded(self, operation, func, *args):
        """Run a slot's work; log and report a failure instead of raising into Qt."""
        try:
            return func(*args)
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception("%s window: %s failed", self.title, operation)
            notify(self.hub, f"{self.title}: {operation} failed: {e}", 8000)
            return None

    def add_control(self, label, widget):
        if label:
            self.controls.addWidget(QLabel(label))
        self.controls.addWidget(widget)
        return widget

    def combo(self, label, items, slot):
        box = QComboBox()
        for text, value in items:
            box.addItem(text, value)
        box.currentIndexChanged.connect(slot)
        return self.add_control(label, box)

    def check(self, text, checked, slot, enabled=True):
        box = QCheckBox(text)
        box.setChecked(checked and enabled)
        box.setEnabled(enabled)
        box.toggled.connect(slot)
        return self.add_control(None, box)

    def export_csv(self, *_args):
        """Write the drawn curves, one column each."""
        self.guarded("exporting the CSV", self._export_csv)

    def _export_csv(self):
        headers, columns = self.table
        if not headers:
            QMessageBox.information(
                self, "Export CSV", "Nothing is drawn, so there is nothing to export."
            )
            return
        default_path = get_default_export_path(
            self.path, suffix=self.export_suffix, extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(headers)
                for i in range(max(len(c) for c in columns)):
                    writer.writerow([c[i] if i < len(c) else "" for c in columns])
            notify(self.hub, f"Saved {path}")
        except OSError as e:
            logging.error(
                "%s window: writing the CSV %s failed: %s", self.title, path, e
            )
            QMessageBox.critical(self, "Export Error", str(e))


def _qcolor(hex_colour):
    from PySide6.QtGui import QColor  # pylint: disable=import-outside-toplevel

    return QColor(hex_colour)


def checklist(labels, slot, checked=True):
    """A list of checkable entries, coloured like the curves."""
    widget = QListWidget()
    widget.setMaximumWidth(220)
    widget.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
    fill_checklist(widget, labels, checked)
    widget.itemChanged.connect(slot)
    return widget


def fill_checklist(widget, labels, checked=True):
    widget.blockSignals(True)
    widget.clear()
    for i, label in enumerate(labels):
        item = QListWidgetItem(label)
        item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        item.setCheckState(
            Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked
        )
        item.setForeground(_qcolor(COLOURS[i % len(COLOURS)]))
        widget.addItem(item)
    widget.blockSignals(False)


def checked_labels(widget):
    return [
        widget.item(i).text()
        for i in range(widget.count())
        if widget.item(i).checkState() == Qt.CheckState.Checked
    ]


def with_side_list(dialog, side):
    """Put *side* to the left of the figure."""
    row = QHBoxLayout()
    dialog.layout_main.removeWidget(dialog.canvas)
    row.addWidget(side)
    row.addWidget(dialog.canvas, 1)
    dialog.layout_main.insertLayout(3, row, 1)


# --------------------------------------------------------------------------
# Projected DOS


class PDOSDialog(PlotDialog):
    """The total DOS and its projections, grouped by element, atom and l."""

    export_suffix = "_pdos"

    def __init__(self, parent):
        super().__init__(parent, "Projected DOS", postproc.read_pdos(parent.parser))

    def build(self, data):
        self.pdos = data
        self.fermi, self.fermi_source = hub_fermi(self.hub)
        self.fermi_spin = hub_fermi_spin(self.hub)
        self.fermi, self.zero_label, self.zero_note = plot_zero(
            hub_data(self.hub), self.fermi
        )
        self.combo_group = self.combo("Group by:", GROUPINGS, self.regroup)
        self.chk_total = self.check("Total DOS", True, self.update_plot)
        self.chk_fill = self.check("Fill", True, self.update_plot)
        self.chk_shift = self.check(
            f"Zero at {self.zero_label}",
            True,
            self.update_plot,
            enabled=self.fermi is not None,
        )
        self.controls.addStretch()
        self.groups = {}
        self.list = checklist([], self.update_plot)
        with_side_list(self, self.list)
        self.ax = self.figure.add_subplot(111)
        self.regroup()

    def _zero_text(self):
        if self.fermi is None:
            return "; no Fermi level in this vasprun.xml"
        source = f" {self.fermi_source}" if self.zero_label == "E_F" else ""
        return f"; {self.zero_label} {self.fermi:.3f} eV{source}"

    def regroup(self, *_args):
        self.guarded("regrouping", self._regroup)

    def _regroup(self):
        self.groups = postproc.group_pdos(self.pdos, self.combo_group.currentData())
        fill_checklist(self.list, list(self.groups))
        self.update_plot()

    def update_plot(self, *_args):
        self.guarded("redrawing the plot", self._redraw)

    def _redraw(self):
        shifting = self.fermi is not None and self.chk_shift.isChecked()
        shift = self.fermi if shifting else 0.0
        xs = [e - shift for e in self.pdos["energies"]]
        ax = self.ax
        ax.clear()
        headers, columns = ["Energy (eV)"], [self.pdos["energies"]]
        sign = {"none": 1, "up": 1, "down": -1}
        if self.chk_total.isChecked():
            for channel, ys in self.pdos["total"].items():
                ax.plot(
                    xs,
                    [sign[channel] * v for v in ys],
                    color="#333333",
                    linewidth=1.0,
                    label="Total" if channel != "down" else None,
                )
                headers.append("Total" + ("" if channel == "none" else f" {channel}"))
                columns.append(ys)
        shown = set(checked_labels(self.list))
        for i, (label, channels) in enumerate(self.groups.items()):
            if label not in shown:
                continue
            colour = COLOURS[i % len(COLOURS)]
            for channel, ys in channels.items():
                signed = [sign[channel] * v for v in ys]
                ax.plot(
                    xs,
                    signed,
                    color=colour,
                    linewidth=1.2,
                    label=label if channel != "down" else None,
                )
                if self.chk_fill.isChecked():
                    ax.fill_between(xs, signed, color=colour, alpha=0.15)
                headers.append(label + ("" if channel == "none" else f" {channel}"))
                columns.append(ys)
        if self.pdos["spin"]:
            ax.axhline(0, color="#444444", linewidth=0.8)
        if self.fermi is not None:
            if getattr(self, "fermi_spin", None) and self.pdos["spin"]:
                spin_colours = {"up": "#1f4e9c", "down": "#c0392b"}
                for channel in ("up", "down"):
                    ax.axvline(
                        self.fermi_spin[channel] - shift,
                        color=spin_colours[channel],
                        linestyle=":",
                    )
            else:
                ax.axvline(self.fermi - shift, color="#888888", linestyle=":")
            # VASP's DOS grid runs far above E_F; the toolbar pans out to it.
            low = self.fermi - shift - 15
            ax.set_xlim(max(xs[0], low) if xs else low, self.fermi - shift + 10)
        ax.set_xlabel(f"E - {self.zero_label} (eV)" if shifting else "Energy (eV)")
        ax.set_ylabel(
            "PDOS (states/eV)" + (" (spin down below 0)" if self.pdos["spin"] else "")
        )
        ax.set_title("Projected density of states (vasprun.xml, LORBIT)")
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.legend(loc="best", fontsize=8)
        self.lbl_info.setText(
            f"{len(self.pdos['projections'])} projections (atom x l), {len(xs)} energies"
            + self._zero_text()
            + ". The projections miss what lies outside the PAW spheres."
            + (f" {self.zero_note}" if self.zero_note else "")
        )
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# Fat bands


class FatBandsDialog(PlotDialog):
    """Bands drawn with markers sized by each group's projection."""

    export_suffix = "_fatbands"

    def __init__(self, parent):
        super().__init__(
            parent, "Fat bands (LORBIT)", postproc.read_projections(parent.parser)
        )

    def build(self, data):
        self.proj = data
        parent = self.hub
        self.fermi, self.fermi_source = hub_fermi(parent)
        self.fermi_spin = hub_fermi_spin(parent)
        data = hub_data(parent)
        # The same zero as the Bands window: along a path, the E-fermi of a
        # non-SCF run is not the Fermi level.
        self.fermi, self.zero_label, self.zero_note = plot_zero(data, self.fermi)
        self.ibrav = klabels.bravais_index(data)
        self.axes = klabels.axes_in_alat(data)
        self.combo_group = self.combo("Group by:", GROUPINGS, self.regroup)
        channels = (
            [("Spin up", 0), ("Spin down", 1)] if self.proj["spin"] else [("All", 0)]
        )
        self.combo_spin = self.combo(
            "Channel:" if self.proj["spin"] else "", channels, self.update_plot
        )
        self.combo_spin.setVisible(self.proj["spin"])
        self.spin_scale = QDoubleSpinBox()
        self.spin_scale.setRange(1, 400)
        self.spin_scale.setValue(60)
        self.spin_scale.valueChanged.connect(self.update_plot)
        self.add_control("Marker size:", self.spin_scale)
        self.chk_shift = self.check(
            f"Zero at {self.zero_label}",
            True,
            self.update_plot,
            enabled=self.fermi is not None,
        )
        self.combo_labels = self.combo(
            "Labels:",
            (("Names", "names"), ("Coordinates", "coordinates"), ("None", "none")),
            self.update_plot,
        )
        self.controls.addStretch()
        self.input_labels, input_jumps, exact = self._kpoints_labels()
        # A mesh (not a line-mode path) is drawn against the k-point index.
        self.is_path = hub_data(parent).get("kpoints_mode") == "listgenerated"
        n_k = len(self.proj["kpoints"]) // (2 if self.proj["spin"] else 1)
        self.jumps = (
            path_jumps(
                self.proj["kpoints"][:n_k],
                klabels.LISTING_PRECISION,
                True,
                input_jumps,
                exact,
            )
            if self.is_path
            else set()
        )
        self.weights = {}
        self.list = checklist([], self.update_plot)
        tabs = QTabWidget()
        plot_tab = QWidget()
        row = QHBoxLayout(plot_tab)
        self.layout_main.removeWidget(self.canvas)
        row.addWidget(self.list)
        row.addWidget(self.canvas, 1)
        tabs.addTab(plot_tab, "Fat bands")
        tabs.addTab(self._charge_table(), "Charges")
        self.layout_main.insertWidget(3, tabs, 1)
        self.ax = self.figure.add_subplot(111)
        self.regroup()

    def _kpoints_labels(self):
        """({k index: name}, jumps or None, exact) from the KPOINTS beside the run.

        *exact*: the jumps are written in it (line mode).
        """
        n_k = len(self.proj["kpoints"]) // (2 if self.proj["spin"] else 1)
        jumps, exact = None, False
        for candidate in klabels.input_candidates(self.path):
            if os.path.isfile(candidate):
                path = klabels.read_input_path(candidate, n_k)
                if not path:
                    continue
                if jumps is None:
                    jumps, exact = path["jumps"], bool(path.get("exact"))
                if path["labels"]:
                    return path["labels"], path["jumps"], bool(path.get("exact"))
        return {}, jumps, exact

    def _charge_table(self):
        rows = self.proj["charges"]
        orbitals = []
        for _atom, _el, _total, charges in rows:
            for key in charges:
                if key not in orbitals:
                    orbitals.append(key)
        table = QTableWidget(len(rows), 3 + len(orbitals))
        table.setHorizontalHeaderLabels(["Atom", "Element", "Total"] + orbitals)
        for r, (atom, element, total, charges) in enumerate(rows):
            values = [str(atom), element, f"{total:.4f}"] + [
                f"{charges[o]:.4f}" if o in charges else "" for o in orbitals
            ]
            for c, text in enumerate(values):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                table.setItem(r, c, item)
        table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        table.setToolTip(
            "The projections summed over the occupied states with the k-point "
            'weights: OUTCAR\'s "total charge" table, inside the PAW spheres'
        )
        return table

    def regroup(self, *_args):
        self.guarded("regrouping", self._regroup)

    def _regroup(self):
        weights = postproc.fat_weights(self.proj, self.combo_group.currentData())
        # The heaviest group first, so the smaller ones stay visible on top.
        self.weights = dict(
            sorted(weights.items(), key=lambda kv: -sum(sum(r) for r in kv[1]))
        )
        fill_checklist(self.list, list(self.weights))
        self.update_plot()

    def _channel_slice(self):
        n = len(self.proj["kpoints"])
        if not self.proj["spin"]:
            return 0, n
        half = n // 2
        return (0, half) if self.combo_spin.currentData() == 0 else (half, n)

    def update_plot(self, *_args):
        self.guarded("redrawing the plot", self._redraw)

    def _redraw(self):
        lo, hi = self._channel_slice()
        kpoints = self.proj["kpoints"][lo:hi]
        energies = self.proj["energies"][lo:hi]
        if self.is_path:
            xs = path_distances(kpoints, self.jumps)
        else:
            xs = [float(k + 1) for k in range(len(kpoints))]
        channel = (
            "down"
            if self.proj["spin"] and self.combo_spin.currentData() == 1
            else "up"
        )
        fermi_spin = getattr(self, "fermi_spin", None)
        fermi = (
            fermi_spin[channel] if fermi_spin and self.proj["spin"] else self.fermi
        )
        shifting = fermi is not None and self.chk_shift.isChecked()
        shift = fermi if shifting else 0.0
        ax = self.ax
        ax.clear()
        n_bands = min(len(e) for e in energies) if energies else 0
        headers = ["Path length (2pi/alat)" if self.is_path else "k point"]
        columns = [xs]
        for b in range(n_bands):
            ys = [energies[k][b] - shift for k in range(len(xs))]
            if self.is_path:
                for piece_xs, piece_ys in split_at_jumps(xs, ys, self.jumps):
                    ax.plot(
                        piece_xs, piece_ys, color="#bbbbbb", linewidth=0.8, zorder=1
                    )
            headers.append(f"Band {b + 1} (eV)")
            columns.append([energies[k][b] for k in range(len(xs))])
        shown = set(checked_labels(self.list))
        scale = self.spin_scale.value()
        for i, (label, per_k) in enumerate(self.weights.items()):
            per_k = per_k[lo:hi]
            for b in range(n_bands):
                headers.append(f"{label} band {b + 1}")
                columns.append([per_k[k][b] for k in range(len(xs))])
            if label not in shown:
                continue
            px, py, size = [], [], []
            for k, x in enumerate(xs):
                for b in range(n_bands):
                    w = per_k[k][b]
                    if w > 0.01:
                        px.append(x)
                        py.append(energies[k][b] - shift)
                        size.append(scale * w)
            ax.scatter(
                px,
                py,
                s=size,
                color=COLOURS[i % len(COLOURS)],
                alpha=0.45,
                edgecolors="none",
                label=label,
                zorder=2,
            )
        ticks = (
            path_ticks(
                kpoints,
                xs,
                self.combo_labels.currentData(),
                self.input_labels,
                self.ibrav,
                self.axes,
                self.jumps,
            )
            if self.is_path
            else []
        )
        draw_ticks(ax, ticks)
        self.combo_labels.setEnabled(self.is_path)
        if fermi is not None:
            ax.axhline(fermi - shift, color="#888888", linestyle=":")
            ax.set_ylim(fermi - shift - 15, fermi - shift + 10)
        ax.set_ylabel(f"E - {self.zero_label} (eV)" if shifting else "Energy (eV)")
        if not self.is_path:
            ax.set_xlabel("k point of the mesh (not a path: no lines between them)")
        elif not ticks:
            ax.set_xlabel("Path length (2π/alat)")
        ax.set_title("Fat bands: projection on atomic orbitals")
        ax.grid(True, axis="y", linestyle="--", alpha=0.4)
        if shown:
            ax.legend(loc="best", fontsize=8, markerscale=0.6)
        self.lbl_info.setText(
            f"{len(xs)} k points, {n_bands} bands, {len(self.proj['states'])} "
            "atom x l projections. Marker area is proportional to the weight."
            + (f" {self.zero_note}" if self.zero_note else "")
        )
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# Gamma-point modes


class ModesDialog(PlotDialog):
    """Gamma-point modes: a table, the IR spectrum, and the mode in 3D.

    VASP's finite differences (IBRION 5, 6) and DFPT (IBRION 7, 8) give the
    modes at Gamma; with Born charges (LEPSILON) each has an IR intensity.
    In 3D the selected mode moves, or stands still with an arrow on each atom.
    """

    export_suffix = "_modes"
    FRAMES = 16

    def __init__(self, parent):
        super().__init__(
            parent, "Gamma-point modes", postproc.read_modes(parent.parser)
        )

    def build(self, data):
        parent = self.hub
        self.structure = data["structure"]
        self.q = data["q"]
        self.modes = data["modes"]
        info = [f"{len(self.modes)} modes at Gamma from the dynamical matrix"]
        if any("ir" in m for m in self.modes):
            info.append("IR intensities from the Born charges")
        if data["epsilon"]:
            eps = data["epsilon"]
            info.append("ε∞ = " + ", ".join(f"{eps[i][i]:.3f}" for i in range(3)))
        if data["epsilon_ion"]:
            eps = data["epsilon_ion"]
            info.append("ε ion = " + ", ".join(f"{eps[i][i]:.3f}" for i in range(3)))
        if any(m["thz"] < 0 for m in self.modes):
            info.append("negative values are imaginary modes")
        if data.get("warning"):
            info.append(data["warning"])
        self.lbl_info.setText("; ".join(info))

        has_ir = any("ir" in m for m in self.modes)
        self.chk_ir = self.check("IR", True, self.update_plot, enabled=has_ir)
        self.spin_width = QDoubleSpinBox()
        self.spin_width.setRange(0.5, 200)
        self.spin_width.setValue(10)
        self.spin_width.setSuffix(" cm⁻¹")
        self.spin_width.valueChanged.connect(self.update_plot)
        self.controls.addWidget(QLabel("Width:"))
        self.controls.addWidget(self.spin_width)
        self.controls.addStretch()

        self.grid = QTableWidget(0, 5)
        self.grid.setHorizontalHeaderLabels(
            ["Mode", "cm⁻¹", "THz", "meV", "IR (e²/amu)"]
        )
        self.grid.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.grid.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.grid.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.grid.itemSelectionChanged.connect(self.on_mode_changed)
        self.layout_main.insertWidget(2, self.grid)

        # 3D: supercell, arrows, animation, GIF.
        row3d = QHBoxLayout()
        row3d.addWidget(QLabel("3D cells:"))
        self.cell_spins = []
        for axis in "abc":
            spin = QSpinBox()
            spin.setRange(1, 6)
            spin.setPrefix(f"{axis} ")
            spin.setToolTip(f"Copies of the cell along {axis}")
            spin.valueChanged.connect(self.show_static)
            row3d.addWidget(spin)
            self.cell_spins.append(spin)
        self.chk_arrows = QCheckBox("Arrows")
        self.chk_arrows.setChecked(True)
        self.chk_arrows.setToolTip("An arrow on each atom along its displacement")
        self.chk_arrows.toggled.connect(self.show_static)
        row_arrows = QHBoxLayout()
        row_arrows.addWidget(self.chk_arrows)
        row_arrows.addWidget(QLabel("Length:"))
        self.spin_arrow = QDoubleSpinBox()
        self.spin_arrow.setRange(0.2, 5.0)
        self.spin_arrow.setSingleStep(0.2)
        self.spin_arrow.setValue(1.0)
        self.spin_arrow.setToolTip(
            "Arrow length; the largest displacement gets 2 Å times this"
        )
        self.spin_arrow.valueChanged.connect(self.show_static)
        row_arrows.addWidget(self.spin_arrow)
        self.arrow_style = ArrowStyle(
            os.path.join(os.path.dirname(__file__), "settings.json"),
            "mode_arrows",
            "#33cc33",
            self.show_static,
        )
        row_arrows.addWidget(self.arrow_style)
        row_arrows.addStretch()
        row3d.addWidget(QLabel("Amplitude (Å):"))
        self.spin_amp = QDoubleSpinBox()
        self.spin_amp.setRange(0.05, 2.0)
        self.spin_amp.setSingleStep(0.05)
        self.spin_amp.setValue(0.4)
        self.spin_amp.valueChanged.connect(self.show_static)
        row3d.addWidget(self.spin_amp)
        self.btn_play = QPushButton("Animate")
        self.btn_play.setCheckable(True)
        self.btn_play.toggled.connect(self.toggle_animation)
        row3d.addWidget(self.btn_play)
        self.btn_gif = QPushButton("Save GIF...")
        self.btn_gif.clicked.connect(self.save_gif)
        row3d.addWidget(self.btn_gif)
        row3d.addStretch()
        self.layout_main.insertLayout(3, row3d)
        self.layout_main.insertLayout(4, row_arrows)
        self.can_3d = bool(self.structure.get("atoms")) and hasattr(
            parent, "load_structure_3d"
        )
        if not HAS_PIL:
            self.btn_gif.setEnabled(False)
            self.btn_gif.setToolTip("Pillow is not installed")
        if not self.can_3d:
            for widget in [
                *self.cell_spins,
                self.chk_arrows,
                self.spin_arrow,
                self.arrow_style,
                self.spin_amp,
                self.btn_play,
                self.btn_gif,
            ]:
                widget.setEnabled(False)

        self.arrow_names = []
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._frame)
        self.phase = 0
        self._fitted = False
        self.ax = self.figure.add_subplot(111)
        self.fill_table()

    # -- data

    def fill_table(self):
        rows = self.modes
        self.grid.blockSignals(True)
        self.grid.setRowCount(len(rows))
        for r, mode in enumerate(rows):
            values = [
                str(mode["index"]),
                f"{mode['cm1']:.2f}",
                f"{mode['thz']:.4f}",
                f"{mode['mev']:.3f}",
                f"{mode['ir']:.4f}" if "ir" in mode else "",
            ]
            for c, text in enumerate(values):
                item = QTableWidgetItem(text)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.grid.setItem(r, c, item)
        self.grid.setColumnHidden(4, not any("ir" in m for m in rows))
        self.grid.resizeRowsToContents()
        height = sum(self.grid.rowHeight(r) for r in range(len(rows)))
        self.grid.setFixedHeight(
            min(240, self.grid.horizontalHeader().sizeHint().height() + height + 6)
        )
        if rows:
            self.grid.selectRow(len(rows) - 1)
        self.grid.blockSignals(False)
        self.update_plot()
        self.show_static()

    def selected_mode(self):
        selected = self.grid.selectionModel().selectedRows()
        if not self.modes:
            return None
        return self.modes[selected[0].row() if selected else len(self.modes) - 1]

    def on_mode_changed(self, *_args):
        self.update_plot()
        self.show_static()

    # -- plot

    def update_plot(self, *_args):
        self.guarded("redrawing the plot", self._redraw)

    def _redraw(self):
        ax = self.ax
        ax.clear()
        rows = self.modes
        width = self.spin_width.value()
        centres = [m["cm1"] for m in rows]
        lo = min(0.0, min(centres, default=0.0) - max(50.0, width * 5))
        hi = max(100.0, max(centres, default=100.0) * 1.2 + 50.0)
        xs = [lo + i * (hi - lo) / 1000 for i in range(1001)]
        headers, columns = ["Frequency (cm-1)"], [xs]
        heights = [m.get("ir", 0.0) for m in rows]
        if self.chk_ir.isChecked() and any(heights):
            biggest = max(heights)
            ys = postproc.lorentzian_spectrum(xs, centres, heights, width)
            top = max(ys) or 1.0
            ys = [y / top for y in ys]
            ax.plot(
                xs,
                ys,
                color="#d62728",
                linewidth=1.3,
                label=f"IR (strongest mode {biggest:.3g} e²/amu)",
            )
            ax.vlines(
                centres, 0, [h / biggest for h in heights], color="#d62728", alpha=0.5
            )
            headers.append("IR (normalized)")
            columns.append(ys)
            ax.legend(loc="best", fontsize=8)
        else:
            ax.vlines(centres, 0, 1, color="#555555")
            headers = ["Mode", "Frequency (cm-1)", "Frequency (THz)"]
            columns = [
                [m["index"] for m in rows],
                [m["cm1"] for m in rows],
                [m["thz"] for m in rows],
            ]
        mode = self.selected_mode()
        if mode is not None:
            ax.axvline(mode["cm1"], color="#2ca02c", linestyle="--", linewidth=0.9)
        ax.set_xlabel("Frequency (cm⁻¹)")
        ax.set_ylabel("Intensity (normalized)")
        ax.set_title("Gamma-point modes")
        ax.grid(True, linestyle="--", alpha=0.4)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()

    # -- 3D

    def repeats(self):
        return tuple(spin.value() for spin in self.cell_spins)

    def _plotter(self):
        context = getattr(self.hub, "context", None)
        plotter = getattr(context, "plotter", None)
        if plotter is None:
            mw = getattr(self.hub, "mw", None)
            plotter = getattr(getattr(mw, "view_3d_manager", None), "plotter", None)
        return plotter

    def _draw(self, phase, arrows):
        mode = self.selected_mode()
        if not self.can_3d or mode is None:
            return
        moving = phase is not None
        frame = postproc.mode_frame(
            self.structure,
            mode,
            self.q,
            phase if moving else 0.0,
            self.spin_amp.value() if moving else 0.0,
            self.repeats(),
        )
        self.hub.load_structure_3d(fit_camera=not self._fitted, structure=frame)
        self._fitted = True
        self.clear_arrows()
        if arrows:
            self.draw_arrows(mode)

    def draw_arrows(self, mode):
        plotter = self._plotter()
        if plotter is None:
            return
        try:
            import pyvista as pv  # pylint: disable=import-outside-toplevel

            rest = postproc.mode_frame(
                self.structure, mode, self.q, 0.0, 0.0, self.repeats()
            )[1]
            moved = postproc.mode_frame(
                self.structure, mode, self.q, 0.0, 1.0, self.repeats()
            )[1]
            for i, (a, b) in enumerate(zip(rest, moved)):
                vec = [b[c] - a[c] for c in range(3)]
                length = math.sqrt(sum(v * v for v in vec))
                if length < 0.02:
                    continue
                direction = [v / length for v in vec]
                # From the centre, so a base length clears the atom's sphere.
                arrow = pv.Arrow(
                    start=a,
                    direction=direction,
                    scale=0.9 + 2.0 * self.spin_arrow.value() * length,
                    shaft_radius=0.03,
                    tip_radius=0.08,
                    tip_length=0.25,
                    shaft_resolution=self.arrow_style.resolution(),
                    tip_resolution=self.arrow_style.resolution(),
                )
                name = f"vasp_mode_arrow_{i}"
                plotter.add_mesh(arrow, color=self.arrow_style.colour(), name=name)
                self.arrow_names.append(name)
            plotter.render()
        # C++ library boundary: VTK/pyvista exceptions do not map to Python types
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.warning("Drawing the mode arrows failed: %s", e)

    def clear_arrows(self):
        plotter = self._plotter()
        if plotter is not None:
            for name in self.arrow_names:
                try:
                    plotter.remove_actor(name)
                except (RuntimeError, AttributeError, KeyError, ValueError) as e:
                    logging.debug("Removing mode arrow %s failed: %s", name, e)
        self.arrow_names = []

    def show_static(self, *_args):
        """The structure at rest, with the arrows when they are on."""
        if self.timer.isActive() or not self.can_3d:
            return
        self.guarded(
            "drawing the mode in 3D", self._draw, None, self.chk_arrows.isChecked()
        )

    def redraw_3d(self):
        """Draw the mode again, unless playing (the next frame does); False when not in 3D."""
        if not self.can_3d or not self._fitted:
            return False
        self.show_static()
        return True

    def toggle_animation(self, on):
        if on:
            self.phase = 0
            self.timer.start(70)
            self.btn_play.setText("Stop")
        else:
            self.timer.stop()
            self.btn_play.setText("Animate")
            self.show_static()

    def _frame(self):
        try:
            self._draw(2 * math.pi * self.phase / self.FRAMES, False)
            self.phase = (self.phase + 1) % self.FRAMES
        # Qt timer slot: stop the animation rather than fail every 70 ms.
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception("Gamma-point modes window: animating the mode failed")
            self.timer.stop()
            self.btn_play.setChecked(False)
            notify(self.hub, f"Gamma-point modes: animating the mode failed: {e}", 8000)

    def save_gif(self):
        """One period of the selected mode, captured from the 3D view, as a GIF."""
        if not HAS_PIL or not self.can_3d:
            return
        plotter = self._plotter()
        if plotter is None:
            QMessageBox.warning(self, "Save GIF", "The 3D view is not available.")
            return
        dialog = QDialog(self)
        dialog.setWindowTitle("GIF Settings")
        form = QFormLayout(dialog)
        spin_fps = QSpinBox()
        spin_fps.setRange(1, MAX_GIF_FPS)
        spin_fps.setToolTip(GIF_FPS_TOOLTIP)
        spin_fps.setValue(15)
        form.addRow("FPS:", spin_fps)
        spin_frames = QSpinBox()
        spin_frames.setRange(8, 64)
        spin_frames.setValue(24)
        form.addRow("Frames per period:", spin_frames)
        chk_trans = QCheckBox()
        form.addRow("Transparent:", chk_trans)
        chk_hq = QCheckBox()
        chk_hq.setChecked(True)
        form.addRow("High Quality (Adaptive):", chk_hq)
        btns = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        btns.accepted.connect(dialog.accept)
        btns.rejected.connect(dialog.reject)
        form.addRow(btns)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return
        mode = self.selected_mode()
        default_path = get_default_export_path(
            self.path, suffix=f"_mode{mode['index'] if mode else ''}", extension=".gif"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Save GIF", default_path, "GIF Files (*.gif)"
        )
        if not path:
            return
        if not path.lower().endswith(".gif"):
            path += ".gif"
        if self.btn_play.isChecked():
            self.btn_play.setChecked(False)
        frames = spin_frames.value()
        images = []
        self.setCursor(Qt.CursorShape.WaitCursor)
        try:
            for n in range(frames):
                self._draw(2 * math.pi * n / frames, False)
                QApplication.processEvents()
                plotter.render()
                img = plotter.screenshot(
                    transparent_background=chk_trans.isChecked(), return_img=True
                )
                if img is not None:
                    images.append(Image.fromarray(img))
            if images:
                encode_frames_to_gif(
                    images,
                    path,
                    spin_fps.value(),
                    chk_trans.isChecked(),
                    chk_hq.isChecked(),
                )
                notify(self.hub, f"GIF saved to: {os.path.basename(path)}", 5000)
        # Qt slot: a slot must never crash the app (CONTRIBUTING.md 4B)
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception(
                "Gamma-point modes window: saving the GIF %s failed", path
            )
            QMessageBox.critical(self, "Error", f"Failed to save GIF:\n{e}")
        finally:
            self.setCursor(Qt.CursorShape.ArrowCursor)
            self.show_static()

    def reject(self):
        """Route Esc through close() so closeEvent cleanup always runs."""
        # Esc must run closeEvent cleanup (QDialog.reject only hides)
        self.close()

    def closeEvent(self, event):  # pylint: disable=invalid-name
        self.timer.stop()
        self.clear_arrows()
        # Not on File > New, which closes the windows of the old document.
        suppressed = getattr(self.hub, "_suppress_restore", False) is True
        if self.can_3d and self._fitted and not suppressed:
            self.hub.redraw_structure(fit_camera=True)
        # accept() not super().closeEvent(): QDialog.closeEvent calls reject(),
        # which is routed back through close() and would recurse.
        event.accept()


# --------------------------------------------------------------------------
# Dielectric function


def optics_note(name, data):
    """The explanation shown above the plot of the dielectric function *name*."""
    xs = next((data[k]["energies"] for k in ("epsr", "epsi") if k in data), [])
    finite = [x for x in xs if math.isfinite(x)]
    reach = f" The file's frequencies end at {max(finite):.0f} cm⁻¹." if finite else ""
    if name == postproc.IONIC_NAME:
        return (
            "Ionic (lattice) dielectric function of an IBRION 7/8 run with "
            "LEPSILON. VASP writes its axis as angular frequency (2π THz); it is "
            "shown in cm⁻¹. ε∞ is not included, so no EELS is drawn for it; see "
            f"the function {postproc.TOTAL_NAME!r}." + reach
        )
    if name == postproc.TOTAL_NAME:
        return (
            "ε∞ (the epsilon tensor of vasprun.xml) plus the ionic dielectric "
            "function of IBRION 7/8, against frequency in cm⁻¹. EELS = Im(-1/ε) "
            "of each component; an LO peak shows only below the end of VASP's "
            "frequencies." + reach
        )
    if any(data.get(k, {}).get("inverse") for k in ("epsr", "epsi")):
        return (
            f"vasprun.xml labels this function {name!r}. It is ε⁻¹ - 1 of a "
            "response (ALGO=CHI) or GW run (W/v - 1), not ε: its real and "
            "imaginary parts are drawn exactly as written, and no EELS is derived "
            "from them, because Im(-1/ε) is the loss function only for ε itself; "
            "-Im of this function is the loss function."
        )
    if str(name).startswith("Unlabelled block"):
        return (
            "A dielectric function without a label. VASP 5 writes LOPTICS's "
            "density-density and current-current functions without one, and this "
            "file does not say which block is which. EELS = Im(-1/ε) of each "
            "component."
        )
    return (
        f"Dielectric function {name!r} from vasprun.xml (LOPTICS: density-density "
        "and current-current). EELS = Im(-1/ε) of each component."
    )


class EpsilonDialog(PlotDialog):
    """Real and imaginary dielectric function and EELS, per component or averaged."""

    export_suffix = "_epsilon"

    def __init__(self, parent):
        super().__init__(
            parent, "Dielectric function", postproc.read_optics(parent.parser)
        )

    def build(self, data):
        self.variants = data
        self.combo_variant = self.combo(
            "Function:",
            [(name, name) for name in self.variants],
            self.update_plot,
        )
        self.combo_variant.setVisible(len(self.variants) > 1)
        self.checks = {}
        for key, title in postproc.EPS_QUANTITIES:
            self.checks[key] = self.check(
                title, key in ("epsr", "epsi"), self.update_plot
            )
        self.combo_comp = self.combo(
            "Component:",
            (
                ("Average", "avg"),
                ("x", "x"),
                ("y", "y"),
                ("z", "z"),
                ("x, y, z", "all"),
            ),
            self.update_plot,
        )
        self.controls.addStretch()
        self.ax = self.figure.add_subplot(111)
        self.update_plot()

    def update_plot(self, *_args):
        self.guarded("redrawing the plot", self._redraw)

    def _redraw(self):
        ax = self.ax
        ax.clear()
        name = self.combo_variant.currentData()
        data = self.variants.get(name) or {}
        self.lbl_info.setText(optics_note(name, data))
        x_label = next(
            (data[k].get("x_label") for k in ("epsr", "epsi") if k in data),
            postproc.X_ENERGY,
        )
        inverse = any(data[k].get("inverse") for k in ("epsr", "epsi") if k in data)
        minus_one = any(
            data[k].get("minus_one") for k in ("epsr", "epsi") if k in data
        )
        symbol = ("ε⁻¹ − 1" if minus_one else "ε⁻¹") if inverse else "ε"
        comp = self.combo_comp.currentData()
        headers, columns = [], []
        colours = {"epsr": "#1f77b4", "epsi": "#d62728", "eels": "#2ca02c"}
        styles = {"x": "-", "y": "--", "z": ":"}
        top = 0.0
        for key, title in postproc.EPS_QUANTITIES:
            if key not in data or not self.checks[key].isChecked():
                continue
            entry = data[key]
            xs = entry["energies"]
            comps = entry["components"]
            if not headers:
                headers.append(x_label)
                columns.append(xs)
            if comp == "avg":
                series = {"": [sum(v) / len(v) for v in zip(*comps.values())]}
            elif comp == "all":
                series = comps
            else:
                series = {comp: comps.get(comp, [])}
            for axis, ys in series.items():
                if not ys:
                    continue
                label = f"{title.replace('ε', symbol)} {axis}".strip()
                ax.plot(
                    xs,
                    ys,
                    color=colours[key],
                    linestyle=styles.get(axis, "-"),
                    linewidth=1.2,
                    label=label,
                )
                headers.append(label)
                columns.append(ys)
                # The interesting part: where Im ε has its weight.
                if key == "epsi":
                    # Im ε⁻¹ = -Im ε / |ε|² is negative where Im ε is positive.
                    weights = [-y for y in ys] if inverse else ys
                    peak = max(range(len(ys)), key=weights.__getitem__)
                    top = max(top, xs[peak])
        if top > 0:
            ends = [x for x in columns[0] if math.isfinite(x)] if columns else []
            ax.set_xlim(0, min(top * 2.5, max(ends)) if ends else top * 2.5)
        ax.axhline(0, color="#444444", linewidth=0.8)
        ax.set_xlabel(x_label)
        ax.set_ylabel(symbol)
        ax.set_title(
            f"{'Inverse dielectric' if inverse else 'Dielectric'} function "
            f"({self.combo_variant.currentText()})"
        )
        ax.grid(True, linestyle="--", alpha=0.4)
        if headers:
            ax.legend(loc="best", fontsize=8)
        self.table = (headers, columns)
        self.figure.tight_layout()
        self.canvas.draw()


# --------------------------------------------------------------------------
# Opening


#: Callables hub -> [(kind, title)] of results found beside the vasprun.xml
#: (extra_windows.py adds its own, and their windows to WINDOWS).
EXTRA_SOURCES = []

WINDOWS = {
    "pdos": PDOSDialog,
    "fatbands": FatBandsDialog,
    "modes": ModesDialog,
    "optics": EpsilonDialog,
}


def open_postproc_window(hub, kind, **options):
    """Open the window for *kind* of the hub's vasprun.xml; True if one opened."""
    try:
        dialog = WINDOWS[kind](hub, **options)
    # Reached from a button: a failing reader or window must not crash the app.
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.exception("Opening the %s post-processing window failed", kind)
        QMessageBox.warning(hub, "Post-processing", f"Could not read the data:\n{e}")
        return False
    windows = getattr(hub, "postproc_windows", None)
    if windows is None:
        windows = hub.postproc_windows = []
    windows.append(dialog)
    # Freed once closed, with its figure and data, rather than kept by the hub.
    dialog.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
    dialog.finished.connect(lambda *_a, d=dialog: forget_postproc_window(hub, d))
    dialog.destroyed.connect(lambda *_a, d=dialog: forget_postproc_window(hub, d))
    dialog.show()
    return True


def forget_postproc_window(hub, dialog):
    """Remove *dialog*, closed or deleted, from the hub's open post-processing windows."""
    windows = getattr(hub, "postproc_windows", None)
    if windows:
        windows[:] = [w for w in windows if w is not dialog]


class PostProcessingDialog(QDialog):
    """Lists what the loaded vasprun.xml holds beyond the bands; opens the chosen one."""

    def __init__(self, hub):
        super().__init__(hub)
        self.hub = hub
        self.setWindowTitle("Post-processing")
        self.resize(520, 300)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("In this vasprun.xml and its folder:"))
        self.list = QListWidget()
        self.list.itemDoubleClicked.connect(self.open_selected)
        layout.addWidget(self.list, 1)
        self.lbl_empty = QLabel(
            "Nothing here: run VASP with LORBIT (projections), IBRION 5-8 "
            "(phonons) or LOPTICS / LEPSILON (dielectric function), or keep "
            "CHGCAR / LOCPOT / ELFCAR / PARCHG, an OUTCAR with elastic "
            "constants or NEB image folders beside the vasprun.xml."
        )
        self.lbl_empty.setWordWrap(True)
        layout.addWidget(self.lbl_empty)
        row = QHBoxLayout()
        row.addStretch()
        self.btn_open = QPushButton("Open")
        self.btn_open.clicked.connect(self.open_selected)
        row.addWidget(self.btn_open)
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        row.addWidget(btn_close)
        layout.addLayout(row)
        self.refresh()

    def refresh(self):
        self.list.clear()
        parser = getattr(self.hub, "parser", None)
        found = list(postproc.available(parser)) if parser else []
        for source in EXTRA_SOURCES:
            found.extend(source(self.hub))
        for kind, title in found:
            item = QListWidgetItem(title)
            item.setData(Qt.ItemDataRole.UserRole, kind)
            self.list.addItem(item)
        has = self.list.count() > 0
        self.lbl_empty.setVisible(not has)
        self.btn_open.setEnabled(has)
        if has:
            self.list.setCurrentRow(0)

    def open_selected(self, *_args):
        item = self.list.currentItem()
        if item is not None:
            open_postproc_window(self.hub, item.data(Qt.ItemDataRole.UserRole))


# Registers the windows for the files beside vasprun.xml (after WINDOWS exists).
# pylint: disable=wrong-import-position,unused-import,cyclic-import
from . import extra_windows  # noqa: F401  # isort: skip

# pylint: enable=wrong-import-position,unused-import,cyclic-import
