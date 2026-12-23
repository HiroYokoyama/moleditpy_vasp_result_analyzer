"""Bands window: the eigenvalues in vasprun.xml at each k point.

For a ``bands`` run (line-mode KPOINTS) the k points follow the path, and the
plot is a band structure along the path length; so is it for the weight-0
points of a hybrid-functional run, which lists the grid and then the path.
For an SCF run they are the irreducible k points of the grid, and the plot is
a per-k-point listing. Energies can be shifted so that the Fermi level is
zero. A non-SCF run (ICHARG >= 10) has no Fermi level of its own: VASP's
E-fermi there was bisected again on that run's k points. An insulator is then
measured from its valence band maximum, and a metal from that E-fermi, which
the window says is not the Fermi level along a band path. A VASP 6 run with a
KPOINTS_OPT file draws those k points; the gap line stays the SCF grid's.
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
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from . import bandgap, effective_mass, klabels
from .utils import get_default_export_path, notify

_SPIN_STYLE = {
    "none": ("#1f4e9c", "-"),
    "up": ("#1f4e9c", "-"),
    "down": ("#c0392b", "--"),
}


def path_distances(kpoints, jumps=None):
    """Cumulative distance along the k points (units of 2pi/alat).

    A step across a jump of the path (*jumps* holds the index of the point
    before it) adds nothing, so both ends of the jump share one x. A point
    with a non-finite coordinate keeps the distance so far, and the next step
    is measured from the last finite point.
    """
    jumps = jumps or ()
    out = []
    total = 0.0
    last = None
    for i, k in enumerate(kpoints):
        finite = len(k) == 3 and all(math.isfinite(v) for v in k)
        if finite:
            if last is not None and (i - 1) not in jumps:
                total += math.dist(k, last)
            last = k
        out.append(total)
    return out


def split_at_jumps(xs, ys, jumps):
    """[(xs, ys)] pieces of one line, cut where the path jumps (no line across)."""
    pieces = []
    start = 0
    for i in sorted(j for j in (jumps or ()) if 0 <= j < len(xs) - 1):
        pieces.append((xs[start : i + 1], ys[start : i + 1]))
        start = i + 1
    pieces.append((xs[start:], ys[start:]))
    return [piece for piece in pieces if piece[0]]


#: The name of a non-SCF run's E-fermi wherever it serves as a reference level.
NSCF_FERMI_NAME = "E-fermi of this non-SCF run"


def reference_level(data):
    """(energy in eV, name) of the level to put at zero, or (None, "").

    The Fermi energy of an SCF run; else the E-fermi of a non-SCF run, named
    so that it is not taken for the Fermi level.
    """
    if data.get("fermi_energy_ev") is not None:
        if data.get("fermi_of_one_spin"):
            return data["fermi_energy_ev"], "Fermi energy of one spin only (NUPDOWN)"
        return data["fermi_energy_ev"], "Fermi energy"
    if data.get("nscf_fermi_energy_ev") is not None:
        return data["nscf_fermi_energy_ev"], NSCF_FERMI_NAME
    return None, ""


def reference_levels(data):
    """({channel: energy in eV}, name) of the level to put at zero per channel.

    One level serves every channel; a spin-polarized metal run with a fixed
    magnetization has a Fermi energy of its own for each spin, and each
    channel is then measured from its own. ({}, "") when there is none.
    """
    if data.get("fermi_energy_ev") is None:
        both = data.get("fermi_energies_ev") or []
        if len(both) == 2 and all(v is not None and math.isfinite(v) for v in both):
            return {"up": both[0], "down": both[1]}, "Fermi energy of each spin"
    level, name = reference_level(data)
    if level is not None:
        return {"none": level, "up": level, "down": level}, name
    return {}, ""


def bands_reference(data, gap):
    """({channel: energy}, name, note) of the Bands window's zero.

    An insulator with no Fermi energy of its own (a non-SCF run) is measured
    from its valence band maximum; a non-SCF metal from that run's E-fermi,
    with a *note* saying that it is not the Fermi level.
    """
    references, name = reference_levels(data)
    if name and name != NSCF_FERMI_NAME:
        return references, name, ""
    insulator = gap and not gap.get("metal") and gap.get("gap") is not None
    if gap and gap.get("vbm") and (insulator or not references):
        vbm = gap["vbm"]["energy"]
        return {"none": vbm, "up": vbm, "down": vbm}, "valence band maximum", ""
    if name == NSCF_FERMI_NAME:
        note = (
            "Zero: the E-fermi of this non-SCF run (ICHARG >= 10), which VASP "
            "bisected again on this run's own k points. Along a band path it is "
            "not the Fermi level: take E-fermi from the SCF run (its OUTCAR or "
            "vasprun.xml)."
        )
        return references, name, note
    return references, name, ""


def path_view(data):
    """(bands, kpoint_list, indices) of the k points to draw as a band path.

    A hybrid-functional run lists the grid with weights and then the path
    with weight 0: only those points (``band_path_indices``) are the path.
    Every other run keeps all its k points; *indices* is then None.
    """
    bands = data["bands"]
    indices = [
        i for i in data.get("band_path_indices") or [] if i < len(bands["kpoints"])
    ]
    if len(indices) < 2:
        return bands, data.get("kpoint_list") or [], None
    listed = data.get("kpoint_list") or []
    view = {
        "kpoints": [bands["kpoints"][i] for i in indices],
        "eigenvalues": {
            channel: [per_k[i] for i in indices if i < len(per_k)]
            for channel, per_k in bands["eigenvalues"].items()
        },
    }
    return view, [listed[i] for i in indices if i < len(listed)], indices


def kpoints_opt_view(data):
    """(bands, kpoint_list, is_path) of VASP 6's KPOINTS_OPT set, or None without one.

    VASP computes these k points after the SCF, from its density; the gap,
    the DOS and the Fermi energy stay those of the SCF grid.
    """
    opt = data.get("bands_kpoints_opt") or {}
    if not opt.get("kpoints") or not opt.get("eigenvalues"):
        return None
    view = {"kpoints": opt["kpoints"], "eigenvalues": opt["eigenvalues"]}
    return view, opt.get("kpoint_list") or [], bool(opt.get("is_path"))


def kpoints_opt_text(data, edge_gap):
    """One line on what the Bands window draws for a run with KPOINTS_OPT."""
    n = len(data["bands_kpoints_opt"]["kpoints"])
    path = gap_text(edge_gap).replace("Band gap: ", "", 1)
    return (
        f"Drawn: the {n} KPOINTS_OPT k points (non-self-consistent, from the SCF"
        f" density); band gap among them: {path}. The line above is the SCF grid's."
    )


def view_index(k_index, indices, kpoints, tol=1e-6):
    """The position of full k point *k_index* among the drawn *indices*, or None.

    A point off the path (an edge at a grid point) is found on the path when
    the path has the same k point.
    """
    if indices is None:
        return k_index
    if k_index in indices:
        return indices.index(k_index)
    if not 0 <= k_index < len(kpoints):
        return None
    for pos, i in enumerate(indices):
        if i < len(kpoints) and math.dist(kpoints[i], kpoints[k_index]) < tol:
            return pos
    return None


def path_jumps(kpoints, precision, is_path, input_jumps, exact=False):
    """{i: the path jumps from point i to i + 1} for the Bands window.

    Jumps of a VASP line-mode KPOINTS (*exact*) are taken as written; other
    input jumps must also be long steps; a path with no input to tell gets
    adjacent corners with a long step between them.
    """
    if exact:
        return set(input_jumps or ())
    if is_path and input_jumps is None:
        return klabels.detect_jumps(
            kpoints, klabels.path_vertices(kpoints, precision=precision)
        )
    if input_jumps:
        return klabels.long_jumps(kpoints, input_jumps)
    return set()


def band_series(bands, use_distance=True, shift=0.0, kpoints=None, jumps=None):
    """{channel: (xs, [band values per band index])} ready to draw.

    *shift* is one energy for every channel or {channel: energy}; *kpoints*
    (default: the bands' own) and *jumps* set the path length.
    """
    if kpoints is None:
        kpoints = bands["kpoints"]
    xs = (
        path_distances(kpoints, jumps)
        if use_distance
        else list(range(1, len(kpoints) + 1))
    )
    series = {}
    for channel, per_k in bands["eigenvalues"].items():
        if not per_k:
            continue
        # A cut-off output can leave a channel with fewer k points (or bands).
        n_k = min(len(xs), len(per_k))
        n_bands = min(len(v) for v in per_k[:n_k]) if n_k else 0
        if not n_bands:
            continue
        offset = shift.get(channel, 0.0) if isinstance(shift, dict) else shift
        lines = [[per_k[k][b] - offset for k in range(n_k)] for b in range(n_bands)]
        series[channel] = (xs[:n_k], lines)
    return series


def _toward(edge_index, direction, labels, kpoints):
    """The name of the next labelled point from *edge_index* along *direction*.

    A label on the edge's own k point (the end of one segment and the start
    of the next) is not a direction.
    """
    names = sorted(labels.items(), reverse=direction < 0)
    here = kpoints[edge_index] if edge_index < len(kpoints) else None
    for index, name in names:
        if (index - edge_index) * direction <= 0 or not name:
            continue
        if (
            here is not None
            and index < len(kpoints)
            and math.dist(kpoints[index], here) < 1e-6
        ):
            continue
        return f"toward {name}"
    return "forward" if direction > 0 else "backward"


def effective_mass_text(result, labels=None, kpoints=()):
    """One line of the masses at the VBM and CBM, or "" when there are none.

    A mass in brackets is unreliable: the path is too coarse there, or the
    edge is not the extremum along that direction.
    """
    if not result:
        return ""
    labels = labels or {}
    parts = []
    for key in ("cbm", "vbm"):
        edge = result["gap"][key]["k_index"]
        values = []
        for entry in result.get(key) or []:
            mass = entry["mass"]
            text = "inf" if math.isinf(mass) else f"{mass:.2f}"
            if not entry["reliable"]:
                text = f"({text})"
            values.append(
                f"{text} {_toward(edge, entry['direction'], labels, kpoints)}"
            )
        if values:
            touching = (result.get("degenerate") or {}).get(key, 1)
            which = ""
            if touching > 1:
                outer = "upper" if key == "vbm" else "lower"
                which = f" ({touching} bands touch; the {outer} one)"
            parts.append(f"{key.upper()}{which} " + ", ".join(values))
    if not parts:
        return ""
    return "Effective mass (m_e) along the path: " + "; ".join(parts)


def gap_text(gap):
    """One line on the band gap for the Bands window."""
    if not gap:
        return "Band gap: occupations not known"
    if gap.get("metal"):
        return f"Band gap: {bandgap.metal_text(gap)}"
    if gap.get("gap") is None:
        return "Band gap: no empty band computed"
    text = f"Band gap: {gap['gap']:.4f} eV ({bandgap.gap_kind(gap)})"
    direct = gap.get("direct_gap")
    if direct and not gap["direct"]:
        same = " (same spin)" if direct.get("channel") in ("up", "down") else ""
        text += f", smallest direct gap{same} {direct['gap']:.4f} eV"
    return text


class BandsDialog(QDialog):
    """Plots the eigenvalues of each band against the k points."""

    def __init__(self, parent, data, output_path=None):
        super().__init__(parent)
        self.data = data
        opt = kpoints_opt_view(data)
        self.kpoints_opt = opt is not None
        if opt is not None:
            # VASP 6's KPOINTS_OPT set is the band structure; the SCF grid gives the gap.
            self.bands, view_list, opt_path = opt
            self.view_indices = None
        else:
            # The gap uses every k point; the plot only the path of a hybrid run.
            self.bands, view_list, self.view_indices = path_view(data)
        self.ibrav = klabels.bravais_index(data)
        self.axes = klabels.axes_in_alat(data)
        self.kpoints, self.k_precision = klabels.path_kpoints(
            dict(data, bands=self.bands, kpoint_list=view_list)
        )
        self.input_path, self.input_labels, input_jumps, exact = (
            self._find_input_labels(output_path)
        )
        self.setWindowTitle("Bands (KPOINTS_OPT)" if self.kpoints_opt else "Bands")
        self.resize(760, 560)
        if self.kpoints_opt:
            is_path = opt_path
        else:
            is_path = (
                data.get("calculation") == "bands" or self.view_indices is not None
            )
        self.gap = bandgap.band_gap(data)
        # The edges marked on the plot: among the k points drawn.
        self.edge_gap = (
            bandgap.band_gap(dict(data, bands=self.bands))
            if self.kpoints_opt
            else self.gap
        )
        self.references, self.reference_name, reference_note = bands_reference(
            data, self.gap
        )
        self.reference = next(iter(self.references.values()), None)
        self.jumps = path_jumps(
            self.kpoints, self.k_precision, is_path, input_jumps, exact
        )

        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("X axis:"))
        self.combo_x = QComboBox()
        self.combo_x.addItem("Path length (2π/alat)", True)
        self.combo_x.addItem("k-point index", False)
        self.combo_x.setCurrentIndex(0 if is_path else 1)
        self.combo_x.currentIndexChanged.connect(self.update_plot)
        controls.addWidget(self.combo_x)
        self.chk_shift = QCheckBox(
            f"Zero at the {self.reference_name}"
            if self.reference_name
            else "Zero at E_F"
        )
        self.chk_shift.setEnabled(self.reference is not None)
        self.chk_shift.setChecked(self.reference is not None)
        if reference_note:
            self.chk_shift.setToolTip(reference_note)
        self.chk_shift.toggled.connect(self.update_plot)
        controls.addWidget(self.chk_shift)
        controls.addStretch()
        btn_csv = QPushButton("Export CSV...")
        btn_csv.clicked.connect(self.export_csv)
        controls.addWidget(btn_csv)
        layout.addLayout(controls)

        # k-point labels along the path; a grid of an SCF run has no corners.
        labels_row = QHBoxLayout()
        self.chk_corners = QCheckBox("Path corners")
        self.chk_corners.setToolTip("Vertical lines where the k path changes direction")
        self.chk_corners.setChecked(is_path)
        self.chk_corners.toggled.connect(self.update_plot)
        labels_row.addWidget(self.chk_corners)
        labels_row.addWidget(QLabel("Labels:"))
        self.combo_labels = QComboBox()
        self.combo_labels.addItem("Names", "names")
        self.combo_labels.addItem("Coordinates (2π/alat)", "coordinates")
        self.combo_labels.addItem("None", "none")
        self.combo_labels.setToolTip(
            "Names: from the KPOINTS file beside vasprun.xml (the name after "
            "each corner), else Γ, else the coordinates"
        )
        self.combo_labels.setCurrentIndex(0 if is_path else 2)
        self.combo_labels.currentIndexChanged.connect(self.update_plot)
        labels_row.addWidget(self.combo_labels)
        self.chk_input = QCheckBox(
            f"Names from {os.path.basename(self.input_path)}"
            if self.input_path
            else "Names from KPOINTS"
        )
        self.chk_input.setChecked(bool(self.input_labels))
        self.chk_input.setEnabled(bool(self.input_labels))
        self.chk_input.setToolTip(
            "Names after the corner coordinates, such as '0.5 0.5 0.5 ! L'"
            if self.input_labels
            else "No KPOINTS beside vasprun.xml with named corners of this path"
        )
        self.chk_input.toggled.connect(self.update_plot)
        labels_row.addWidget(self.chk_input)
        labels_row.addStretch()
        for widget in (self.chk_corners, self.combo_labels, self.chk_input):
            widget.setEnabled(widget.isEnabled() and is_path)
        layout.addLayout(labels_row)

        self.lbl_gap = QLabel(gap_text(self.gap))
        self.lbl_gap.setToolTip(
            "From the k points computed: a path or grid can miss the true edges"
        )
        layout.addWidget(self.lbl_gap)
        self.masses = (
            effective_mass.masses(data, self.bands, self.jumps) if is_path else None
        )
        self.lbl_masses = QLabel(
            effective_mass_text(self.masses, self.input_labels, self.bands["kpoints"])
        )
        self.lbl_masses.setWordWrap(True)
        self.lbl_masses.setToolTip(
            "Curvature of the band through the edge point and the next two points "
            "of the path on each side (hbar^2 / (d2E/dk2)). The result depends on "
            "the spacing of the path; a value in brackets is unreliable (the "
            "points leave the parabolic part, or the edge lies between points). "
            "Holes are given positive."
        )
        self.lbl_masses.setVisible(bool(self.lbl_masses.text()))
        layout.addWidget(self.lbl_masses)
        if self.kpoints_opt:
            self.lbl_kpoints_opt = QLabel(kpoints_opt_text(data, self.edge_gap))
            self.lbl_kpoints_opt.setWordWrap(True)
            layout.addWidget(self.lbl_kpoints_opt)
        if reference_note:
            self.lbl_reference = QLabel(reference_note)
            self.lbl_reference.setWordWrap(True)
            layout.addWidget(self.lbl_reference)

        self.figure = Figure(figsize=(6, 4), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.ax = self.figure.add_subplot(111)
        layout.addWidget(NavigationToolbar(self.canvas, self))
        layout.addWidget(self.canvas, 1)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
        self.update_plot()

    def _find_input_labels(self, output_path):
        """(input path, {k index: label}, jumps, exact) from the input beside the output.

        The path is the first labelled input's; jumps come from the first input
        whose path matches the k points, or are None when there is none;
        *exact* says that they are written in the input (VASP line mode).
        """
        n_k = len(self.bands.get("kpoints") or [])
        named = self.data.get("input_file")
        jumps, exact = None, False
        candidates = klabels.input_candidates(output_path, named)
        if self.kpoints_opt and output_path:
            # The KPOINTS beside such a run holds the SCF grid, not these k points.
            candidates = [os.path.join(os.path.dirname(output_path), "KPOINTS_OPT")] + [
                c for c in candidates if os.path.basename(c) != "KPOINTS"
            ]
        for candidate in candidates:
            if os.path.isfile(candidate):
                path = klabels.read_input_path(candidate, n_k)
                if not path:
                    continue
                if jumps is None and path["jumps"] is not None:
                    jumps, exact = path["jumps"], bool(path.get("exact"))
                if path["labels"]:
                    if path["jumps"] is not None:
                        jumps, exact = path["jumps"], bool(path.get("exact"))
                    return candidate, path["labels"], jumps, exact
        return None, {}, jumps, exact

    def k_ticks(self, xs):
        """[(x, label)] for the path corners under the current options."""
        kpoints = self.kpoints
        n = min(len(xs), len(kpoints))
        if not n:
            return []
        vertices = klabels.path_vertices(kpoints[:n], precision=self.k_precision)
        # Both ends of a jump are corners, even where the path keeps its line,
        # and so is every point the input names, such as G between X' and X.
        vertices = sorted(
            set(vertices)
            | {i for i in self.jumps if i + 1 < n}
            | {i + 1 for i in self.jumps if i + 1 < n}
            | {i for i in self.input_labels if i < n}
        )
        mode = self.combo_labels.currentData()
        if mode == "none":
            return klabels.merged_ticks(xs, {i: "" for i in vertices})
        labels = klabels.vertex_labels(
            kpoints,
            vertices,
            mode,
            self.input_labels if self.chk_input.isChecked() else None,
            self.ibrav,
            self.axes,
        )
        return klabels.merged_ticks(xs, labels)

    def _shift(self):
        """{channel: energy} to subtract, empty when unshifted."""
        if self.references and self.chk_shift.isChecked():
            return dict(self.references)
        return {}

    def update_plot(self, *_args):
        """Redraw every band, spin channels in their own colour."""
        use_distance = bool(self.combo_x.currentData())
        shift = self._shift()
        self.ax.clear()
        series = band_series(self.bands, use_distance, shift, self.kpoints, self.jumps)
        # Lines stop at a jump of the path; the k-point index axis has no path.
        jumps = self.jumps if use_distance else ()
        for channel, (xs, lines) in series.items():
            colour, style = _SPIN_STYLE.get(channel, _SPIN_STYLE["none"])
            for n, ys in enumerate(lines):
                label = None
                if n == 0 and channel in ("up", "down"):
                    label = f"spin {channel}"
                for piece_xs, piece_ys in split_at_jumps(xs, ys, jumps):
                    self.ax.plot(
                        piece_xs,
                        piece_ys,
                        color=colour,
                        linestyle=style,
                        # One dot per computed k point: the path between them
                        # is only a straight line drawn by the plot.
                        marker="o",
                        markersize=3,
                        linewidth=1.2,
                        label=label,
                    )
                    label = None
        xs_all = None
        for xs, _lines in series.values():
            xs_all = xs
            break
        if xs_all and self.chk_corners.isEnabled():
            ticks = self.k_ticks(xs_all)
            if self.chk_corners.isChecked():
                for x, _label in ticks:
                    self.ax.axvline(x, color="#999999", linewidth=0.8, zorder=0)
            if any(label for _x, label in ticks):
                self.ax.set_xticks([x for x, _label in ticks])
                self.ax.set_xticklabels([label for _x, label in ticks])
            low, high = xs_all[0], xs_all[-1]
            if ticks and math.isfinite(low) and math.isfinite(high) and high > low:
                self.ax.set_xlim(low, high)
        self._draw_reference_lines(shift)
        edges = self._draw_band_edges(series, shift)
        if edges or "up" in self.bands["eigenvalues"]:
            self.ax.legend(loc="best", fontsize=9)
        self.ax.set_xlabel("Path length (2π/alat)" if use_distance else "k-point index")
        self.ax.set_ylabel("E - E_ref (eV)" if shift else "Energy (eV)")
        self.ax.set_title(
            "Band Structure" if use_distance else "Eigenvalues per k point"
        )
        self.ax.grid(True, linestyle="--", alpha=0.4)
        self.figure.tight_layout()
        self.canvas.draw()

    def _draw_band_edges(self, series, shift):
        """Markers on the valence band maximum and conduction band minimum."""
        gap = self.edge_gap
        if not gap or gap.get("metal") or gap.get("gap") is None:
            return False
        drawn = False
        for key, colour in (("vbm", "#2e8b57"), ("cbm", "#d2691e")):
            edge = gap[key]
            xs = series.get(edge["channel"], (None,))[0]
            # The edge's index counts every k point; the plot may hold only a path.
            if self.kpoints_opt:
                at = edge["k_index"]  # found among the drawn k points themselves
            else:
                at = view_index(
                    edge["k_index"], self.view_indices, self.data["bands"]["kpoints"]
                )
            if not xs or at is None or at >= len(xs):
                continue
            y = edge["energy"] - shift.get(edge["channel"], 0.0)
            self.ax.plot(
                [xs[at]],
                [y],
                marker="D",
                markersize=8,
                color=colour,
                linestyle="none",
                zorder=5,
                label=key.upper(),
            )
            drawn = True
        return drawn

    def _draw_reference_lines(self, shift):
        """The reference level(s): one line, or one per spin in its colour."""
        levels = {
            channel: self.references[channel] - shift.get(channel, 0.0)
            for channel in self.bands["eigenvalues"]
            if channel in self.references
        } or {
            channel: level - shift.get(channel, 0.0)
            for channel, level in self.references.items()
        }
        drawn = []
        for channel, level in levels.items():
            if any(abs(level - other) < 1e-9 for other in drawn):
                continue
            drawn.append(level)
            colour = "#888888"
            if len(set(levels.values())) > 1:
                colour = _SPIN_STYLE.get(channel, _SPIN_STYLE["none"])[0]
            self.ax.axhline(level, color=colour, linestyle=":", linewidth=1)

    def export_csv(self):
        """Write one row per k point and channel, one column per band.

        Energies are in eV and unshifted, with the reference level of the
        plot (when there is one) in a column of its own.
        """
        owner = self.parent()
        default_path = get_default_export_path(
            getattr(owner, "file_path", ""), suffix="_bands", extension=".csv"
        )
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Bands", default_path, "CSV Files (*.csv)"
        )
        if not path:
            return
        kpoints = self.kpoints
        distances = path_distances(kpoints, self.jumps)
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                width = max(
                    (
                        len(v)
                        for per_k in self.bands["eigenvalues"].values()
                        for v in per_k
                    ),
                    default=0,
                )
                # The bands are written unshifted; the reference level of
                # each row says what the plot puts at zero.
                level_header = (
                    [f"{self.reference_name[:1].upper()}{self.reference_name[1:]} (eV)"]
                    if self.references
                    else []
                )
                writer.writerow(
                    [
                        "Spin",
                        "k index",
                        "kx (2π/alat)",
                        "ky (2π/alat)",
                        "kz (2π/alat)",
                        "Path length (2π/alat)",
                    ]
                    + level_header
                    + [f"Band {n + 1} (eV)" for n in range(width)]
                )
                for channel, per_k in self.bands["eigenvalues"].items():
                    level = (
                        [self.references.get(channel, "")] if self.references else []
                    )
                    for i, values in enumerate(per_k):
                        k = kpoints[i] if i < len(kpoints) else ["", "", ""]
                        d = distances[i] if i < len(distances) else ""
                        writer.writerow([channel, i + 1, *k, d, *level, *values])
            notify(owner, f"Saved {path}")
        except OSError as e:
            logging.error("Writing the bands CSV failed: %s", e)
            QMessageBox.critical(self, "Export Error", str(e))
