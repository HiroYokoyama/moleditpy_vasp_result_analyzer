"""
tests/test_dialogs_round2.py

The MD and Cell tabs of the Optimization / MD window (md_analysis,
cell_analysis) and the copyable tables they share (tables), against the Qt
stand-ins of gui_harness, on the real VASP outputs of tests/sample_outputs.

The expected numbers are VASP's own: OSZICAR's T=, E=, F= and EK= of the NVE
run, and OUTCAR's lengths of the cell vectors, cell volumes and external
pressures of the vc-relax; POTIM = 2 fs from its INCAR.
"""

import csv
import os
import re
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

MD = gui_harness.load_isolated("md_analysis")
CELL = gui_harness.load_isolated("cell_analysis")
TAB = gui_harness.load_isolated("tables")
P = load_standalone_parser("vasp_dialogs_round2_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

#: OSZICAR line of an MD step: step, T, E (conserved), F (potential), EK (kinetic).
_MD_LINE = re.compile(
    r"^\s*(\d+)\s+T=\s*(\S+)\s+E=\s*(\S+)\s+F=\s*(\S+)\s+E0=\s*\S+\s+EK=\s*(\S+)",
    re.MULTILINE,
)
POTIM_PS = 0.002

#: si_vcrelax/OUTCAR, one per ionic step: length of the vectors (A),
#: volume of cell (A^3) and external pressure (kB). The fcc cell keeps 60 deg.
VCRELAX = [
    (3.959797975, 43.90, -54.92),
    (3.816049754, 39.29, 38.54),
    (3.866534417, 40.87, 0.01),
]


def steps(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    parser = P.VASPParser()
    with open(path, encoding="latin-1") as f:
        parser.load_from_memory(f.read(), path)
    return parser.data["scan_steps"], path


def oszicar_md(case):
    with open(os.path.join(SAMPLES, case, "OSZICAR"), encoding="latin-1") as f:
        return [
            (int(n), float(t), float(e), float(fe), float(ek))
            for n, t, e, fe, ek in _MD_LINE.findall(f.read())
        ]


def least_squares_slope(xs, ys):
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum(
        (x - mx) ** 2 for x in xs
    )


class _PanelCase(unittest.TestCase):
    module = None

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        self.figure = MagicMock()
        self.ax = self.figure.add_subplot.return_value
        self.tables = []
        make_table = self.module._make_table

        def keep(*args, **kwargs):
            table = make_table(*args, **kwargs)
            self.tables.append(table)
            return table

        for patcher in (
            patch.object(self.module, "Figure", return_value=self.figure),
            patch.object(self.module, "_make_table", side_effect=keep),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def column(self, c):
        table = self.tables[-1]
        return [table.item(r, c).text() for r in range(table.rowCount())]

    def export(self, panel, path):
        with patch.object(
            self.module.QFileDialog, "getSaveFileName", return_value=(path, "")
        ), patch.object(self.module, "QMessageBox") as box, patch.object(
            self.module, "notify"
        ) as note:
            panel.export_csv()
        return box, note


class TestMDPanel(_PanelCase):
    module = MD

    def setUp(self):
        super().setUp()
        md_steps, self.path = steps("si_md_nve")
        self.panel = MD.MDPanel(md_steps, output_path=self.path)
        self.osz = oszicar_md("si_md_nve")

    def test_one_row_per_oszicar_step(self):
        self.assertEqual(len(self.osz), 30)
        self.assertEqual(self.tables[-1].rowCount(), 30)
        self.assertEqual([int(s) for s in self.column(0)], [n for n, *_ in self.osz])

    def test_table_matches_oszicar(self):
        times = self.column(1)
        temps = self.column(2)
        kinetic = self.column(3)
        potential = self.column(4)
        conserved = self.column(5)
        for i, (n, t, e, fe, ek) in enumerate(self.osz):
            with self.subTest(step=n):
                self.assertAlmostEqual(float(times[i]), (n - 1) * POTIM_PS, places=5)
                # OSZICAR rounds T to whole kelvin and EK to five digits.
                self.assertAlmostEqual(float(temps[i]), t, delta=0.5)
                self.assertAlmostEqual(float(kinetic[i]), ek, delta=5e-6)
                self.assertAlmostEqual(float(potential[i]), fe, delta=1e-6)
                self.assertAlmostEqual(float(conserved[i]), e, delta=1e-6)

    def test_summary_mean_temperature_and_drift(self):
        text = self.panel.lbl_summary.text()
        match = re.search(
            r"Mean temperature ([-\d.]+) K \(after step 1\), "
            r"conserved-energy drift ([-\d.]+) meV/ps",
            text,
        )
        self.assertIsNotNone(match, text)
        temps = [t for _, t, *_ in self.osz]
        self.assertAlmostEqual(float(match.group(1)), sum(temps[1:]) / 29, delta=0.5)
        drift = least_squares_slope(
            [(n - 1) * POTIM_PS for n, *_ in self.osz], [e for _, _, e, _, _ in self.osz]
        )
        self.assertAlmostEqual(float(match.group(2)), drift * 1000, delta=0.05)

    def test_default_plot_is_temperature_against_time(self):
        self.assertEqual(self.panel.combo.currentText(), "Temperature (K)")
        xs, ys = self.ax.plot.call_args[0][:2]
        self.assertEqual(len(xs), 30)
        self.assertAlmostEqual(xs[-1], 29 * POTIM_PS, places=9)
        for y, (_, t, *_rest) in zip(ys, self.osz):
            self.assertAlmostEqual(y, t, delta=0.5)
        self.ax.set_xlabel.assert_called_with("Time (ps)")

    def test_energy_plot_is_the_change_in_mev(self):
        self.assertEqual(self.panel.combo.count(), 5)
        index = self.panel.combo.findText("Energies, change from the start (meV)")
        self.panel.combo.setCurrentIndex(index)
        self.ax.reset_mock()
        self.panel.update_plot()
        drawn = {
            call.kwargs["label"]: call.args[1] for call in self.ax.plot.call_args_list
        }
        self.assertEqual(set(drawn), {"Kinetic", "Potential", "Conserved"})
        first, last = self.osz[0], self.osz[-1]
        self.assertAlmostEqual(drawn["Conserved"][0], 0.0)
        self.assertAlmostEqual(drawn["Conserved"][-1], (last[2] - first[2]) * 1000, delta=2e-3)
        self.assertAlmostEqual(drawn["Potential"][-1], (last[3] - first[3]) * 1000, delta=2e-3)
        self.ax.legend.assert_called_once()

    def test_csv_export(self):
        target = os.path.join(self.tmp, "md.csv")
        box, note = self.export(self.panel, target)
        box.critical.assert_not_called()
        self.assertIn(target, note.call_args[0][1])
        with open(target, encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0][0], "Step")
        self.assertEqual(rows[0][2], "Temperature (K)")
        self.assertEqual(len(rows), 31)
        last = self.osz[-1]
        self.assertEqual(int(rows[-1][0]), last[0])
        self.assertAlmostEqual(float(rows[-1][5]), last[2], delta=1e-6)

    def test_cancelled_export_writes_nothing(self):
        box, note = self.export(self.panel, "")
        note.assert_not_called()
        box.critical.assert_not_called()
        self.assertEqual(os.listdir(self.tmp), [])

    def test_unwritable_target_is_reported(self):
        blocker = os.path.join(self.tmp, "file")
        with open(blocker, "w", encoding="utf-8") as f:
            f.write("x")
        with self.assertLogs(level="ERROR") as logs:
            box, note = self.export(self.panel, os.path.join(blocker, "md.csv"))
        box.critical.assert_called_once()
        note.assert_not_called()
        self.assertIn("MD CSV", logs.output[0])

    def test_steps_without_md_data_say_so(self):
        relax_steps, _ = steps("si_relax")
        panel = MD.MDPanel(relax_steps)
        self.assertEqual(panel.lbl_summary.text(), "No MD data")
        self.assertEqual(self.tables[-1].rowCount(), 0)


class TestMDHelpers(unittest.TestCase):
    def test_series_falls_back_to_the_step_without_times(self):
        rows = [
            {"step": 1, "time_ps": None, "temperature_k": 10.0},
            {"step": 2, "time_ps": 0.5, "temperature_k": 30.0},
        ]
        lines, use_time = MD.series(rows, ("temperature_k",), relative=False)
        self.assertFalse(use_time)
        self.assertEqual(lines["temperature_k"], ([1, 2], [10.0, 30.0]))

    def test_one_step_has_no_drift(self):
        rows = [{"step": 1, "time_ps": 0.0, "temperature_k": 300.0, "constant_ev": -1.0}]
        self.assertEqual(MD.summary_text(rows), "Mean temperature 300.0 K")


class TestCellPanel(_PanelCase):
    module = CELL

    def setUp(self):
        super().setUp()
        cell_steps, self.path = steps("si_vcrelax")
        self.panel = CELL.CellPanel(cell_steps, output_path=self.path)

    def test_table_matches_outcar(self):
        self.assertEqual(self.tables[-1].rowCount(), 3)
        for c in (1, 2, 3):
            for got, (length, _v, _p) in zip(self.column(c), VCRELAX):
                self.assertAlmostEqual(float(got), length, delta=1e-5)
        for c in (4, 5, 6):
            for got in self.column(c):
                self.assertAlmostEqual(float(got), 60.0, delta=1e-3)
        for got, (_l, volume, _p) in zip(self.column(7), VCRELAX):
            self.assertAlmostEqual(float(got), volume, delta=0.005)
        for got, (_l, _v, pressure) in zip(self.column(8), VCRELAX):
            self.assertAlmostEqual(float(got), pressure, delta=0.006)

    def test_headers(self):
        self.assertEqual(
            self.tables[-1]._headers,
            ["Step", "a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)",
             "Volume (Å³)", "Pressure (kbar)"],
        )

    def test_volume_is_plotted_first(self):
        self.assertEqual(self.panel.combo.currentData(), "volume")
        xs, ys = self.ax.plot.call_args[0][:2]
        self.assertEqual(list(xs), [1, 2, 3])
        for y, (_l, volume, _p) in zip(ys, VCRELAX):
            self.assertAlmostEqual(y, volume, delta=0.005)
        self.ax.set_ylabel.assert_called_with("Volume (Å³)")

    def test_choosing_a_length(self):
        self.panel.combo.setCurrentIndex(self.panel.combo.findData("a"))
        self.ax.reset_mock()
        self.panel.update_plot()
        _xs, ys = self.ax.plot.call_args[0][:2]
        for y, (length, _v, _p) in zip(ys, VCRELAX):
            self.assertAlmostEqual(y, length, delta=1e-6)
        self.ax.set_ylabel.assert_called_with("a (Å)")

    def test_csv_export_keeps_the_symbols_for_excel(self):
        target = os.path.join(self.tmp, "cell.csv")
        box, _note = self.export(self.panel, target)
        box.critical.assert_not_called()
        with open(target, "rb") as f:
            self.assertTrue(f.read().startswith(b"\xef\xbb\xbf"))
        with open(target, encoding="utf-8-sig", newline="") as f:
            rows = list(csv.reader(f))
        self.assertEqual(rows[0][1], "a (Å)")
        self.assertEqual(len(rows), 4)
        self.assertAlmostEqual(float(rows[2][7]), VCRELAX[1][1], delta=0.005)
        self.assertAlmostEqual(float(rows[3][8]), VCRELAX[2][2], delta=0.006)

    def test_unwritable_target_is_reported(self):
        blocker = os.path.join(self.tmp, "file")
        with open(blocker, "w", encoding="utf-8") as f:
            f.write("x")
        with self.assertLogs(level="ERROR"):
            box, note = self.export(self.panel, os.path.join(blocker, "cell.csv"))
        box.critical.assert_called_once()
        note.assert_not_called()

    def test_fixed_cell_still_lists_its_steps(self):
        # si_relax: ISIF = 2, three ionic steps in OSZICAR, OUTCAR's volume 40.03.
        relax_steps, _ = steps("si_relax")
        CELL.CellPanel(relax_steps)
        self.assertEqual(self.tables[-1].rowCount(), 3)
        for got in self.column(7):
            self.assertAlmostEqual(float(got), 40.03, delta=0.005)


class TestCopyableTable(unittest.TestCase):
    def test_cells_and_headers(self):
        table = TAB._make_table(["A", "B"], [[1, "x"], [2.5, None]])
        self.assertEqual((table.rowCount(), table.columnCount()), (2, 2))
        self.assertEqual(table._headers, ["A", "B"])
        self.assertEqual(table.item(1, 0).text(), "2.5")
        self.assertEqual(table.item(1, 1).text(), "None")

    def test_copy_gives_tab_separated_rows_in_order(self):
        table = TAB._make_table(["A", "B", "C"], [["a1", "b1", "c1"], ["a2", "b2", "c2"]])
        picked = [
            types.SimpleNamespace(row=lambda r=r, c=c: r, column=lambda c=c: c,
                                  text=lambda r=r, c=c: table.item(r, c).text())
            for r, c in ((1, 2), (0, 0), (1, 0), (0, 2))
        ]
        table.selectedItems = lambda: picked
        clipboard = MagicMock()
        event = MagicMock()
        event.matches.return_value = True
        with patch.object(TAB, "QApplication") as app:
            app.clipboard.return_value = clipboard
            table.keyPressEvent(event)
        clipboard.setText.assert_called_once_with("a1\tc1\na2\tc2")

    def test_empty_selection_copies_nothing(self):
        table = TAB._make_table(["A"], [["x"]])
        table.selectedItems = MagicMock(return_value=[])
        with patch.object(TAB, "QApplication") as app:
            table._copy_selection()
        app.clipboard.assert_not_called()

    def test_weights_share_the_width(self):
        table = TAB._CopyableTable(1, 3)
        table.viewport = lambda: types.SimpleNamespace(width=lambda: 600)
        table.set_column_weights([1, 2, 3])
        self.assertEqual([table.columnWidth(c) for c in range(3)], [100, 200, 300])
        # Never narrower than 48 pixels.
        table.set_column_weights([1, 100])
        self.assertEqual(table.columnWidth(0), 48)


if __name__ == "__main__":
    unittest.main()
