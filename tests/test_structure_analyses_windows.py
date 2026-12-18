"""
tests/test_structure_analyses_windows.py

Where the windows show the new analyses: the RDF / MSD tab of an MD run, the
effective masses under the band structure and the space group in Properties.
"""

import csv
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import pytest

pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_structure_windows")
T = gui_harness.load_isolated("traj_analysis")
PANEL = gui_harness.load_isolated("md_structure_panel")
BANDS = gui_harness.load_isolated("bands_analysis")
PROPS = gui_harness.load_isolated("property_analysis")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def sample(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    parser = P.VASPParser()
    with open(path, encoding="latin-1") as f:
        parser.load_from_memory(f.read(), path)
    return parser.data, path


def panel(steps, show=True):
    with patch.object(PANEL, "Figure", MagicMock()):
        p = PANEL.StructurePanel(steps)
    if show:
        p.update_plot()  # what showing the tab does
    return p


def _figure():
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return fig


class TestTrajectoryTab(unittest.TestCase):
    def setUp(self):
        for target in (T, PANEL):
            patcher = patch.object(target, "Figure", return_value=_figure())
            patcher.start()
            self.addCleanup(patcher.stop)

    def test_md_run_has_the_tab(self):
        data, _path = sample("si_md")
        dlg = T.TrajectoryResultDialog(MagicMock(), data["scan_steps"], context=None)
        self.assertIsNotNone(dlg.structure_panel)

    def test_relaxation_has_none(self):
        data, _path = sample("si_relax")
        dlg = T.TrajectoryResultDialog(MagicMock(), data["scan_steps"], context=None)
        self.assertIsNone(dlg.structure_panel)


class TestComputedOnDemand(unittest.TestCase):
    def test_nothing_until_shown(self):
        data, _path = sample("si_md")
        p = panel(data["scan_steps"], show=False)
        self.assertFalse(p.computed)
        self.assertIsNone(p.result)

    def test_failure_is_reported_not_raised(self):
        data, _path = sample("si_md")
        p = panel(data["scan_steps"], show=False)
        with patch.object(
            PANEL.md_structure, "rdf", side_effect=MemoryError("too big")
        ):
            p.update_plot()
        self.assertIn("Could not compute", p.lbl_summary.text())
        self.assertIsNone(p.result)


class TestStructurePanel(unittest.TestCase):
    def setUp(self):
        self.data, self.path = sample("si_md")
        self.p = panel(self.data["scan_steps"])

    def test_rdf_first(self):
        self.assertEqual(self.p.combo_kind.currentText(), PANEL.RDF)
        self.assertEqual(self.p.result["frames"], 30)
        self.assertIn("Averaged over 30 steps", self.p.lbl_summary.text())
        # r max 6 A is beyond half the 5.43 A cell: the note says so.
        self.assertIn("periodic copies", self.p.lbl_summary.text())

    def test_skip_and_rmax(self):
        self.p.spin_skip.setValue(10)
        self.p.spin_rmax.setValue(2.5)
        self.p.update_plot()
        self.assertEqual(self.p.result["frames"], 20)
        self.assertNotIn("periodic copies", self.p.lbl_summary.text())

    def test_msd_and_diffusion(self):
        self.p.combo_kind.setCurrentIndex(1)
        self.p.update_plot()
        self.assertIn("All", self.p.result["msd"])
        self.assertIn("D = ", self.p.lbl_summary.text())
        self.assertIn("cm²/s", self.p.lbl_summary.text())

    def test_unknown_pair(self):
        self.p.combo_a.addItem("Kr")
        self.p.combo_a.setCurrentIndex(self.p.combo_a.count() - 1)
        self.p.update_plot()
        self.assertIsNone(self.p.result)
        self.assertIn("No atoms", self.p.lbl_summary.text())

    def test_export_both(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "rdf.csv")
            with (
                patch.object(
                    PANEL.QFileDialog, "getSaveFileName", return_value=(out, "")
                ),
                patch.object(PANEL, "notify"),
            ):
                self.p.export_csv()
                with open(out, encoding="utf-8") as f:
                    rows = list(csv.reader(f))
                self.assertEqual(rows[0], ["r (Angstrom)", "g(r)", "n(r)"])
                self.assertEqual(len(rows), 1 + len(self.p.result["r"]))
                self.p.combo_kind.setCurrentIndex(1)
                self.p.update_plot()
                self.p.export_csv()
                with open(out, encoding="utf-8") as f:
                    rows = list(csv.reader(f))
                self.assertEqual(rows[0], ["t (ps)", "MSD All (Angstrom^2)"])
                self.assertEqual(len(rows), 31)

    def test_export_cancelled_and_failing(self):
        with patch.object(PANEL.QFileDialog, "getSaveFileName", return_value=("", "")):
            self.p.export_csv()
        with tempfile.TemporaryDirectory() as tmp:
            bad = os.path.join(tmp, "missing", "x.csv")
            with (
                patch.object(
                    PANEL.QFileDialog, "getSaveFileName", return_value=(bad, "")
                ),
                patch.object(PANEL.QMessageBox, "critical") as critical,
            ):
                self.p.export_csv()
            critical.assert_called_once()
        self.p.result = None
        self.p.export_csv()  # nothing to write


class TestEffectiveMassText(unittest.TestCase):
    def test_si_bands_label_names_the_directions(self):
        data, path = sample("si_bands")
        with patch.object(BANDS, "Figure", MagicMock()):
            dlg = BANDS.BandsDialog(None, data, path)
        text = dlg.lbl_masses.text()
        self.assertTrue(text.startswith("Effective mass (m_e) along the path: CBM "))
        # The CBM lies on Gamma-X; the VBM at Gamma, between L and X.
        self.assertIn("toward Γ", text)
        self.assertIn("toward X", text)
        self.assertIn("toward L", text)
        self.assertNotIn("(", text.split("CBM", 1)[1].split(";")[0])

    def test_unreliable_in_brackets_and_inf(self):
        result = {
            "gap": {"vbm": {"k_index": 0}, "cbm": {"k_index": 2}},
            "vbm": [{"direction": 1, "mass": 0.3, "reliable": False}],
            "cbm": [{"direction": -1, "mass": float("inf"), "reliable": False}],
        }
        text = BANDS.effective_mass_text(
            result, {}, [[0, 0, 0], [0.1, 0, 0], [0.2, 0, 0]]
        )
        self.assertIn("CBM (inf) backward", text)
        self.assertIn("VBM (0.30) forward", text)

    def test_nothing(self):
        self.assertEqual(BANDS.effective_mass_text(None), "")
        empty = {
            "gap": {"vbm": {"k_index": 0}, "cbm": {"k_index": 0}},
            "vbm": [],
            "cbm": [],
        }
        self.assertEqual(BANDS.effective_mass_text(empty), "")

    def test_scf_grid_has_no_masses(self):
        data, path = sample("si_scf")
        with patch.object(BANDS, "Figure", MagicMock()):
            dlg = BANDS.BandsDialog(None, data, path)
        self.assertIsNone(dlg.masses)
        self.assertEqual(dlg.lbl_masses.text(), "")


class TestSpaceGroupRow(unittest.TestCase):
    def test_crystal(self):
        pytest.importorskip("spglib")
        data, _path = sample("si_scf")
        rows = dict(PROPS.property_rows(data))
        self.assertEqual(
            rows["Space group"], "Fd-3m (No. 227, cubic); spglib, by element"
        )

    def test_molecule_in_a_box_has_none(self):
        data, _path = sample("h2o_relax")
        self.assertNotIn("Space group", dict(PROPS.property_rows(data)))

    def test_without_spglib(self):
        data, _path = sample("si_scf")
        with patch.object(PROPS, "space_group", return_value=None):
            self.assertNotIn("Space group", dict(PROPS.property_rows(data)))
