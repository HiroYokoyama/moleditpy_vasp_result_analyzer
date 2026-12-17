"""
tests/test_parser_round2_windows.py

What the windows and the command line make of the second-round parser
fixes: the Bands window on a VASP 6 run with KPOINTS_OPT, the Forces window
and the summary of an improved-dimer or IRC run, and the notes on damaged
k-point rows in Properties. Expected values are worked out by hand in the
comments of tests/test_parser_round2.py.
"""

import io
import contextlib
import os
import re
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import synthetic
from _parser_loader import load_standalone_parser
from test_parser_round2 import (
    HAVE_SAMPLES,
    SAMPLES,
    opt_block,
    replace_row,
    rows_of,
    sample,
    with_ibrion,
    with_opt,
)

P = load_standalone_parser("vasp_parser_round2_windows")
BANDS = gui_harness.load_isolated("bands_analysis")
FORCES = gui_harness.load_isolated("force_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
CLI = gui_harness.load_isolated("cli")


def parse(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


def bands_dialog(data, output_path):
    """A BandsDialog with matplotlib's Figure replaced (nothing is rendered).

    The stand-in QDialog keeps no title, so the title set is recorded here.
    """
    with patch.object(BANDS, "Figure", MagicMock()):
        with patch.object(BANDS.BandsDialog, "setWindowTitle", create=True) as title:
            dlg = BANDS.BandsDialog(None, data, output_path)
    dlg.title_set = title.call_args.args[0]
    return dlg


LINE_MODE_OPT = "path\n3\nLine-mode\nreciprocal\n0 0 0 ! G\n0.5 0 0.5 ! X\n"


class TestBandsWindowKpointsOpt(unittest.TestCase):
    def setUp(self):
        self.data = parse(with_opt(opt_block())).data

    def test_draws_the_kpoints_opt_path(self):
        with tempfile.TemporaryDirectory() as tmp:
            # The KPOINTS beside it is the SCF grid; KPOINTS_OPT names the path.
            with open(os.path.join(tmp, "KPOINTS"), "w", encoding="utf-8") as f:
                f.write("grid\n0\nGamma\n4 4 4\n")
            with open(os.path.join(tmp, "KPOINTS_OPT"), "w", encoding="utf-8") as f:
                f.write(LINE_MODE_OPT)
            dlg = bands_dialog(self.data, os.path.join(tmp, "vasprun.xml"))
        self.assertTrue(dlg.kpoints_opt)
        self.assertEqual(dlg.title_set, "Bands (KPOINTS_OPT)")
        self.assertEqual(len(dlg.kpoints), 3)
        self.assertEqual(dlg.combo_x.currentIndex(), 0)  # path length
        self.assertEqual(dlg.input_labels, {0: "Γ", 2: "X"})  # G read as Γ
        self.assertEqual(dlg.chk_input.text(), "Names from KPOINTS_OPT")
        # The marked edges are the path's: 6.6 - 6.0 eV, Γ to X.
        self.assertAlmostEqual(dlg.edge_gap["gap"], 0.6, places=9)
        self.assertEqual(dlg.edge_gap["vbm"]["k_index"], 0)
        self.assertEqual(dlg.edge_gap["cbm"]["k_index"], 2)
        # The gap line is the SCF grid's, as Properties gives it.
        self.assertEqual(dlg.gap, BANDS.bandgap.band_gap(self.data))
        self.assertIn("3 KPOINTS_OPT k points", dlg.lbl_kpoints_opt.text())
        self.assertIn("0.6000 eV", dlg.lbl_kpoints_opt.text())
        self.assertEqual(dlg.references["none"], 6.2)

    def test_without_kpoints_opt_the_grid_is_drawn(self):
        data = parse(synthetic.si_scf()).data
        dlg = bands_dialog(data, "")
        self.assertFalse(dlg.kpoints_opt)
        self.assertEqual(dlg.title_set, "Bands")
        self.assertEqual(len(dlg.kpoints), len(data["bands"]["kpoints"]))
        self.assertIs(dlg.edge_gap, dlg.gap)

    def test_mesh_is_drawn_per_k_point(self):
        data = parse(with_opt(opt_block(param="Monkhorst-Pack"))).data
        dlg = bands_dialog(data, "")
        self.assertEqual(dlg.combo_x.currentIndex(), 1)  # k-point index
        self.assertFalse(dlg.chk_corners.isEnabled())


class _Hub:
    def __init__(self):
        self.context = None
        self.mw = None

    def update_file_info_labels(self):
        pass

    def update_button_states(self):
        pass


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSaddlePointWindows(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        saved = FORCES.__file__
        FORCES.__file__ = os.path.join(self.tmp, "force_analysis.py")
        self.addCleanup(lambda: setattr(FORCES, "__file__", saved))

    def forces(self, ibrion):
        parser = parse(with_ibrion(sample("si_relax_unconverged"), ibrion))
        return FORCES.ForceViewerDialog(_Hub(), parser.data["gradients"], parser=parser)

    def test_dimer_never_says_optimized(self):
        dlg = self.forces(44)
        label, info = dlg._final_wording()
        self.assertEqual(label, "Last step (convergence unknown)")
        self.assertIn("saddle-point search", info)
        self.assertNotIn("optimized", info)
        self.assertTrue(dlg._trajectory_title().startswith("Saddle-Point Search"))
        self.assertEqual(dlg._step_name(), "Dimer Step")

    def test_irc_is_a_path(self):
        dlg = self.forces(40)
        label, info = dlg._final_wording()
        self.assertEqual(label, "Last IRC point")
        self.assertNotIn("optimized", info)
        self.assertTrue(dlg._trajectory_title().startswith("IRC Path"))

    def test_summary_lines(self):
        path = os.path.join(SAMPLES, "si_relax_unconverged", "vasprun.xml")
        n = sample("si_relax_unconverged").count("</calculation>")
        for ibrion, kind, suffix in ((44, "ts-search", " (convergence unknown)"), (40, "irc", "")):
            with self.subTest(ibrion=ibrion):
                data = parse(with_ibrion(sample("si_relax_unconverged"), ibrion)).data
                lines = CLI.summary_lines(path, data)
                self.assertIn(f"Calculation: {kind}", lines)
                self.assertIn(f"Steps:       {n}{suffix}", lines)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestBandNotesInProperties(unittest.TestCase):
    def test_short_row_noted(self):
        text = sample("si_scf")
        first = rows_of(text, "kpointlist")[0].split()
        with contextlib.redirect_stderr(io.StringIO()), self.assertLogs(level="WARNING"):
            data = parse(replace_row(text, "kpointlist", 0, " ".join(first[:2]))).data
        notes = [v for k, v in PROPS.property_rows(data) if k == "Bands note"]
        self.assertEqual(len(notes), 1)
        self.assertTrue(re.match(r"k-point list: k point\(s\) 1 without", notes[0]))


if __name__ == "__main__":
    unittest.main()
