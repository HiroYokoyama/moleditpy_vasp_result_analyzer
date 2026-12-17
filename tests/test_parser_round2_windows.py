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

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser
from test_parser_round2 import (
    HAVE_SAMPLES,
    SAMPLES,
    replace_row,
    rows_of,
    sample,
    with_ibrion,
)

P = load_standalone_parser("vasp_parser_round2_windows")
FORCES = gui_harness.load_isolated("force_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
CLI = gui_harness.load_isolated("cli")


def parse(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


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
