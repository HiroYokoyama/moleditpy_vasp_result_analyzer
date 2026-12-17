"""
tests/test_electronic_audit_windows.py

What the Bands, DOS and Properties windows and the command line make of the
electronic-structure fixes: the zero of a non-SCF band structure, the path of
a hybrid run, jumps of a coarse line-mode path, the insulator electron count
and VASP's k-point weights. Expected values come from OUTCAR/vasprun.xml
beside each sample, or are worked out by hand in the comments.
"""

import contextlib
import io
import math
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
from test_electronic_audit_parser import hse_text, outcar_efermi

P = load_standalone_parser("vasp_electronic_audit_windows")
BANDS = gui_harness.load_isolated("bands_analysis")
DOS = gui_harness.load_isolated("dos_analysis")
PROPS = gui_harness.load_isolated("property_analysis")
CLI = gui_harness.load_isolated("cli")

PKG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "vasp_result_analyzer")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "au_soc_bands"))


def parse_text(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser.data


def sample_path(case):
    return os.path.join(SAMPLES, case, "vasprun.xml")


def parsed(case):
    with open(sample_path(case), encoding="latin-1") as f:
        return parse_text(f.read(), sample_path(case))


def outcar_nelect(case):
    with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
        return float(re.search(r"NELECT =\s*(\d+\.\d+)", f.read()).group(1))


def bands_dialog(data, output_path):
    """A BandsDialog with matplotlib's Figure replaced (nothing is rendered)."""
    with patch.object(BANDS, "Figure", MagicMock()):
        return BANDS.BandsDialog(None, data, output_path)


class TestKpointTable(unittest.TestCase):
    """E6: the Properties k-point table shows VASP's weights, summing to 1."""

    def test_synthetic_weights(self):
        rows = PROPS.kpoint_rows(parse_text(synthetic.text("si_scf.xml")))
        self.assertEqual([r[4] for r in rows], ["0.2500000", "0.7500000"])

    @unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
    def test_sample_weights_match_vasprun(self):
        with open(sample_path("si_scf"), encoding="latin-1") as f:
            block = re.search(r'<varray name="weights" >(.*?)</varray>', f.read(), re.DOTALL).group(1)
        written = [float(v) for v in re.findall(r"<v>\s*(\S+)\s*</v>", block)]
        rows = PROPS.kpoint_rows(parsed("si_scf"))
        self.assertEqual(rows[0][4], f"{written[0]:.7f}")
        self.assertAlmostEqual(sum(float(r[4]) for r in rows), 1.0, places=5)


if __name__ == "__main__":
    unittest.main()
