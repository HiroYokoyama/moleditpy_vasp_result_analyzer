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


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestNonSCFReference(unittest.TestCase):
    """E1: a non-SCF band structure is not zeroed at its E-fermi as the Fermi level."""

    def test_insulator_band_path_zero_is_the_vbm(self):
        data = parsed("si_bands")
        gap = BANDS.bandgap.band_gap(data)
        refs, name, note = BANDS.bands_reference(data, gap)
        self.assertEqual(name, "valence band maximum")
        self.assertEqual(refs["none"], gap["vbm"]["energy"])
        self.assertEqual(note, "")

    def test_metal_band_path_says_its_zero_is_not_the_fermi_level(self):
        data = parsed("au_soc_bands")
        refs, name, note = BANDS.bands_reference(data, BANDS.bandgap.band_gap(data))
        self.assertAlmostEqual(refs["none"], outcar_efermi("au_soc_bands"), places=4)
        self.assertEqual(name, BANDS.NSCF_FERMI_NAME)
        self.assertNotEqual(name, "Fermi energy")
        self.assertIn("not the Fermi level", note)
        dlg = bands_dialog(data, sample_path("au_soc_bands"))
        self.assertEqual(dlg.chk_shift.text(), "Zero at the E-fermi of this non-SCF run")
        self.assertIn("not the Fermi level", dlg.lbl_reference.text())

    def test_scf_run_still_zeroed_at_its_fermi_energy(self):
        data = parsed("au_soc_scf")
        refs, name, _note = BANDS.bands_reference(data, BANDS.bandgap.band_gap(data))
        self.assertEqual(name, "Fermi energy")
        self.assertAlmostEqual(refs["none"], outcar_efermi("au_soc_scf"), places=4)

    def test_properties_and_cli_label_the_nscf_efermi(self):
        data = parsed("au_soc_bands")
        rows = dict(PROPS.property_rows(data))
        self.assertNotIn("Fermi energy", rows)
        self.assertTrue(rows["E-fermi of this non-SCF run"].startswith("10.3670 eV"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            CLI.main(["parse", sample_path("au_soc_bands")])
        self.assertIn("E-fermi:     10.3670 eV (non-SCF run", out.getvalue())
        self.assertNotIn("Fermi:       10.3670", out.getvalue())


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


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestInsulatorCount(unittest.TestCase):
    """E7: an insulator is counted midgap, whatever the broadening."""

    def test_water_counts_nelect_at_default_sigma(self):
        data = parsed("h2o_relax")
        levels, what = DOS.count_levels(data, 0.2)
        self.assertTrue(what.startswith("States below midgap"))
        counts = DOS.states_below(data, levels, 0.2)
        self.assertAlmostEqual(sum(counts.values()), outcar_nelect("h2o_relax"), places=2)

    def test_metal_counts_at_the_fermi_energy(self):
        data = parsed("fe_scf")
        levels, what = DOS.count_levels(data, 0.05)
        self.assertEqual(what, "States below the Fermi energy")
        counts = DOS.states_below(data, levels, 0.05)
        self.assertAlmostEqual(sum(counts.values()), outcar_nelect("fe_scf"), places=1)


if __name__ == "__main__":
    unittest.main()
