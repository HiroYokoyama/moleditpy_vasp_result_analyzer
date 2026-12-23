"""
tests/test_electronic_audit_parser.py

Electronic-structure results that were wrong with no error: the E-fermi of a
non-SCF run taken for the Fermi level, the weight-0 path of a hybrid run,
the spin-flip "direct" gap, the k-point weights shown doubled, the insulator
electron count, and corner lines of a line-mode KPOINTS. Expected values come
from VASP's own OUTCAR/EIGENVAL beside each sample, or are worked out by hand.
"""

import importlib
import os
import re
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_electronic_audit_parser")
bandgap = importlib.import_module(P.__package__ + ".bandgap")
klabels = importlib.import_module(P.__package__ + ".klabels")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "au_soc_bands"))


def parse_text(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser.data


def parsed(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    with open(path, encoding="latin-1") as f:
        return parse_text(f.read(), path)


def outcar_efermi(case):
    """The last ``E-fermi :`` value VASP printed in OUTCAR."""
    with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
        values = re.findall(r"E-fermi :\s*(-?\d+\.\d+)", f.read())
    return float(values[-1])


def eigenval_band_max(case, band):
    """The highest eigenvalue of *band* (1-based) in EIGENVAL, read directly."""
    with open(os.path.join(SAMPLES, case, "EIGENVAL"), encoding="latin-1") as f:
        lines = f.read().splitlines()
    best = None
    for line in lines[7:]:
        fields = line.split()
        if len(fields) >= 3 and fields[0] == str(band):
            value = float(fields[1])
            best = value if best is None else max(best, value)
    return best


def hse_text():
    """An SCF run listing the grid with weights, then a path with weight 0."""
    grid = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
    path = [[0.0, 0.0, 0.0], [0.25, 0.0, 0.25], [0.5, 0.0, 0.5]]
    kpoints = grid + path
    weights = [0.25, 0.75, 0.0, 0.0, 0.0]
    levels = [
        [(-5.0 + i + 0.1 * k, 1.0 if i < 4 else 0.0) for i in range(6)]
        for k in range(len(kpoints))
    ]
    block = (
        " <kpoints>\n"
        + synthetic._varray("kpointlist", kpoints)
        + synthetic._varray("weights", [[w] for w in weights])
        + " </kpoints>\n"
    )
    return (
        synthetic._HEADER
        + block
        + synthetic._params(synthetic._si_params(LHFCALC=("logical", "T")))
        + synthetic._atominfo(["Si", "Si"])
        + synthetic._structure(synthetic.SI_CELL, synthetic._SI_FRAC, "initialpos")
        + synthetic._calculation(
            synthetic.SI_CELL,
            synthetic._SI_FRAC,
            [-10.851],
            [[0.0] * 3] * 2,
            eigen=[levels],
            efermi=-1.5,
        )
        + synthetic._structure(synthetic.SI_CELL, synthetic._SI_FRAC, "finalpos")
        + "</modeling>\n"
    )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestNonSCFFermi(unittest.TestCase):
    """E1: an ICHARG=11 run's E-fermi is bisected on its own k points."""

    def test_bands_run_efermi_is_not_the_fermi_level(self):
        data = parsed("au_soc_bands")
        self.assertIsNone(data["fermi_energy_ev"])
        self.assertAlmostEqual(
            data["nscf_fermi_energy_ev"], outcar_efermi("au_soc_bands"), places=4
        )

    def test_scf_run_keeps_its_fermi_energy(self):
        data = parsed("au_soc_scf")
        self.assertAlmostEqual(data["fermi_energy_ev"], outcar_efermi("au_soc_scf"), places=4)
        self.assertIsNone(data["nscf_fermi_energy_ev"])

    def test_metal_band_path_is_still_a_metal(self):
        gap = bandgap.band_gap(parsed("au_soc_bands"))
        self.assertTrue(gap["metal"])

    def test_insulator_band_path_edges_from_the_electron_count(self):
        gap = bandgap.band_gap(parsed("si_bands"))
        self.assertEqual(gap["method"], "electron count")
        # 8 electrons: band 4 is the top valence band (EIGENVAL beside the file).
        self.assertAlmostEqual(gap["vbm"]["energy"], eigenval_band_max("si_bands", 4), places=4)

    def test_spin_polarized_nscf_falls_back_to_its_efermi(self):
        gap = bandgap.band_gap(parsed("fe_dos"))
        self.assertEqual(gap["method"], bandgap.NSCF_FERMI)
        self.assertTrue(gap["metal"])
        self.assertIn("E-fermi of this non-SCF run", bandgap.gap_rows(parsed("fe_dos"))[0][1])


class TestHybridPath(unittest.TestCase):
    """E2: the weight-0 points of an SCF run are the band path."""

    def test_zero_weight_points_are_the_path(self):
        data = parse_text(hse_text())
        self.assertEqual(data["calculation"], "scf")
        self.assertEqual(data["band_path_indices"], [2, 3, 4])

    def test_ordinary_grid_has_no_path(self):
        data = parse_text(synthetic.text("si_scf.xml"))
        self.assertEqual(data["band_path_indices"], [])

    def test_explicit_kpoints_names_the_weight_zero_rows(self):
        text = (
            "HSE path\n5\nReciprocal\n"
            "0.0 0.0 0.0 0.25\n0.5 0.0 0.0 0.75\n"
            "0.0 0.0 0.0 0 GAMMA\n0.25 0.0 0.25 0\n0.5 0.0 0.5 0 X\n"
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "KPOINTS")
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            got = klabels.read_input_path(path, 3)
            self.assertEqual(got["labels"], {0: "Γ", 2: "X"})
            self.assertIsNone(got["jumps"])
            self.assertIsNone(klabels.read_input_path(path, 5))


class TestSpinFlipGap(unittest.TestCase):
    """E5: the VBM in one spin channel and the CBM in the other."""

    def setUp(self):
        self.data = {
            "fermi_energy_ev": 0.5,
            "bands": {
                "kpoints": [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]],
                "eigenvalues": {
                    "up": [[0.0, 2.5], [-0.5, 2.0]],
                    "down": [[-1.0, 1.0], [-1.2, 1.1]],
                },
            },
        }

    def test_overall_gap_is_spin_flip_not_direct(self):
        gap = bandgap.band_gap(self.data)
        # VBM 0.0 (up, k1), CBM 1.0 (down, k1).
        self.assertAlmostEqual(gap["gap"], 1.0)
        self.assertFalse(gap["direct"])
        self.assertTrue(gap["spin_flip"])
        self.assertEqual(bandgap.gap_kind(gap), "spin-flip")

    def test_smallest_same_spin_direct_gap(self):
        gap = bandgap.band_gap(self.data)
        # Per k and spin: up 2.5, 2.5; down 2.0, 2.3. The smallest is down at k1.
        self.assertAlmostEqual(gap["direct_gap"]["gap"], 2.0)
        self.assertEqual(gap["direct_gap"]["channel"], "down")
        self.assertEqual(gap["direct_gap"]["k_index"], 0)
        rows = dict(bandgap.gap_rows(self.data))
        self.assertEqual(rows["Band gap"], "1.0000 eV (spin-flip)")
        self.assertTrue(rows["Smallest direct gap (same spin)"].startswith("2.0000 eV"))
        self.assertTrue(rows["Smallest direct gap (same spin)"].endswith("spin down"))


class TestWeights(unittest.TestCase):
    """E6: VASP's weight is kept beside the one with the spin factor."""

    def test_vasp_weight_kept(self):
        data = parse_text(synthetic.text("si_scf.xml"))
        self.assertEqual([p["vasp_weight"] for p in data["kpoint_list"]], [0.25, 0.75])
        # The DOS still integrates to the electron count with the factor 2.
        self.assertAlmostEqual(sum(p["weight"] for p in data["kpoint_list"]), 2.0)


class TestLineModeCorners(unittest.TestCase):
    """E9: corner lines VASP accepts (it reads the first three numbers)."""

    HEADER = "path\n10\nLine-mode\nReciprocal\n"

    def read(self, body, n=10):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "KPOINTS")
            with open(path, "w", encoding="utf-8") as f:
                f.write(self.HEADER + body)
            return klabels.read_input_path(path, n)

    def test_weight_column_before_the_name(self):
        got = self.read("0 0 0 1 G\n0.5 0 0.5 1 X\n")
        self.assertEqual(got["labels"], {0: "Γ", 9: "X"})

    def test_trailing_text_ends_the_corners(self):
        got = self.read("0 0 0 G\n0.5 0 0.5 X\n\nend of the path file\n")
        self.assertEqual(got["labels"], {0: "Γ", 9: "X"})

    def test_leading_hash_comment(self):
        got = self.read("# first segment of the path\n0 0 0 G\n0.5 0 0.5 X\n")
        self.assertEqual(got["labels"], {0: "Γ", 9: "X"})

    def test_tex_names(self):
        got = self.read("0 0 0 \\Gamma\n0.5 0 0.5 $\\Sigma_1$\n")
        self.assertEqual(got["labels"], {0: "Γ", 9: "Σ₁"})

    def test_line_mode_jumps_are_exact(self):
        got = self.read("0 0 0 G\n0.5 0 0.5 X\n0.5 0.5 0.5 L\n0.5 0.25 0.75 W\n", 20)
        self.assertEqual(got["jumps"], {9})
        self.assertTrue(got["exact"])

    def test_odd_corner_count_still_rejected(self):
        self.assertIsNone(self.read("0 0 0 G\n0.5 0 0.5 X\n0.5 0.25 0.75 W\n"))


class TestVaspWording(unittest.TestCase):
    """E10: VASP's tag names in the gap rows."""

    def test_no_empty_band_names_nbands(self):
        data = {
            "fermi_energy_ev": 10.0,
            "bands": {"kpoints": [[0.0, 0.0, 0.0]], "eigenvalues": {"none": [[1.0, 2.0]]}},
        }
        self.assertEqual(
            bandgap.gap_rows(data), [["Band gap", "no empty band computed (raise NBANDS)"]]
        )


class TestFixedMoment(unittest.TestCase):
    """NUPDOWN gives each spin a Fermi energy; vasprun.xml has that of one."""

    def test_both_levels_are_read_from_outcar(self):
        data = parsed("fe_nupdown")
        self.assertEqual(data["fermi_energies_ev"], [6.0201463775, 5.5473639965])
        self.assertIsNone(data["fermi_energy_ev"])
        gap = bandgap.band_gap(data)
        up = data["bands"]["eigenvalues"]["up"]
        highest = max(e for k in up for e in k if e <= 6.0201463775 + 1e-4)
        self.assertGreater(highest, 5.9)  # "empty" by the other spin's level
        self.assertEqual(gap["channels"]["up"]["vbm"]["energy"], highest)

    def test_without_the_outcar_one_level_is_told(self):
        with open(os.path.join(SAMPLES, "fe_nupdown", "vasprun.xml"), encoding="utf-8") as f:
            data = parse_text(f.read())
        self.assertTrue(data["fermi_of_one_spin"])
        self.assertEqual(data["fermi_energy_ev"], 5.547364)
        self.assertIsNone(bandgap.band_gap(data))  # 5.25 up electrons: not to be told

    def test_the_gap_then_comes_from_each_spins_electrons(self):
        data = {
            "bands": {"eigenvalues": {"up": [[-7.0, -5.0, 1.0]], "down": [[-6.5, -4.0, 2.0]]}},
            "settings": [["Electrons", "3.0"]],
            "parameters": {"NUPDOWN": 1.0},
            "fermi_energy_ev": -5.5,  # of spin down: above it, spin up's second band
            "fermi_of_one_spin": True,
        }
        gap = bandgap.band_gap(data)
        self.assertEqual(gap["vbm"]["energy"], -5.0)
        self.assertEqual(gap["cbm"]["energy"], -4.0)

    def test_an_ordinary_spin_run_keeps_its_one_level(self):
        data = parsed("fe_scf")
        self.assertIsNone(data["fermi_energies_ev"])
        self.assertFalse(data["fermi_of_one_spin"])


class TestRunsWithoutAnScf(unittest.TestCase):
    def test_gw(self):
        data = parsed("si_g0w0")
        self.assertEqual(data["calculation"], "gw")
        self.assertIsNone(data["final_energy_ry"])
        rows = dict(bandgap.gap_rows(data))
        # OUTCAR's QP table, not the Kohn-Sham 0.6986 eV.
        self.assertEqual(rows["Quasiparticle gap (GW)"], "1.1373 eV (indirect)")
        self.assertNotIn("Band gap", rows)

    def test_exact_diagonalization(self):
        data = parsed("si_g0w0_empty_bands")
        self.assertEqual(data["calculation"], "nscf")
        self.assertTrue(data["single_diagonalization"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEqual(data["unconverged_scf"], [])
        self.assertIsNotNone(data["fermi_energy_ev"])


class TestAntiferromagnet(unittest.TestCase):
    def test_gap_and_moments(self):
        data = parsed("nio_afm_u")
        gap = bandgap.band_gap(data)
        self.assertEqual(bandgap.gap_kind(gap), "indirect")
        self.assertAlmostEqual(gap["gap"], 3.0232, places=4)
        self.assertEqual(gap["channels"]["up"]["gap"], gap["channels"]["down"]["gap"])
        self.assertEqual(data["total_magnetization"], 0.0)
        moments = [site["magnetization"] for site in data["site_moments"]]
        self.assertEqual(moments, [1.676, -1.676, 0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
