"""
tests/test_windows_round2_dielectric.py

The dielectric blocks of an ALGO=CHI run (si_chi_inverse, VASP 6.5.1).
"INVERSE MACROSCOPIC DIELECTRIC TENSOR" is, despite its name, ε itself (the
macroscopic ε got by inverting the microscopic matrix): 15.35 at 0 eV for
Si. "screened Coulomb potential" is ε⁻¹ - 1: at every frequency it equals
1/ε - 1 of that block. The first is read as any ε, with its EELS; the second
is drawn as written, labelled ε⁻¹ - 1, with no EELS.
"""

import importlib.util
import os
import sys
import types
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import _PKG_DIR, load_standalone_parser

P = load_standalone_parser("vasp_windows_round2_dielectric_parser")
_spec = importlib.util.spec_from_file_location(
    f"{P.__package__}.postproc", os.path.join(_PKG_DIR, "postproc.py")
)
PP = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = PP
_spec.loader.exec_module(PP)

W = gui_harness.load_isolated("postproc_windows")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_chi_inverse"))
INVERSE = (
    "INVERSE MACROSCOPIC DIELECTRIC TENSOR (including local field effects in RPA "
    "(Hartree))"
)
SCREENED = "screened Coulomb potential"


def sample_path(case):
    return os.path.join(SAMPLES, case, "vasprun.xml")


def parsed(case):
    parser = P.VASPParser()
    with open(sample_path(case), encoding="latin-1") as f:
        parser.load_from_memory(f.read(), sample_path(case))
    return parser


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestChiDielectricBlocks(unittest.TestCase):
    def setUp(self):
        self.variants = PP.read_optics(parsed("si_chi_inverse"))

    def test_four_blocks_in_vasp_order(self):
        self.assertEqual(
            list(self.variants),
            [
                "HEAD OF MICROSCOPIC DIELECTRIC TENSOR (INDEPENDENT PARTICLE)",
                "1 + v P,  with REDUCIBLE POLARIZABILTY P=P_0 (1 -(v+f) P_0)^-1",
                INVERSE,
                SCREENED,
            ],
        )

    def test_inverse_macroscopic_block_is_epsilon(self):
        eps = self.variants[INVERSE]
        # vasprun.xml at 0 eV: 15.3517 (local fields lower the IP head, 16.9557).
        self.assertAlmostEqual(eps["epsr"]["components"]["x"][0], 15.3517, places=4)
        self.assertNotIn("inverse", eps["epsr"])
        self.assertIn("eels", eps)

    def test_screened_coulomb_is_inverse_minus_one(self):
        eps = self.variants[INVERSE]
        w = self.variants[SCREENED]
        self.assertNotIn("eels", w)
        self.assertTrue(w["epsr"]["minus_one"] and w["epsi"]["inverse"])
        n = len(eps["epsr"]["energies"])
        self.assertEqual(len(w["epsr"]["energies"]), n)
        for i in range(n):
            z = complex(
                eps["epsr"]["components"]["x"][i], eps["epsi"]["components"]["x"][i]
            )
            if abs(z) < 1e-3:
                continue
            expected = 1 / z - 1
            # Both are printed with 4 decimals; the rounding of ε reaches 1/ε
            # multiplied by 1/|ε|^2.
            tol = 1e-4 * (1 + 2 / abs(z) ** 2)
            self.assertAlmostEqual(
                w["epsr"]["components"]["x"][i], expected.real, delta=tol
            )
            self.assertAlmostEqual(
                w["epsi"]["components"]["x"][i], expected.imag, delta=tol
            )

    def test_window_labels(self):
        hub = types.SimpleNamespace(
            parser=parsed("si_chi_inverse"),
            file_path=sample_path("si_chi_inverse"),
            postproc_windows=[],
        )
        dialog = W.EpsilonDialog(hub)
        names = list(dialog.variants)
        dialog.checks["eels"].setChecked(True)
        dialog.combo_variant.setCurrentIndex(names.index(SCREENED))
        dialog.update_plot()
        self.assertEqual(dialog.table[0][1:], ["Re ε⁻¹ − 1", "Im ε⁻¹ − 1"])
        note = W.optics_note(SCREENED, dialog.variants[SCREENED])
        self.assertIn("ε⁻¹ - 1", note)
        self.assertIn("no EELS", note)
        dialog.combo_variant.setCurrentIndex(names.index(INVERSE))
        dialog.update_plot()
        self.assertEqual(dialog.table[0][1:], ["Re ε", "Im ε", "EELS"])

    def test_label_test(self):
        self.assertTrue(PP.is_screened_coulomb_label(SCREENED))
        for comment in (INVERSE, "density-density", "current-current", "", None):
            self.assertFalse(PP.is_screened_coulomb_label(comment))


if __name__ == "__main__":
    unittest.main()
