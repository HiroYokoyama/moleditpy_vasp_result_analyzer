"""
tests/test_windows_round2_dielectric.py

A dielectric block VASP labels "INVERSE MACROSCOPIC DIELECTRIC TENSOR"
(ALGO=CHI, GW) is drawn as written and labelled ε⁻¹, with no EELS derived
from it. Expected numbers come from si_optics' OUTCAR and vasprun.xml text.
"""

import importlib.util
import os
import sys
import types
import unittest
import xml.etree.ElementTree as ET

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
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_optics"))
INVERSE = (
    "INVERSE MACROSCOPIC DIELECTRIC TENSOR (including local field effects in RPA "
    "(Hartree))"
)


def sample_path(case):
    return os.path.join(SAMPLES, case, "vasprun.xml")


def sample_text(case):
    with open(sample_path(case), encoding="latin-1") as f:
        return f.read()


def parsed(case, text=None):
    parser = P.VASPParser()
    parser.load_from_memory(
        text if text is not None else sample_text(case), sample_path(case)
    )
    return parser


def _first_row(text, comment, tag):
    """The first <r> of the <tag> part of the block *comment*, read from the text."""
    start = text.index(f'<dielectricfunction comment="{comment}">')
    end = text.index("</dielectricfunction>", start)
    block = ET.fromstring(text[start : end + len("</dielectricfunction>")])
    return [float(v) for v in block.find(f"{tag}/array/set/r").text.split()]


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestInverseDielectric(unittest.TestCase):
    def setUp(self):
        self.text = sample_text("si_optics").replace(
            '<dielectricfunction comment="current-current">',
            f'<dielectricfunction comment="{INVERSE}">',
        )
        self.variants = PP.read_optics(parsed("si_optics", self.text))

    def test_block_is_marked_and_has_no_eels(self):
        inverse = self.variants[INVERSE]
        self.assertNotIn("eels", inverse)
        self.assertTrue(inverse["epsr"]["inverse"])
        self.assertTrue(inverse["epsi"]["inverse"])
        # The LOPTICS block beside it keeps its EELS and is not marked.
        dd = self.variants["density-density"]
        self.assertIn("eels", dd)
        self.assertNotIn("inverse", dd["epsr"])

    def test_values_are_drawn_as_written(self):
        # OUTCAR of si_optics, current-current REAL at 0 eV: 16.781514.
        inverse = self.variants[INVERSE]
        self.assertAlmostEqual(
            inverse["epsr"]["components"]["x"][0], 16.781514, places=4
        )
        row = _first_row(self.text, INVERSE, "imag")
        self.assertEqual(inverse["epsi"]["components"]["z"][0], row[3])

    def test_window_labels_it_inverse(self):
        hub = types.SimpleNamespace(
            parser=parsed("si_optics", self.text),
            file_path=sample_path("si_optics"),
            postproc_windows=[],
        )
        dialog = W.EpsilonDialog(hub)
        names = list(dialog.variants)
        dialog.combo_variant.setCurrentIndex(names.index(INVERSE))
        dialog.checks["eels"].setChecked(True)
        dialog.update_plot()
        headers = dialog.table[0]
        self.assertEqual(headers[1:], ["Re ε⁻¹", "Im ε⁻¹"])
        note = W.optics_note(INVERSE, dialog.variants[INVERSE])
        self.assertIn("ε⁻¹", note)
        self.assertIn("no EELS", note)
        dialog.combo_variant.setCurrentIndex(names.index("density-density"))
        dialog.update_plot()
        self.assertEqual(dialog.table[0][1:], ["Re ε", "Im ε", "EELS"])

    def test_label_test(self):
        self.assertTrue(PP.is_inverse_label(INVERSE))
        self.assertTrue(
            PP.is_inverse_label(
                "INVERSE MACROSCOPIC DIELECTRIC TENSOR (test charge-test charge, "
                "local field effects in DFT)"
            )
        )
        for comment in ("density-density", "current-current", "", None):
            self.assertFalse(PP.is_inverse_label(comment))


if __name__ == "__main__":
    unittest.main()
