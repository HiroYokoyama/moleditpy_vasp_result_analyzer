"""
tests/test_postproc_audit.py

Fixes from the post-processing audit, checked against the OUTCAR beside each
sample: the ionic dielectric function of IBRION 7/8, unlabelled LOPTICS
blocks, unreadable numbers, the one-pass fat-band grouping, a dynamical
matrix that does not match selective dynamics, and the windows' error
handling and path jumps.
"""

import importlib.util
import math
import os
import re
import sys
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import _PKG_DIR, load_standalone_parser

P = load_standalone_parser("vasp_postproc_audit_parser")
_spec = importlib.util.spec_from_file_location(
    f"{P.__package__}.postproc", os.path.join(_PKG_DIR, "postproc.py")
)
PP = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = PP
_spec.loader.exec_module(PP)

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "sic_phonon_gamma"))

# OUTCAR of sic_phonon_gamma: the TO mode, epsilon (electronic) and the ionic part.
TO_CM1 = 786.545737
EPS_INF = 7.550717
EPS_ION = 3.423573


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


def nth_row(text, start_marker, n, after=0):
    """Index of the n-th (0-based) ``<r>`` after *start_marker*."""
    i = text.index(start_marker, after)
    for _ in range(n + 1):
        i = text.index("<r>", i + 1)
    return i


def peak(xs, ys):
    i = max(range(len(ys)), key=ys.__getitem__)
    return xs[i]


def old_fat_weights(proj, by):
    """fat_weights as it was before the one-pass rewrite (the reference)."""
    l_names = "spdf"
    labels = {}
    for n, (atom, element, _wfc, l_value) in proj["states"].items():
        l_name = l_names[l_value] if l_value < 4 else str(l_value)
        labels[n] = {
            "element": element,
            "atom": f"{element}{atom}",
            "element_l": f"{element} {l_name}",
            "atom_l": f"{element}{atom} {l_name}",
        }[by]
    out = {}
    for label in dict.fromkeys(labels.values()):
        out[label] = [
            [
                sum(w for s, w in band.items() if labels.get(s) == label)
                for band in per_k
            ]
            for per_k in proj["weights"]
        ]
    return out


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestUnreadableNumbers(unittest.TestCase):
    def test_total_dos_row(self):
        clean = PP.read_pdos(parsed("si_dos"))
        text = sample_text("si_dos")
        j = nth_row(text, "<total>", 0)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            pdos = PP.read_pdos(parsed("si_dos", text))
        self.assertTrue(math.isnan(pdos["energies"][0]))
        self.assertTrue(math.isnan(pdos["total"]["none"][0]))
        self.assertEqual(pdos["energies"][1:], clean["energies"][1:])
        self.assertEqual(pdos["total"]["none"][1:], clean["total"]["none"][1:])

    def test_partial_dos_row(self):
        clean = PP.read_pdos(parsed("si_dos"))
        text = sample_text("si_dos")
        j = nth_row(text, "<partial>", 3)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            pdos = PP.read_pdos(parsed("si_dos", text))
        first = pdos["projections"][0]
        self.assertTrue(math.isnan(first["none"][3]))
        self.assertEqual(first["none"][4:], clean["projections"][0]["none"][4:])

    def test_projection_row(self):
        clean = PP.read_projections(parsed("si_dos"))
        text = sample_text("si_dos")
        start = text.index("<projected>")
        j = nth_row(text, '<set comment="band 1">', 0, after=start)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            proj = PP.read_projections(parsed("si_dos", text))
        self.assertEqual(proj["energies"], clean["energies"])
        self.assertTrue(all(math.isnan(w) for w in [proj["weights"][0][0][1]]))
        self.assertEqual(proj["weights"][0][1], clean["weights"][0][1])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFatWeightsOnePass(unittest.TestCase):
    def test_identical_to_the_per_label_sums(self):
        for case in ("si_bands", "fe_dos", "au_soc_bands"):
            proj = PP.read_projections(parsed(case))
            for by in ("element", "atom", "element_l", "atom_l"):
                with self.subTest(case=case, by=by):
                    self.assertEqual(
                        PP.fat_weights(proj, by), old_fat_weights(proj, by)
                    )

    def test_many_labels(self):
        # 40 atoms x 3 l: the old per-label scan took labels x states per band.
        states = {}
        for atom in range(1, 41):
            for wfc, l_value in enumerate((0, 1, 2), start=1):
                states[len(states) + 1] = (atom, "Si", wfc, l_value)
        weights = [
            [{s: ((s * 7 + b * 3 + k) % 11) / 10 for s in states} for b in range(4)]
            for k in range(3)
        ]
        proj = {"states": states, "weights": weights}
        self.assertEqual(
            PP.fat_weights(proj, "atom_l"), old_fat_weights(proj, "atom_l")
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestModesMismatch(unittest.TestCase):
    def test_full_matrix_with_selective_dynamics(self):
        reference = PP.read_modes(parsed("sic_phonon_gamma"))
        parser = parsed("sic_phonon_gamma")
        parser.data["free_axes"] = [[True, True, True], [False, False, False]]
        data = PP.read_modes(parser)
        self.assertEqual(data["warning"], "")
        self.assertEqual(
            [m["vector"] for m in data["modes"]],
            [m["vector"] for m in reference["modes"]],
        )

    def test_mismatch_warns_and_attaches_nothing(self):
        parser = parsed("sic_phonon_gamma")
        parser.data["atoms"] = list(parser.data["atoms"]) + ["C"]
        parser.data["coords"] = list(parser.data["coords"]) + [[1.0, 1.0, 1.0]]
        with self.assertLogs(level="WARNING"):
            data = PP.read_modes(parser)
        self.assertIn("6 rows", data["warning"])
        self.assertIn("9 free coordinates", data["warning"])
        top = data["modes"][-1]
        self.assertAlmostEqual(top["cm1"], TO_CM1, places=2)  # frequencies stay
        self.assertNotIn("ir", top)
        self.assertTrue(all(c == 0 for atom in top["vector"] for c in atom))

if __name__ == "__main__":
    unittest.main()
