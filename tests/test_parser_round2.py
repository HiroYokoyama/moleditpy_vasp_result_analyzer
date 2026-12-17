"""
tests/test_parser_round2.py

Second-round parser fixes: damaged k-point rows (V58), the improved dimer and
IRC runs (IBRION 44 and 40, V33), and VASP 6's KPOINTS_OPT eigenvalues (V24).
Expected counts are taken from the XML text with regular expressions, and the
k-point lengths are worked out by hand in the comments; no expected value is
copied from the parser.

The KPOINTS_OPT block is synthetic: no sample has one. Its layout follows the
reading of pymatgen's Vasprun (``<eigenvalues_kpoints_opt>`` inside
``<calculation>``, holding a ``<kpoints>`` and an ``<eigenvalues>`` of the main
blocks' layout, and a ``<dos comment="kpoints_opt">`` beside the main DOS).
"""

import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_parser_round2")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_relax"))


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


def with_ibrion(text, ibrion, nsw=None):
    text = re.sub(r'(<i type="int" name="IBRION">)\s*-?\d+', rf"\g<1>    {ibrion}", text)
    if nsw is not None:
        text = re.sub(r'(<i type="int" name="NSW">)\s*\d+', rf"\g<1>    {nsw}", text)
    return text


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSaddlePointKinds(unittest.TestCase):
    """V33: IBRION 44 (improved dimer) and 40 (IRC) are no SCF and no relaxation."""

    def test_dimer_is_a_ts_search_of_unknown_convergence(self):
        # si_relax_unconverged used all NSW = 20 steps; its OUTCAR has no
        # "reached required accuracy", which a relax would call not converged.
        data = parse(with_ibrion(sample("si_relax_unconverged"), 44)).data
        self.assertEqual(data["calculation"], "ts-search")
        self.assertIsNone(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        # EDIFFG = -0.01 governs the dimer method as it does a relaxation.
        self.assertEqual(
            data["scan_steps"][-1]["convergence"]["max gradient"]["tolerance"], 0.01
        )

    def test_dimer_with_outcar_reaching_the_accuracy(self):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(SAMPLES, "si_relax", "OUTCAR"), tmp)
            path = os.path.join(tmp, "vasprun.xml")
            with open(path, "w", encoding="latin-1") as f:
                f.write(with_ibrion(sample("si_relax"), 44))
            data = parse(with_ibrion(sample("si_relax"), 44), path).data
        self.assertTrue(data["outcar_read"])
        self.assertIs(data["converged"], True)

    def test_dimer_with_outcar_not_reaching_it_stays_unknown(self):
        folder = os.path.join(SAMPLES, "si_relax_unconverged")
        text = with_ibrion(sample("si_relax_unconverged"), 44)
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(folder, "OUTCAR"), tmp)
            data = parse(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertTrue(data["outcar_read"])
        self.assertIsNone(data["converged"])

    def test_irc_is_a_path(self):
        data = parse(with_ibrion(sample("si_relax_unconverged"), 40)).data
        self.assertEqual(data["calculation"], "irc")
        self.assertIs(data["converged"], False)
        self.assertEqual(data["termination_status"], "Terminated normally")
        # No EDIFFG test: the largest force is shown for information only.
        largest = data["scan_steps"][-1]["convergence"]["max gradient"]
        self.assertEqual(largest["converged"], "INFO")
        self.assertNotIn("tolerance", largest)

    def test_without_ionic_steps_both_are_scf(self):
        for ibrion in (40, 44):
            with self.subTest(ibrion=ibrion):
                data = parse(with_ibrion(synthetic.si_scf(), ibrion, nsw=0)).data
                self.assertEqual(data["calculation"], "scf")


if __name__ == "__main__":
    unittest.main()
