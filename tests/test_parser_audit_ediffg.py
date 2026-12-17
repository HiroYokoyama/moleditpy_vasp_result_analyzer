"""
tests/test_parser_audit_ediffg.py

EDIFFG as VASP applies it: a positive value is an energy criterion between
two ionic steps of a relaxation (now shown per step), and neither sign
gives verdicts for runs VASP does not relax (MD, single points, phonons).
Energies come from the samples' OSZICAR F= lines.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_ediffg")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(case, name):
    with open(os.path.join(SAMPLES, case, name), encoding="latin-1") as f:
        return f.read()


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


def with_ediffg(text, value):
    return re.sub(r'(<i name="EDIFFG">)\s*\S+(</i>)', r"\g<1>  " + value + r"\g<2>", text)


def oszicar_f(case):
    return [float(f) for f in re.findall(r"F=\s*(\S+)", read(case, "OSZICAR"))]


class TestPositiveEdiffg(unittest.TestCase):
    LIMIT = 1e-3

    def setUp(self):
        self.data = parse(with_ediffg(read("h2o_relax", "vasprun.xml"), "0.00100000"))

    def test_energy_change_per_step(self):
        energies = oszicar_f("h2o_relax")
        steps = self.data["scan_steps"]
        self.assertEqual(len(steps), len(energies))
        self.assertNotIn("energy change", steps[0]["convergence"])
        for step, before, now in zip(steps[1:], energies, energies[1:]):
            change = step["convergence"]["energy change"]
            self.assertAlmostEqual(change["value"], now - before, places=5)
            self.assertEqual(change["tolerance"], self.LIMIT)
            want = "YES" if abs(now - before) < self.LIMIT else "NO"
            self.assertEqual(change["converged"], want)

    def test_forces_are_information_only(self):
        for step in self.data["scan_steps"]:
            self.assertEqual(step["convergence"]["max gradient"]["converged"], "INFO")

    def test_run_verdict_follows_the_last_change(self):
        energies = oszicar_f("h2o_relax")
        # OSZICAR: -14.219439 -> -14.219503, a change of 6.4e-5 eV.
        self.assertLess(abs(energies[-1] - energies[-2]), self.LIMIT)
        self.assertTrue(self.data["converged"])


class TestNoVerdictOutsideRelaxations(unittest.TestCase):
    def test_md_with_a_negative_ediffg(self):
        data = parse(with_ediffg(read("si_md", "vasprun.xml"), "-0.02000000"))
        self.assertEqual(data["calculation"], "md")
        for step in data["scan_steps"]:
            for value in step["convergence"].values():
                self.assertEqual(value["converged"], "INFO")
                self.assertNotIn("tolerance", value)

    def test_single_point_and_phonon(self):
        for case in ("si_scf", "si_phonon_fd"):
            data = parse(with_ediffg(read(case, "vasprun.xml"), "-0.02000000"))
            with self.subTest(case=case):
                for step in data["scan_steps"]:
                    self.assertNotIn("energy change", step["convergence"])
                    for value in step["convergence"].values():
                        self.assertEqual(value["converged"], "INFO")


if __name__ == "__main__":
    unittest.main()
