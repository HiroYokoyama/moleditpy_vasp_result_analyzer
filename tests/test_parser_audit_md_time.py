"""
tests/test_parser_audit_md_time.py

The MD time axis starts at t = 0: in si_md the first ionic step's structure
is initialpos and OSZICAR's first temperature is TEBEG (300 K, the freshly
drawn velocities), and INCAR has POTIM = 2 (fs).
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_md_time")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
POTIM_FS = 2.0


class TestMdTime(unittest.TestCase):
    def test_first_step_at_zero(self):
        path = os.path.join(SAMPLES, "si_md", "vasprun.xml")
        with open(path, encoding="latin-1") as f:
            parser = P.VASPParser()
            parser.load_from_memory(f.read(), path)
        steps = parser.data["scan_steps"]
        self.assertEqual(steps[0]["coords"], parser.data["structures"][0]["coords"])
        for i, step in enumerate(steps):
            self.assertAlmostEqual(step["time_ps"], i * POTIM_FS * 1e-3)
        self.assertAlmostEqual(steps[-1]["time_ps"], 0.058)


if __name__ == "__main__":
    unittest.main()
