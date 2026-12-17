"""
tests/test_parser_audit_empty_run.py

A vasprun.xml that is closed but holds no ionic step, or no parameters,
claims neither a normal end nor a calculation type it does not show.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_empty_run")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


class TestNoIonicStep(unittest.TestCase):
    def test_bare_modeling(self):
        data = parse(
            '<?xml version="1.0" encoding="ISO-8859-1"?>\n<modeling>\n</modeling>\n'
        )
        self.assertEqual(
            data["termination_status"], "Terminated without a complete ionic step"
        )
        self.assertIsNone(data["calculation"])

    def test_closed_file_without_calculations(self):
        with open(
            os.path.join(SAMPLES, "si_relax", "vasprun.xml"), encoding="latin-1"
        ) as f:
            text = f.read()
        text = re.sub(r" <calculation>.*</calculation>\n", "", text, flags=re.DOTALL)
        data = parse(text)
        self.assertEqual(
            data["termination_status"], "Terminated without a complete ionic step"
        )
        self.assertEqual(data["calculation"], "relax")
        self.assertFalse(data["converged"])


if __name__ == "__main__":
    unittest.main()
