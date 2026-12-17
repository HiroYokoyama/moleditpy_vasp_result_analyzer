"""
tests/test_parser_audit_memory.py

The parser keeps no line-split copy of the file it read: for a long MD
vasprun.xml that copy was about as large as the text itself and nothing
read it. The attribute stays, empty, because the Forces window's reload
copies it from a fresh parser.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_memory")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


class TestNoLineCopy(unittest.TestCase):
    def test_lines_stay_empty(self):
        with open(
            os.path.join(SAMPLES, "si_md", "vasprun.xml"), encoding="latin-1"
        ) as f:
            text = f.read()
        parser = P.VASPParser()
        parser.load_from_memory(text, "")
        self.assertEqual(parser.lines, [])
        self.assertEqual(len(parser.data["scan_steps"]), 30)


if __name__ == "__main__":
    unittest.main()
