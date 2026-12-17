"""
tests/test_parser_audit_scf_labels.py

SCF blocks are labelled by their ionic step, so "SCF k" matches step k of
the other windows even when some steps have no electronic steps, as the
force-field steps of an on-the-fly ML run (ML_LMLFF) have none.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_scf_labels")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


class TestScfLabels(unittest.TestCase):
    def test_gaps_keep_the_step_numbers(self):
        with open(
            os.path.join(SAMPLES, "si_md", "vasprun.xml"), encoding="latin-1"
        ) as f:
            text = f.read()
        parts = text.split("<calculation>")
        # Every even ionic step loses its electronic steps.
        for i in range(2, len(parts), 2):
            parts[i] = re.sub(r"<scstep>.*?</scstep>\s*", "", parts[i], flags=re.DOTALL)
        data = parse("<calculation>".join(parts))
        traces = data["scf_traces"]
        self.assertEqual(len(data["scan_steps"]), 30)
        self.assertEqual([t["step"] for t in traces[:3]], ["SCF 1", "SCF 3", "SCF 5"])
        self.assertEqual([t["ionic_step"] for t in traces], list(range(1, 31, 2)))


if __name__ == "__main__":
    unittest.main()
