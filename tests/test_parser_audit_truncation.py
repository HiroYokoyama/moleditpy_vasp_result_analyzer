"""
tests/test_parser_audit_truncation.py

Real vasprun.xml files cut inside an element, as a job killed or copied while
VASP writes it leaves them: the load keeps the complete ionic steps and never
raises. The expected step count is the number of ``</calculation>`` tags in
the cut text, counted here independently of the parser.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_truncation")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser


def cuts_inside_rows(text, start, end):
    """Offsets a few characters into the text of every <v> row in text[start:end]."""
    return [start + m.end() + 5 for m in re.finditer(r"<v>", text[start:end])]


class TestCutInsideAnElement(unittest.TestCase):
    def check(self, text, offset):
        cut = text[:offset]
        parser = parse(cut)
        complete = cut.count("</calculation>")
        self.assertEqual(
            parser.data["termination_status"],
            f"Running or stopped early ({complete} complete ionic steps)",
        )
        self.assertEqual(len(parser.data["scan_steps"]), complete)
        for row in parser.data["coords"]:
            self.assertEqual(len(row), 3)
        return parser

    def test_cut_in_the_kpoint_weights(self):
        text = sample("si_relax")
        start = text.index('name="weights"')
        end = text.index("</varray>", start)
        for offset in cuts_inside_rows(text, start, end):
            with self.subTest(offset=offset):
                parser = self.check(text, offset)
                self.assertEqual(parser.data["scan_steps"], [])

    def test_cut_in_the_last_initial_position(self):
        for case in ("si_relax", "si_md", "fe_noncolin_scf"):
            text = sample(case)
            start = text.index('name="initialpos"')
            end = text.index("</structure>", start)
            offset = text.rindex("<v>", start, end) + len("<v>") + 5
            with self.subTest(case=case):
                parser = self.check(text, offset)
                self.assertEqual(parser.data["structures"], [])

    def test_cut_in_the_final_positions_keeps_every_step(self):
        text = sample("si_relax")
        start = text.index('name="finalpos"')
        end = text.index("</structure>", start)
        parser = self.check(text, text.rindex("<v>", start, end) + len("<v>") + 5)
        self.assertEqual(len(parser.data["scan_steps"]), 3)
        last = parser.data["scan_steps"][-1]
        # Without finalpos the last complete step is the structure shown.
        self.assertEqual(parser.data["coords"], last["coords"])

    def test_cut_just_before_each_closing_tag_of_the_head(self):
        text = sample("fe_noncolin_scf")
        head = text.index("<calculation>")
        for m in re.finditer(r"</(?:v|i|c|r)>", text[:head]):
            with self.subTest(offset=m.start()):
                self.check(text, m.start() - 1)


class TestDamagedRows(unittest.TestCase):
    def test_short_stress_row_is_left_out(self):
        text = sample("si_relax")
        start = text.index('<varray name="stress" >')
        row = text.index("<v>", start)
        end = text.index("</v>", row)
        # A number lost from the first stress row of step 1.
        damaged = text[:row] + "<v>  1.0  2.0 " + text[end:]
        parser = parse(damaged)
        steps = parser.data["scan_steps"]
        self.assertEqual(len(steps), 3)
        self.assertNotIn("stress_kbar", steps[0])
        self.assertIn("stress_kbar", steps[1])


if __name__ == "__main__":
    unittest.main()
