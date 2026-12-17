"""
tests/test_parser_audit_xml_errors.py

How the start of a vasprun.xml and a broken one are reported: a file that
is not well-formed before its end (an INCAR string with "&" echoed into the
XML, a NUL hole left on a network file system) is an error with its line and
column, not a run still going; a file cut short, or padded with NUL bytes at
its end, is still "Running or stopped early"; blanks before the declaration
and an empty file of a job that has just started are no error.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_xml_errors")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


def line_and_column(text, offset):
    """1-based line and column of *offset* in *text*."""
    return text.count("\n", 0, offset) + 1, offset - text.rfind("\n", 0, offset)


class TestMalformedXml(unittest.TestCase):
    def test_ampersand_in_system(self):
        text = sample("si_relax").replace("Si relax", "Si & Ge relax")
        data = parse(text)
        line, _column = line_and_column(text, text.index("&"))
        self.assertEqual(data["xml_error"]["line"], line)
        self.assertTrue(
            data["termination_status"].startswith("Unreadable vasprun.xml (")
        )
        self.assertIn(f"at line {line}, column", data["termination_status"])
        self.assertNotIn("Running", data["termination_status"])

    def test_nul_hole_in_the_middle(self):
        original = sample("si_relax")
        cut = original.index("<calculation>") + 2000
        text = original[:cut] + "\0" * 300 + original[cut:]
        data = parse(text)
        line, column = line_and_column(text, cut)
        self.assertEqual(
            (data["xml_error"]["line"], data["xml_error"]["column"]), (line, column)
        )
        self.assertTrue(data["termination_status"].startswith("Unreadable vasprun.xml"))
        self.assertTrue(
            data["termination_status"].endswith("0 complete ionic steps before it)")
        )

    def test_error_line_counts_the_blank_lines_before_the_declaration(self):
        text = "\n\n" + sample("si_relax").replace("Si relax", "Si & Ge relax")
        line, _column = line_and_column(text, text.index("&"))
        self.assertEqual(parse(text)["xml_error"]["line"], line)


class TestEndOfFile(unittest.TestCase):
    def test_nul_padding_at_the_end_is_a_cut_file(self):
        original = sample("si_relax")
        cut = original.index("</calculation>") + len("</calculation>")
        data = parse(original[:cut] + "\0" * 4096)
        self.assertIsNone(data["xml_error"])
        self.assertEqual(
            data["termination_status"],
            "Running or stopped early (1 complete ionic steps)",
        )

    def test_cut_file_is_no_xml_error(self):
        original = sample("si_relax")
        data = parse(original[: original.index("</calculation>") + 40])
        self.assertIsNone(data["xml_error"])

    def test_blank_lines_before_the_declaration(self):
        original = parse(sample("si_scf"))
        shifted = parse("\n  \n" + sample("si_scf"))
        self.assertEqual(shifted["termination_status"], "Terminated normally")
        self.assertEqual(shifted["final_energy_ev"], original["final_energy_ev"])

    def test_empty_file_of_a_starting_job(self):
        for text in ("", "\n", '<?xml version="1.0" encoding="ISO-8859-1"?>\n'):
            with self.subTest(text=text):
                self.assertEqual(
                    parse(text)["termination_status"], "Running (nothing written yet)"
                )

    def test_other_text_is_still_not_a_vasprun(self):
        outcar = os.path.join(SAMPLES, "si_scf", "OUTCAR")
        with open(outcar, encoding="latin-1") as f:
            text = f.read()
        for other in ("hello", text):
            with self.subTest(text=other[:20]):
                data = parse(other)
                self.assertEqual(
                    data["termination_status"], "Error termination (not a vasprun.xml)"
                )
                self.assertIsNone(data["xml_error"])


if __name__ == "__main__":
    unittest.main()
