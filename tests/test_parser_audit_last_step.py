"""
tests/test_parser_audit_last_step.py

A last ionic step that cannot be used (VASP wrote NaN after the SCF blew up,
or it has no structure) must not leave the run "Terminated normally" with the
previous step's energy next to the unusable step's structure.
"""

import math
import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_last_step")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
#: si_relax/OSZICAR, step 2: "2 F= -.10812645E+02".
STEP2_F = -10.812645


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


def nan_last_step():
    """si_relax as VASP writes it when the third step's SCF diverges."""
    text = sample("si_relax")
    start = text.rindex("<calculation>")
    head, body = text[:start], text[start:]
    body = re.sub(
        r'(<i name="(?:e_fr_energy|e_wo_entrp|e_0_energy)">)\s*[-\d.]+',
        r"\1   NaN ",
        body,
    )

    def nan_rows(match):
        return (
            match.group(1)
            + re.sub(r"-?\d+\.\d+", "NaN", match.group(2))
            + match.group(3)
        )

    body = re.sub(
        r'(<varray name="(?:forces|stress)" >)(.*?)(</varray>)',
        nan_rows,
        body,
        flags=re.DOTALL,
    )
    end = body.index('<structure name="finalpos"')
    final = re.sub(
        r'(<varray name="positions" >)(.*?)(</varray>)',
        nan_rows,
        body[end:],
        flags=re.DOTALL,
    )
    return head + body[:end] + final


def step2_coords():
    return parse(sample("si_relax"))["scan_steps"][1]["coords"]


class TestNonFiniteLastStep(unittest.TestCase):
    def setUp(self):
        self.data = parse(nan_last_step())

    def test_status_names_the_step(self):
        self.assertEqual(
            self.data["termination_status"],
            "Terminated (ionic step 3 has a non-finite energy; results are of step 2)",
        )
        self.assertEqual(
            self.data["skipped_steps"],
            [{"ionic_step": 3, "reason": "a non-finite energy"}],
        )
        self.assertFalse(self.data["converged"])

    def test_energy_and_structure_are_of_one_step(self):
        self.assertAlmostEqual(self.data["final_energy_ev"], STEP2_F, places=5)
        self.assertEqual(self.data["coords"], step2_coords())
        self.assertTrue(
            all(math.isfinite(v) for row in self.data["coords"] for v in row)
        )
        self.assertFalse(self.data["isolated_molecule"])

    def test_running_job_says_so_too(self):
        text = nan_last_step()
        cut = text.rindex("</calculation>") + len("</calculation>")
        data = parse(text[:cut])
        self.assertEqual(
            data["termination_status"],
            "Running or stopped early (3 complete ionic steps; the last has a non-finite energy)",
        )


class TestLastStepWithoutStructure(unittest.TestCase):
    def test_status_and_shown_step(self):
        text = sample("si_relax")
        start = text.rindex("<calculation>")
        body = re.sub(
            r"<structure>.*?</structure>\n", "", text[start:], count=1, flags=re.DOTALL
        )
        data = parse(text[:start] + body)
        self.assertEqual(
            data["termination_status"],
            "Terminated (ionic step 3 has no readable structure; results are of step 2)",
        )
        self.assertAlmostEqual(data["final_energy_ev"], STEP2_F, places=5)
        self.assertEqual(data["coords"], step2_coords())


class TestIsolatedWithNaN(unittest.TestCase):
    def test_nan_coordinates_are_not_a_molecule(self):
        cell = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]
        self.assertTrue(P.is_isolated([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]], cell))
        nan = float("nan")
        self.assertFalse(P.is_isolated([[nan, nan, nan], [1.1, 0.0, 0.0]], cell))


if __name__ == "__main__":
    unittest.main()
