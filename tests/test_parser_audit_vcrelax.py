"""
tests/test_parser_audit_vcrelax.py

A cell relaxation (ISIF >= 3) is converged by VASP's test only when the
stress is too: in si_vcrelax (EDIFFG = -0.01) the forces are zero by
symmetry at every step, yet VASP went on until OUTCAR's pressure fell from
-54.92 and 38.54 to 0.01 kB and printed "reached required accuracy" only
after step 3. Without OUTCAR the parser cannot repeat that test, so the
convergence is unknown, not taken from the forces. Each step carries its
largest stress component (OUTCAR's "in kB" lines) as information.
"""

import contextlib
import io
import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_vcrelax")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(case, name):
    with open(os.path.join(SAMPLES, case, name), encoding="latin-1") as f:
        return f.read()


def parse(text, filename=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, filename)
    return parser.data


def cut_to_two_steps():
    """si_vcrelax as if NSW were 2: VASP stops after step 2, still under stress."""
    text = read("si_vcrelax", "vasprun.xml")
    starts = [m.start() for m in re.finditer(r"<calculation>", text)]
    ends = [m.end() for m in re.finditer(r"</calculation>", text)]
    text = text[: starts[2]] + text[ends[2] :]
    return re.sub(r'(<i type="int" name="NSW">)\s*\d+', r"\g<1>      2", text)


class TestConvergenceWithoutOutcar(unittest.TestCase):
    def test_complete_run_is_unknown(self):
        data = parse(read("si_vcrelax", "vasprun.xml"))
        self.assertEqual(data["calculation"], "vc-relax")
        self.assertIsNone(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_all_nsw_steps_used_is_unknown_too(self):
        """It may have converged on the very last step: the status must not deny it."""
        data = parse(cut_to_two_steps())
        self.assertIsNone(data["converged"])
        self.assertEqual(
            data["termination_status"],
            "Terminated (all NSW steps used; convergence unknown)",
        )

    def test_outcar_decides_when_present(self):
        path = os.path.join(SAMPLES, "si_vcrelax", "vasprun.xml")
        self.assertIn("reached required accuracy", read("si_vcrelax", "OUTCAR"))
        data = parse(read("si_vcrelax", "vasprun.xml"), path)
        self.assertTrue(data["outcar_read"])
        self.assertIs(data["converged"], True)

    def test_relax_with_fixed_cell_still_uses_forces(self):
        data = parse(read("si_relax", "vasprun.xml"))
        self.assertIs(data["converged"], True)
        for step in data["scan_steps"]:
            self.assertNotIn("cell gradient", step["convergence"])


class TestCellGradient(unittest.TestCase):
    def test_largest_stress_component_per_step(self):
        outcar = read("si_vcrelax", "OUTCAR")
        rows = [
            [abs(float(v)) for v in line.split()[2:8]]
            for line in outcar.splitlines()
            if line.startswith("  in kB")
        ]
        steps = parse(read("si_vcrelax", "vasprun.xml"))["scan_steps"]
        self.assertEqual(len(steps), len(rows))
        for step, row in zip(steps, rows):
            cell = step["convergence"]["cell gradient"]
            self.assertAlmostEqual(cell["value"], max(row), places=4)
            self.assertEqual(cell["converged"], "INFO")
        # The forces alone pass at every step.
        self.assertEqual(steps[0]["convergence"]["max gradient"]["converged"], "YES")

    def test_no_value_against_an_unstated_target_pressure(self):
        text = read("si_vcrelax", "vasprun.xml").replace(
            '<i name="PSTRESS">      0.00000000</i>',
            '<i name="PSTRESS">     10.00000000</i>',
        )
        self.assertIn("10.00000000", text)
        for step in parse(text)["scan_steps"]:
            self.assertNotIn("cell gradient", step["convergence"])


class TestCliWording(unittest.TestCase):
    def test_unknown_is_said(self):
        cli = gui_harness.load_isolated("cli")
        folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, folder, True)
        path = os.path.join(folder, "vasprun.xml")
        with open(path, "w", encoding="latin-1") as f:
            f.write(read("si_vcrelax", "vasprun.xml"))
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            code = cli.main(["parse", path])
        self.assertEqual(code, 0)
        self.assertIn("Steps:       3 (convergence unknown)", out.getvalue())


if __name__ == "__main__":
    unittest.main()
