"""
tests/test_parser_audit_md_time.py

The MD time axis starts at t = 0: in si_md the first ionic step's structure
is initialpos and OSZICAR's first temperature is TEBEG (300 K, the freshly
drawn velocities), and INCAR has POTIM = 2 (fs).
"""

import os
import shutil
import sys
import tempfile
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


def parsed(case, name=""):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    with open(path, encoding="latin-1") as f:
        parser = P.VASPParser()
        parser.load_from_memory(f.read(), path if not name else name)
    return parser.data


class TestForceFieldRuns(unittest.TestCase):
    """VASP writes the steps of an ML force field without <calculation>."""

    def test_the_same_run_written_every_step_and_every_fifth(self):
        every = {s["md_step"]: s for s in parsed("si_mlff_run")["scan_steps"]}
        fifth = {s["md_step"]: s for s in parsed("si_mlff_run_outblock5")["scan_steps"]}
        self.assertEqual(sorted(every), list(range(1, 101)))
        self.assertEqual(sorted(fifth), list(range(5, 101, 5)))
        for number, step in fifth.items():
            other = every[number]
            for key in ("time_ps", "energy_ry", "temperature_k", "constant_ry"):
                self.assertAlmostEqual(step[key], other[key], places=8)
            self.assertEqual(step["coords"], other["coords"])

    def test_the_step_numbers_without_oszicar_and_xdatcar(self):
        data = parsed("si_mlff_run_outblock5", name=" ")
        self.assertEqual([s["md_step"] for s in data["scan_steps"]], list(range(5, 101, 5)))
        self.assertNotIn("coords", data["scan_steps"][0])
        self.assertIn("energies only", data["positions_note"])

    def test_a_foreign_xdatcar_is_not_used(self):
        with tempfile.TemporaryDirectory() as folder:
            for name in ("vasprun.xml", "OUTCAR", "OSZICAR"):
                shutil.copy(os.path.join(SAMPLES, "si_mlff_run_outblock5", name), folder)
            shutil.copy(os.path.join(SAMPLES, "si_mlff_run", "XDATCAR"), folder)
            path = os.path.join(folder, "vasprun.xml")
            with open(path, encoding="latin-1") as f:
                parser = P.VASPParser()
                parser.load_from_memory(f.read(), path)
        self.assertNotIn("coords", parser.data["scan_steps"][-1])

    def test_training_joins_both_kinds_of_steps_in_order(self):
        data = parsed("si_mlff_train")
        steps = data["scan_steps"]
        self.assertEqual(len(steps), 60)
        self.assertEqual(data["force_field_steps"], 47)
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEqual([t["ionic_step"] for t in data["scf_traces"]][:3], [1, 2, 8])
        self.assertTrue(steps[2]["force_field"])

    def test_a_run_that_stopped_before_its_first_step(self):
        data = parsed("si_mlff_train_error")
        self.assertIn("ISIF = 0 or 1", data["termination_status"])
        self.assertEqual(data["scan_steps"], [])


class TestMovingCell(unittest.TestCase):
    def test_temperature_and_kinetic_energy_include_the_cell(self):
        # Langevin: 24 ionic (the centre of mass moves too) and 9 cell coordinates.
        steps = parsed("si_npt_md")["scan_steps"]
        self.assertAlmostEqual(steps[0]["temperature_k"], 282.81, places=2)  # OUTCAR
        self.assertAlmostEqual(steps[-1]["temperature_k"], 230.16, places=2)
        self.assertAlmostEqual(steps[0]["volume"], 160.103, places=3)
        for step in steps:
            self.assertAlmostEqual(
                step["energy_ry"] + step["ekin_ry"], step["constant_ry"], places=7
            )


if __name__ == "__main__":
    unittest.main()
