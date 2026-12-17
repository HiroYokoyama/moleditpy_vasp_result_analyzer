"""
tests/test_parser.py

VASPParser on the synthetic vasprun.xml files of tests/synthetic.py: what it
reads and how it converts it. Those numbers are invented, so these tests check
the reading, not physical results.
"""

import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_parser_test")
RY = 13.605693122990
BOHR = 0.529177210903


def parsed(name):
    parser = P.VASPParser()
    parser.load_from_memory(synthetic.text(name), name)
    return parser


class TestSCF(unittest.TestCase):
    def setUp(self):
        self.parser = parsed("si_scf.xml")
        self.data = self.parser.data

    def test_job(self):
        self.assertTrue(self.parser.complete)
        self.assertEqual(self.data["program"], "VASP")
        self.assertEqual(self.data["version"], "6.4.2")
        self.assertEqual(self.data["calculation"], "scf")
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["incar"]["SYSTEM"], "Si scf")

    def test_structure_in_angstrom(self):
        self.assertEqual(self.data["atoms"], ["Si", "Si"])
        self.assertEqual(self.data["lattice"], synthetic.SI_CELL)
        for got, want in zip(self.data["coords"][1], [1.3575, 1.3575, 1.3575]):
            self.assertAlmostEqual(got, want)
        a1 = math.hypot(*synthetic.SI_CELL[0])
        self.assertAlmostEqual(self.data["alat_bohr"], a1 / BOHR)
        self.assertFalse(self.data["isolated_molecule"])

    def test_energy_in_ry(self):
        self.assertAlmostEqual(self.data["final_energy_ev"], -10.851)
        self.assertAlmostEqual(self.data["final_energy_ry"], -10.851 / RY)
        self.assertEqual(len(self.data["scan_steps"]), 1)
        self.assertAlmostEqual(self.data["scan_steps"][0]["energy"], -10.851 / RY / 2)

    def test_scf_trace(self):
        (trace,) = self.data["scf_traces"]
        self.assertEqual([d["iter"] for d in trace["iterations"]], [1, 2, 3, 4])
        self.assertIsNone(trace["iterations"][0]["accuracy"])
        # eV, VASP's unit.
        self.assertAlmostEqual(trace["iterations"][-1]["accuracy"], 0.001)
        self.assertEqual(self.data["unconverged_scf"], [])

    def test_stress_and_pressure(self):
        self.assertEqual(self.data["stress_kbar"][0], [-5.0, 0.0, 0.0])
        self.assertAlmostEqual(self.data["pressure_kbar"], -5.0)

    def test_bands_and_weights(self):
        bands = self.data["bands"]
        self.assertEqual(list(bands["eigenvalues"]), ["none"])
        self.assertEqual(bands["eigenvalues"]["none"][0][0], -5.8)
        # A spin-unpolarized run carries the factor 2 pw.x's weights hold.
        self.assertAlmostEqual(sum(p["weight"] for p in self.data["kpoint_list"]), 2.0)
        self.assertEqual(self.data["fermi_energy_ev"], 6.2)
        self.assertEqual(self.data["kpoints_mode"], "Gamma")

    def test_kpoints_in_two_pi_over_alat(self):
        # (0.5, 0, 0) of an fcc cell is half the first reciprocal vector.
        k = self.data["kpoint_list"][1]["k"]
        a = 5.43
        alat = math.hypot(*synthetic.SI_CELL[0])
        expected = [-0.5 / a * alat, 0.5 / a * alat, 0.5 / a * alat]
        for got, want in zip(k, expected):
            self.assertAlmostEqual(got, want)

    def test_settings(self):
        rows = dict(self.data["settings"])
        self.assertEqual(rows["Electrons"], "8.0")
        self.assertEqual(rows["k points"], "2")

    def test_energy_terms_in_ry(self):
        terms = {t["label"]: t["value"] for t in self.data["energy_components"]}
        self.assertAlmostEqual(terms["ewald"], -100.0 / RY)


class TestStatus(unittest.TestCase):
    def test_scf_hit_nelm(self):
        data = parsed("si_scf_unconverged.xml").data
        self.assertEqual(data["unconverged_scf"], [1])
        self.assertEqual(data["termination_status"], "Terminated (SCF not converged)")

    def test_truncated_file_keeps_complete_steps(self):
        parser = parsed("si_relax_truncated.xml")
        self.assertFalse(parser.complete)
        self.assertEqual(len(parser.data["scan_steps"]), 1)
        self.assertTrue(
            parser.data["termination_status"].startswith("Running or stopped early")
        )
        self.assertFalse(parser.data["converged"])

    def test_other_xml_is_no_run(self):
        parser = P.VASPParser()
        parser.load_from_memory("<project><calculation/></project>\n", "x.xml")
        self.assertEqual(parser.data["scan_steps"], [])
        self.assertTrue(parser.data["termination_status"].startswith("Error termination"))

    def test_not_xml(self):
        parser = P.VASPParser()
        parser.load_from_memory("just text\n", "x.xml")
        self.assertTrue(parser.data["termination_status"].startswith("Error termination"))


class TestRelax(unittest.TestCase):
    def setUp(self):
        self.data = parsed("si_relax.xml").data

    def test_kind_and_convergence(self):
        self.assertEqual(self.data["calculation"], "relax")
        self.assertTrue(self.data["converged"])
        self.assertEqual(len(self.data["scan_steps"]), 2)
        self.assertEqual(len(self.data["structures"]), 3)  # initial + 2 steps

    def test_forces_in_ev_per_angstrom_with_fixed_atoms(self):
        step = self.data["scan_steps"][0]
        self.assertAlmostEqual(step["forces_ev_a"][1][0], -0.5)
        self.assertEqual(self.data["free_axes"], [[False] * 3, [True] * 3])
        self.assertEqual(step["gradients"][0]["fixed_axes"], ["x", "y", "z"])
        conv = step["convergence"]["max gradient"]
        self.assertAlmostEqual(conv["tolerance"], 0.01)
        self.assertEqual(conv["converged"], "NO")
        last = self.data["scan_steps"][-1]["convergence"]["max gradient"]
        self.assertEqual(last["converged"], "YES")

    def test_final_structure(self):
        # y = f1 * a1y + f3 * a3y: the moved atom's last position, finalpos.
        self.assertAlmostEqual(self.data["coords"][1][1], (0.252 + 0.25) * 2.715)


class TestOther(unittest.TestCase):
    def test_line_mode_is_a_bands_run(self):
        data = parsed("si_bands.xml").data
        self.assertEqual(data["calculation"], "bands")
        self.assertEqual(len(data["bands"]["kpoints"]), 5)

    def test_spin_polarized(self):
        data = parsed("fe_spin_scf.xml").data
        self.assertEqual(set(data["bands"]["eigenvalues"]), {"up", "down"})
        self.assertAlmostEqual(sum(p["weight"] for p in data["kpoint_list"]), 1.0)
        # Rounded occupations give it only roughly: OSZICAR's value or none.
        self.assertIsNone(data["total_magnetization"])

    def test_molecule_in_a_box(self):
        data = parsed("n2_box.xml").data
        self.assertTrue(data["isolated_molecule"])

    def test_md(self):
        data = parsed("si_md.xml").data
        self.assertEqual(data["calculation"], "md")
        steps = data["scan_steps"]
        self.assertEqual([s["md_step"] for s in steps], [1, 2, 3])
        self.assertAlmostEqual(steps[1]["time_ps"], 0.004)
        self.assertAlmostEqual(steps[0]["ekin_ry"], 0.05 / RY)
        self.assertAlmostEqual(steps[0]["temperature_k"], 2 * 0.05 / (3 * 8.617333262e-5))
        self.assertAlmostEqual(steps[0]["constant_ry"], -10.75 / RY)

    def test_progress_is_reported(self):
        calls = []
        parser = P.VASPParser()
        parser.load_from_memory(
            synthetic.text("si_scf.xml"), progress=lambda *a: calls.append(a)
        )
        self.assertEqual(calls[-1][2], "Finished")
        self.assertEqual(len(calls), len(P.VASPParser.PARSE_STEPS) + 1)


if __name__ == "__main__":
    unittest.main()
