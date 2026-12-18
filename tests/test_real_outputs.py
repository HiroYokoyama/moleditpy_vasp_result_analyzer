"""
tests/test_real_outputs.py

VASPParser on the real VASP 6.5.1 outputs of tests/sample_outputs (see its
README), checked against what VASP itself wrote beside each vasprun.xml:
OSZICAR's energies, temperatures and magnetization, and OUTCAR's status.
"""

import math
import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_real_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
#: Every run with a vasprun.xml (a NEB keeps its runs in the image folders).
CASES = sorted(
    name
    for name in os.listdir(SAMPLES)
    if os.path.isfile(os.path.join(SAMPLES, name, "vasprun.xml"))
)
#: An OSZICAR ionic-step line; "DOF=" of a linear-response run is not one.
_IONIC = re.compile(r"^\s*\d+\s+(?:T=\s*(\S+).*?)?F=\s*(\S+)", re.MULTILINE)

_CACHE = {}


def parsed(case):
    if case not in _CACHE:
        path = os.path.join(SAMPLES, case, "vasprun.xml")
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
        _CACHE[case] = parser.data
    return _CACHE[case]


def oszicar(case):
    path = os.path.join(SAMPLES, case, "OSZICAR")
    if not os.path.exists(path):
        return []
    with open(path, encoding="latin-1") as f:
        return _IONIC.findall(f.read())


@unittest.skipUnless(CASES, "no sample outputs")
class TestAgainstOszicar(unittest.TestCase):
    def test_every_ionic_step_and_its_energy(self):
        for case in CASES:
            steps = oszicar(case)
            if not steps:
                continue
            with self.subTest(case=case):
                data = parsed(case)
                self.assertEqual(len(data["scan_steps"]), len(steps))
                for step, (_t, energy) in zip(data["scan_steps"], steps):
                    self.assertAlmostEqual(
                        step["energy_ry"] * P.RY_TO_EV, float(energy), delta=1e-6
                    )

    def test_md_temperature(self):
        for case in ("si_md", "si_md_nve"):
            with self.subTest(case=case):
                steps = parsed(case)["scan_steps"]
                for step, (temp, _e) in zip(steps, oszicar(case)):
                    # OSZICAR rounds to whole kelvins.
                    self.assertAlmostEqual(step["temperature_k"], float(temp), delta=0.6)

    def test_magnetization(self):
        self.assertAlmostEqual(parsed("fe_scf")["total_magnetization"], 2.0513)
        self.assertAlmostEqual(parsed("fe_dos")["total_magnetization"], 2.0513)
        noncollinear = parsed("fe_noncolin_scf")
        self.assertTrue(noncollinear["noncollinear"])
        self.assertEqual(noncollinear["total_magnetization_vector"][2], 2.0217)
        self.assertIsNone(parsed("si_scf")["total_magnetization"])


@unittest.skipUnless(CASES, "no sample outputs")
class TestStatus(unittest.TestCase):
    EXPECTED = {
        "si_scf": ("scf", "Terminated normally"),
        "si_scf_unconverged": ("scf", "Terminated (SCF not converged)"),
        "si_relax": ("relax", "Terminated normally"),
        "si_vcrelax": ("vc-relax", "Terminated normally"),
        "si_relax_unconverged": ("relax", "Terminated (geometry not converged)"),
        "si_aborted": ("relax", "Stopped by STOPCAR (3 complete ionic steps)"),
        "si_bands": ("bands", "Terminated normally"),
        "si_dos": ("nscf", "Terminated normally"),
        "si_md": ("md", "Terminated normally"),
        "si_phonon_fd": ("phonon", "Terminated normally"),
        "sic_phonon_gamma": ("phonon", "Terminated normally"),
        "au_soc_bands": ("bands", "Terminated normally"),
    }

    def test_calculation_and_status(self):
        for case, (kind, status) in self.EXPECTED.items():
            with self.subTest(case=case):
                data = parsed(case)
                self.assertEqual(data["calculation"], kind)
                self.assertEqual(data["termination_status"], status)

    def test_error_message_from_outcar(self):
        data = parsed("si_error")
        self.assertTrue(
            data["termination_status"].startswith(
                "Error termination (The number of bands is not sufficient"
            )
        )
        self.assertIn("I found NBANDS = 2, NELECT = 8.", data["error"]["message"])
        self.assertEqual(data["scan_steps"], [])

    def test_relax_convergence_as_outcar_says(self):
        for case in CASES:
            data = parsed(case)
            if not (data["calculation"] or "").endswith("relax"):
                continue
            with self.subTest(case=case):
                with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
                    reached = "reached required accuracy" in f.read()
                self.assertTrue(data["outcar_read"])
                self.assertEqual(data["converged"], reached)

    def test_linear_response_steps_are_not_the_scf(self):
        (trace,) = parsed("sic_phonon_gamma")["scf_traces"]
        self.assertLess(len(trace["iterations"]), 60)
        self.assertAlmostEqual(trace["converged_energy"], -15.052617, places=5)


@unittest.skipUnless(CASES, "no sample outputs")
class TestStructureAndBands(unittest.TestCase):
    def test_molecule_in_a_box(self):
        data = parsed("h2o_relax")
        self.assertTrue(data["isolated_molecule"])
        self.assertEqual(sorted(data["atoms"]), ["H", "H", "O"])

    def test_line_mode_path(self):
        data = parsed("si_bands")
        self.assertEqual(data["kpoints_mode"], "listgenerated")
        self.assertEqual(set(data["bands"]["eigenvalues"]), {"none"})

    def test_every_energy_is_finite(self):
        for case in CASES:
            for step in parsed(case)["scan_steps"]:
                self.assertTrue(math.isfinite(step["energy_ry"]), case)

    def test_a_file_without_its_outcar_falls_back_to_ediffg(self):
        path = os.path.join(SAMPLES, "si_relax", "vasprun.xml")
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), "elsewhere/vasprun.xml")
        self.assertFalse(parser.data["outcar_read"])
        self.assertTrue(parser.data["converged"])


if __name__ == "__main__":
    unittest.main()
