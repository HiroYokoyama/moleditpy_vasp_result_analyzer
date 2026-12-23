"""
tests/test_regression_wrong_results.py

Bugs that gave plausible numbers with no error, each checked against what
VASP itself wrote (OUTCAR beside each sample), or against VASP's own rule
where no sample covers it.
"""

import math
import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_regression_parser")
RY = P.RY_TO_EV

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_phonon_fd"))


def parse_text(text, path):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


def parsed(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    with open(path, encoding="latin-1") as f:
        return parse_text(f.read(), path)


def outcar(case):
    with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
        return f.read()


def terms_ev(parser):
    return {t["label"]: t["value"] * RY for t in parser.data["energy_components"]}


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFiniteDifferencePhonons(unittest.TestCase):
    """IBRION 5: VASP's later ionic steps and finalpos are displaced copies."""

    def setUp(self):
        self.parser = parsed("si_phonon_fd")
        self.data = self.parser.data

    def test_energy_is_the_undisplaced_structure(self):
        first = re.findall(r"free  energy   TOTEN  =\s*(\S+)", outcar("si_phonon_fd"))[
            0
        ]
        self.assertAlmostEqual(self.data["final_energy_ev"], float(first), places=6)
        self.assertAlmostEqual(
            terms_ev(self.parser)["e_fr_energy"], float(first), places=5
        )

    def test_structure_is_not_displaced(self):
        # Diamond Si: the second atom at a quarter of the cell diagonal.
        a, b = self.data["coords"]
        self.assertEqual(a, [0.0, 0.0, 0.0])
        self.assertAlmostEqual(b[0], b[2], places=9)
        self.assertAlmostEqual(b[1], b[2], places=9)

    def test_no_bands_of_a_displaced_copy(self):
        # VASP writes eigenvalues and E_F only for the last (displaced) step.
        self.assertIsNone(self.data["fermi_energy_ev"])
        self.assertIsNone(self.data["bands"])

    def test_oszicar_still_matches(self):
        self.assertTrue(self.data["oszicar_read"])
        self.assertEqual(len(self.data["scan_steps"]), 13)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestLinearResponseEnergyTerms(unittest.TestCase):
    def test_terms_are_the_ground_state(self):
        # IBRION 8 appends its perturbation steps to the one ionic step; the
        # last of them gave e_fr_energy = -312 eV in the Energy Terms tab.
        terms = terms_ev(parsed("sic_phonon_gamma"))
        self.assertAlmostEqual(terms["e_fr_energy"], -15.052617, places=5)


class TestForceConvergence(unittest.TestCase):
    """VASP stops a relax when the force on every atom (its norm) is below |EDIFFG|."""

    def test_norm_not_component(self):
        conv = P._convergence(
            [[0.008, 0.008, 0.008], [0.0, 0.0, 0.001]], None, {"max gradient": 0.01}
        )["max gradient"]
        self.assertAlmostEqual(conv["value"], math.sqrt(3) * 0.008)
        self.assertEqual(conv["converged"], "NO")

    def test_fixed_atoms_and_components(self):
        conv = P._convergence(
            [[0.5, 0.5, 0.5], [0.003, 0.004, 0.9]],
            [[False] * 3, [True, True, False]],
            {"max gradient": 0.01},
        )["max gradient"]
        self.assertAlmostEqual(conv["value"], 0.005)
        self.assertEqual(conv["converged"], "YES")

    def test_partial_flags_of_a_skew_cell_fix_a_cell_vector(self):
        # Selective dynamics fixes fractional coordinates: on the fcc cell
        # "F T T" fixes the a1 coordinate. VASP removes the a1 part of the
        # force, in the basis a1, a2, a3 (si_seldyn_direct and _cart, where
        # only that rule reproduces the step VASP called converged). By hand,
        # F = (-0.005, 0, 0) = c1 a1 + c2 a2 + c3 a3 with a_i of length
        # 2.715 * sqrt(2): c1 = 0.005 / 5.43, c2 = c3 = -c1; without c1 it is
        # (-0.005, -0.0025, -0.0025), of norm 0.005 * sqrt(1.5).
        text = (
            synthetic.si_relax()
            .replace('<v type="logical">F F F </v>', '<v type="logical">T T T </v>', 1)
            .replace(
                '<v type="logical">T T T </v>\n  </varray>',
                '<v type="logical">F T T </v>\n  </varray>',
            )
        )
        with tempfile.TemporaryDirectory() as tmp:
            data = parse_text(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertEqual(data["free_axes"][1], [False, True, True])
        last = data["scan_steps"][-1]
        for got, want in zip(last["gradients"][1]["vector"], (0.005, 0.0025, 0.0025)):
            self.assertAlmostEqual(got, want, places=9)
        self.assertNotIn("fixed_axes", last["gradients"][1])
        self.assertAlmostEqual(
            last["convergence"]["max gradient"]["value"],
            0.005 * math.sqrt(1.5),
            places=9,
        )


class TestRelaxStatus(unittest.TestCase):
    def test_converged_on_the_last_allowed_step(self):
        # si_relax: two ionic steps, the last force 0.005 < |EDIFFG| = 0.01.
        text = synthetic.si_relax().replace(
            '<i type="int" name="NSW">20</i>', '<i type="int" name="NSW">2</i>'
        )
        with tempfile.TemporaryDirectory() as tmp:
            data = parse_text(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertTrue(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_not_converged_on_the_last_allowed_step(self):
        text = (
            synthetic.si_relax()
            .replace(
                '<i type="int" name="NSW">20</i>', '<i type="int" name="NSW">2</i>'
            )
            .replace("[-0.005, 0.0, 0.0]", "[-0.05, 0.0, 0.0]")
        )
        text = text.replace("-0.005 0.0 0.0", "-0.05 0.0 0.0")
        with tempfile.TemporaryDirectory() as tmp:
            data = parse_text(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertFalse(data["converged"])
        self.assertEqual(
            data["termination_status"], "Terminated (geometry not converged)"
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestScfOnTheLastAllowedStep(unittest.TestCase):
    def test_converged_in_exactly_nelm_steps(self):
        # si_scf converges in 11 electronic steps; with NELM = 11 VASP has
        # still converged, which the run's last energy change shows.
        src = os.path.join(SAMPLES, "si_scf", "vasprun.xml")
        with open(src, encoding="latin-1") as f:
            text = f.read()
        text = re.sub(r'(name="NELM">)\s*60<', r"\g<1>    11<", text)
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("OUTCAR", "OSZICAR"):
                shutil.copy(os.path.join(SAMPLES, "si_scf", name), tmp)
            data = parse_text(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertEqual(len(data["scf_traces"][0]["iterations"]), 11)
        self.assertEqual(data["unconverged_scf"], [])
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_real_unconverged_run_is_still_flagged(self):
        data = parsed("si_scf_unconverged").data
        self.assertEqual(data["unconverged_scf"], [1])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestNonSelfConsistentRuns(unittest.TestCase):
    def test_no_stress_and_a_flagged_energy(self):
        # si_bands (ICHARG = 11) reported -9.5246 eV and 63.50 kbar as if they
        # were the structure's; the SCF run gives -10.8144 eV and 19.48 kbar.
        for case in ("si_bands", "si_dos", "fe_dos", "au_soc_bands"):
            data = parsed(case).data
            with self.subTest(case=case):
                self.assertTrue(data["non_self_consistent"])
                self.assertIsNone(data["pressure_kbar"])
                self.assertIsNone(data["stress_kbar"])
        self.assertFalse(parsed("si_scf").data["non_self_consistent"])
        self.assertIsNotNone(parsed("si_scf").data["pressure_kbar"])


_ELECTRONIC = re.compile(r"^(?:DAV|RMM|CG|SDA|ALG|EDD|DIA|DMP)\s*:")


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestScfTraceMatchesOszicar(unittest.TestCase):
    def test_every_electronic_step_of_every_ionic_step(self):
        # The trace dropped the last steps at the final energy (si_md: 84 of
        # 101); only a linear-response run has steps to cut (sic: 15 of 120).
        for case in sorted(os.listdir(SAMPLES)):
            oszicar = os.path.join(SAMPLES, case, "OSZICAR")
            if not os.path.isfile(oszicar):
                continue
            counts, n = [], 0
            with open(oszicar, encoding="latin-1") as f:
                for line in f:
                    if _ELECTRONIC.match(line):
                        n += 1
                    elif " F=" in line:
                        if n:  # an ML force-field step has none
                            counts.append(n)
                        n = 0
            traces = parsed(case).data["scf_traces"]
            with self.subTest(case=case):
                self.assertEqual([len(t["iterations"]) for t in traces], counts)


class TestMDTemperature(unittest.TestCase):
    def test_selective_dynamics_counts_free_coordinates(self):
        self.assertEqual(P._degrees_of_freedom(None, 8), 21)
        free = [[False] * 3] * 4 + [[True] * 3] * 4
        self.assertEqual(P._degrees_of_freedom(free, 8), 12)
        self.assertEqual(P._degrees_of_freedom([[True] * 3] * 8, 8), 21)


if __name__ == "__main__":
    unittest.main()
