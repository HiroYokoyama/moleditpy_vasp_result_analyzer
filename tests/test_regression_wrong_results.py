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
import xml.etree.ElementTree as ET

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


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestHybridPathGap(unittest.TestCase):
    """The mesh's Fermi energy lies anywhere in the mesh's gap, even below the path's VBM."""

    def _data(self, fermi):
        path = os.path.join(SAMPLES, "si_hse_bands", "vasprun.xml")
        with open(path, encoding="latin-1") as f:
            root = ET.fromstring(f.read().partition("?>")[2])
        # A 2x2x2 Monkhorst-Pack mesh without Gamma: points 2 and 5 of the sample's eight.
        dropped = [i for i in range(8) if i not in (1, 4)]

        def drop(parent, tag):
            rows = parent.findall(tag)
            for i in dropped:
                parent.remove(rows[i])

        for varray in root.find("kpoints").findall("varray"):
            drop(varray, "v")
        calc = root.findall("calculation")[-1]
        drop(calc.find("eigenvalues/array/set/set"), "set")
        calc.find("dos/i[@name='efermi']").text = f" {fermi:.8f} "
        return parse_text(ET.tostring(root, encoding="unicode"), "").data

    def _gap(self, data):
        return sys.modules[P.__package__ + ".bandgap"].band_gap(data)

    def test_path_above_the_mesh_fermi_energy_is_no_metal(self):
        # Bisected on that mesh with SIGMA = 0.05; band 4 reaches 5.4771 eV on the path.
        gap = self._gap(self._data(4.94826109))
        self.assertFalse(gap["metal"])
        self.assertAlmostEqual(gap["gap"], 6.6741 - 5.4771, places=4)

    def test_same_gap_as_with_a_fermi_energy_in_the_gap(self):
        gap = self._gap(self._data(6.0))
        self.assertAlmostEqual(gap["gap"], 6.6741 - 5.4771, places=4)
        self.assertEqual(gap["method"], "Fermi energy")

    def test_a_band_crossing_on_the_mesh_stays_a_metal(self):
        data = self._data(4.0)
        mesh = data["bands"]["eigenvalues"]["none"][:2]
        self.assertNotEqual(*(sum(e < 4.0 for e in values) for values in mesh))
        self.assertTrue(self._gap(data)["metal"])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestAllElectronicStepsUsed(unittest.TestCase):
    """VASP stops when dE and d eps are both below EDIFF; vasprun.xml has only dE.

    fe_nupdown as if NELM had been 12: there dE = -5.5E-7 and d eps = -1.4E-6,
    with EDIFF = 1E-6, and VASP went on.
    """

    def _data(self, outcar_line=None, oszicar_steps=None):
        sample = os.path.join(SAMPLES, "fe_nupdown")
        with open(os.path.join(sample, "vasprun.xml"), encoding="latin-1") as f:
            xml = f.read()
        steps = list(re.finditer(r"\s*<scstep>.*?</scstep>", xml, re.S))
        energy = re.findall(r'name="e_fr_energy">\s*(\S+)', steps[11].group())[-1]
        xml = xml[: steps[11].end()] + xml[steps[-1].end() :]
        xml = re.sub(r'(name="NELM">)\s*60', r"\g<1>    12", xml)
        head, tail = xml.rsplit("</scstep>", 1)
        tail = re.sub(r'(name="e_fr_energy">)\s*\S+', rf"\g<1> {energy}", tail, count=1)
        with tempfile.TemporaryDirectory() as folder:
            if outcar_line:
                text = outcar("fe_nupdown").replace(
                    "aborting loop because EDIFF is reached", outcar_line
                )
                with open(os.path.join(folder, "OUTCAR"), "w", encoding="latin-1") as f:
                    f.write(text)
            if oszicar_steps:
                with open(os.path.join(sample, "OSZICAR"), encoding="latin-1") as f:
                    lines = f.read().splitlines()
                n = next(i for i, l in enumerate(lines) if " F=" in l)
                first = n - 14  # the sample's 14 electronic steps
                final = re.sub(r"F=\s*\S+", f"F= {float(energy):.8E}", lines[n])
                kept = lines[:first] + lines[first : first + oszicar_steps] + [final]
                with open(os.path.join(folder, "OSZICAR"), "w", encoding="latin-1") as f:
                    f.write("\n".join(kept) + "\n")
            return parse_text(
                head + "</scstep>" + tail, os.path.join(folder, "vasprun.xml")
            ).data

    def test_outcar_says_unconverged(self):
        data = self._data("aborting loop EDIFF was not reached (unconverged)")
        self.assertTrue(data["outcar_read"])
        self.assertEqual(data["unconverged_scf"], [1])
        self.assertEqual(data["termination_status"], "Terminated (SCF not converged)")

    def test_outcar_says_converged(self):
        data = self._data("aborting loop because EDIFF is reached")
        self.assertEqual((data["unconverged_scf"], data["unknown_scf"]), ([], []))
        self.assertEqual(data["termination_status"], "Terminated normally")

    def test_oszicar_has_the_band_energy_change(self):
        data = self._data(oszicar_steps=12)
        self.assertTrue(data["oszicar_read"])
        self.assertEqual(data["unconverged_scf"], [1])

    def test_neither_file_leaves_it_unknown(self):
        data = self._data()
        self.assertEqual((data["unconverged_scf"], data["unknown_scf"]), ([], [1]))
        self.assertIn("SCF convergence unknown", data["termination_status"])

    def test_fused_oszicar_columns_tell_nothing(self):
        text = "DAV:  12  -0.8E+01  -0.5E-06******\n   1 F= -.8E+01 E0= -.8E+01\n"
        self.assertEqual(P._oszicar_reached(text, 1e-6), {})


if __name__ == "__main__":
    unittest.main()
