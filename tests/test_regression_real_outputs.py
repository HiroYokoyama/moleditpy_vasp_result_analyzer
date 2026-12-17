"""
tests/test_regression_real_outputs.py

The 0.2.2 audit items that were checked only on synthetic data, now on
VASP 6.5.1 runs of those cases (tests/sample_outputs). Every expected value
is one VASP wrote: OUTCAR, OSZICAR, XDATCAR, KPOINTS, or vasprun.xml read
directly.
"""

import os
import re
import sys
import types
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_real_outputs_parser")
PP = gui_harness.load_isolated("postproc")
GAP = gui_harness.load_isolated("bandgap")
GIF = gui_harness.load_isolated("gif_export")
W = gui_harness.load_isolated("postproc_windows")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_seldyn_direct"))


def path_of(case, name="vasprun.xml"):
    return os.path.join(SAMPLES, case, name)


def read(case, name):
    with open(path_of(case, name), encoding="latin-1") as f:
        return f.read()


def parsed(case):
    parser = P.VASPParser()
    parser.load_from_memory(read(case, "vasprun.xml"), path_of(case))
    return parser


def oszicar_column(case, key):
    return [
        float(v) for v in re.findall(rf"{key}=\s*([-+.\dE]+)", read(case, "OSZICAR"))
    ]


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSelectiveDynamicsOnASkewCell(unittest.TestCase):
    """Si fcc cell, atom 2 flagged F T T, once in a Direct and once in a
    Cartesian POSCAR. VASP held its first fractional coordinate in both."""

    CASES = ("si_seldyn_direct", "si_seldyn_cart")

    def test_flags_fix_the_fractional_coordinate_in_both_modes(self):
        for case in self.CASES:
            frames = read(case, "XDATCAR").split("Direct configuration=")[1:]
            first = [float(v) for v in frames[0].splitlines()[2].split()]
            last = [float(v) for v in frames[-1].splitlines()[2].split()]
            self.assertEqual(first[0], last[0], case)
            self.assertNotEqual(first[1:], last[1:], case)

    def test_forces_are_vasps_full_forces(self):
        # OUTCAR's first TOTAL-FORCE block, atom 2.
        for case in self.CASES:
            first = parsed(case).data["scan_steps"][0]
            for got, want in zip(
                first["forces_ev_a"][1], (0.213374, -0.749407, -0.213391)
            ):
                self.assertAlmostEqual(got, want, places=5)

    def test_convergence_matches_vasp_at_every_step(self):
        # VASP printed "reached required accuracy" after step 5 only
        # (EDIFFG = -0.01). The force left on atom 2 once its a1 part is
        # removed, per step: 0.46038, 0.18616, 0.03089, 0.02874, 0.00902.
        for case in self.CASES:
            parser = parsed(case)
            steps = parser.data["scan_steps"]
            maxima = [s["convergence"]["max gradient"]["value"] for s in steps]
            for got, want in zip(maxima, (0.46038, 0.18616, 0.03089, 0.02874, 0.00902)):
                self.assertAlmostEqual(got, want, places=4)
            verdicts = [s["convergence"]["max gradient"]["converged"] for s in steps]
            self.assertEqual(verdicts, ["NO"] * 4 + ["YES"], case)
            self.assertEqual(read(case, "OUTCAR").count("reached required accuracy"), 1)
            self.assertTrue(parser.data["converged"])
            self.assertTrue(parser._ediffg_reached())  # pylint: disable=protected-access


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestResponseOnlyRun(unittest.TestCase):
    """ALGO = CHI: one calculation with no structure, energy or SCF steps."""

    def test_ends_normally_with_no_ionic_step(self):
        data = parsed("si_chi_inverse").data
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEqual(data["skipped_steps"], [])
        self.assertEqual(data["scan_steps"], [])
        self.assertIsNone(data["final_energy_ry"])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestBornChargeOrientation(unittest.TestCase):
    """alpha-quartz: Z* is not symmetric, so its orientation shows.

    The ionic dielectric tensor rebuilt from the modes the plugin reads and
    the plugin's dipole convention (row = field, column = displacement)
    must have VASP's shape: xx / zz = 2.112457 / 2.320942 (OUTCAR, IONIC
    CONTRIBUTION). Read transposed, it would be 2.068 / 2.321.
    """

    def test_ionic_tensor_from_modes_and_charges(self):
        parser = parsed("sio2_quartz_dfpt")
        born = PP._born_charges(parser)  # pylint: disable=protected-access
        self.assertNotAlmostEqual(born[0][0][1], born[0][1][0], places=2)
        modes = PP.read_modes(parser)
        eps = [[0.0] * 3 for _ in range(3)]
        for mode in modes["modes"]:
            if mode["cm1"] < 10:
                continue  # acoustic
            u = [[complex(c).real for c in atom] for atom in mode["vector"]]
            dipole = [
                sum(born[k][a][b] * u[k][b] for k in range(len(u)) for b in range(3))
                for a in range(3)
            ]
            for a in range(3):
                for b in range(3):
                    eps[a][b] += dipole[a] * dipole[b] / mode["cm1"] ** 2
        ion = modes["epsilon_ion"]
        self.assertAlmostEqual(ion[0][0], 2.112457, places=5)
        self.assertAlmostEqual(ion[2][2], 2.320942, places=5)
        self.assertAlmostEqual(
            eps[0][0] / eps[2][2], ion[0][0] / ion[2][2], delta=0.001
        )
        # The IR intensity is |dipole|^2 of that same convention.
        top = max(modes["modes"], key=lambda m: m.get("ir", 0))
        self.assertGreater(top["ir"], 0)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestMDTemperatureWithFixedAtoms(unittest.TestCase):
    def test_temperature_is_oszicars(self):
        # 16 atoms, 4 fixed: 36 free coordinates, as VASP divides by.
        steps = parsed("si_seldyn_md").data["scan_steps"]
        expected = oszicar_column("si_seldyn_md", "T")
        self.assertEqual(len(steps), len(expected))
        for step, temp in zip(steps, expected):
            # OSZICAR prints T to the kelvin.
            self.assertAlmostEqual(step["temperature_k"], temp, delta=0.5)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestDimerAndIrc(unittest.TestCase):
    def test_dimer_is_a_converged_ts_search(self):
        # OUTCAR prints "reached required accuracy" after the 27th step.
        parser = parsed("nh3_dimer")
        self.assertEqual(parser.data["calculation"], "ts-search")
        self.assertEqual(len(parser.data["scan_steps"]), 27)
        self.assertEqual(
            read("nh3_dimer", "OUTCAR").count("reached required accuracy"), 1
        )
        self.assertIs(parser.data["converged"], True)

    def test_irc_is_a_path_that_stopped_at_nsw(self):
        parser = parsed("nh3_irc")
        self.assertEqual(parser.data["calculation"], "irc")
        self.assertEqual(len(parser.data["scan_steps"]), 60)
        self.assertNotIn("reached required accuracy", read("nh3_irc", "OUTCAR"))
        self.assertFalse(parser.data["converged"])
        self.assertAlmostEqual(
            parser.data["final_energy_ev"], oszicar_column("nh3_irc", "F")[-1], places=4
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestKpointsOpt(unittest.TestCase):
    def test_path_set_is_read_beside_the_scf_grid(self):
        data = parsed("si_kpoints_opt").data
        self.assertEqual(len(data["bands"]["kpoints"]), 16)  # 6x6x6, irreducible
        opt = data["bands_kpoints_opt"]
        self.assertEqual(len(opt["kpoints"]), 40)  # 4 lines of 10 (KPOINTS_OPT)
        self.assertIn(
            '<eigenvalues_kpoints_opt comment="kpoints_opt">',
            read("si_kpoints_opt", "vasprun.xml"),
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestHybridBandPath(unittest.TestCase):
    def test_zero_weight_points_are_the_path(self):
        # KPOINTS: 8 weighted mesh points (IBZKPT), then 16 of weight 0.
        data = parsed("si_hse_bands").data
        self.assertEqual(len(data["bands"]["kpoints"]), 24)
        self.assertEqual(data["band_path_indices"], list(range(8, 24)))
        weights = [
            float(line.split()[3])
            for line in read("si_hse_bands", "KPOINTS").splitlines()[3:27]
        ]
        self.assertEqual(
            [i for i, w in enumerate(weights) if w == 0], list(range(8, 24))
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSpinFlipGap(unittest.TestCase):
    def test_triplet_o2(self):
        # vasprun.xml at Gamma: highest occupied -6.7635 (spin 1), lowest
        # empty -4.4900 (spin 2); within each spin the gap is 6.3910 / 6.8151.
        gap = GAP.band_gap(parsed("o2_spinflip").data)
        self.assertAlmostEqual(gap["gap"], -4.4900 + 6.7635, places=6)
        self.assertTrue(gap["spin_flip"])
        self.assertFalse(gap["direct"])
        self.assertEqual(GAP.gap_kind(gap), "spin-flip")
        self.assertAlmostEqual(gap["direct_gap"]["gap"], 6.3910, places=6)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFatBandsPathJump(unittest.TestCase):
    """Line mode L-G-X-U | K-G, 10 points a line: the path jumps from U
    (point 30) to K (point 31); G and X are written twice, at no distance."""

    def test_jump_and_corners(self):
        hub = types.SimpleNamespace(
            parser=parsed("si_fatbands_jump"),
            file_path=path_of("si_fatbands_jump"),
            postproc_windows=[],
        )
        with gui_harness.qt_available():
            dialog = W.FatBandsDialog(hub)
        self.assertEqual(dialog.jumps, {29})
        self.assertEqual(
            dialog.input_labels,
            {0: "L", 9: "Γ", 10: "Γ", 19: "X", 20: "X", 29: "U", 30: "K", 39: "Γ"},
        )
        xs = dialog.table[1][0]
        self.assertEqual(len(xs), 40)
        self.assertAlmostEqual(xs[29], xs[30], places=12)  # no length across the jump
        self.assertAlmostEqual(xs[9], xs[10], places=12)
        self.assertGreater(xs[31], xs[30])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestLongMDGif(unittest.TestCase):
    def test_510_steps_are_sampled(self):
        steps = parsed("si_md_long").data["scan_steps"]
        self.assertEqual(len(steps), 510)
        self.assertEqual(len(oszicar_column("si_md_long", "T")), 510)
        # stride ceil(509 / 499) = 2: steps 0, 2, ..., 508 and the last, 509.
        stride = GIF.gif_stride(len(steps))
        self.assertEqual(stride, 2)
        indices = GIF.gif_frame_indices(len(steps), stride)
        self.assertEqual(len(indices), 256)
        self.assertEqual(indices[-2:], [508, 509])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestMagneticDisplacementRun(unittest.TestCase):
    def test_site_moments_of_the_undisplaced_structure(self):
        # 14 magnetization (x) tables, all alike to OUTCAR's 3 decimals:
        # 2.086 per Fe. This sample cannot tell the tables apart.
        data = parsed("fe_phonon_fd").data
        self.assertEqual(read("fe_phonon_fd", "OUTCAR").count("magnetization (x)"), 14)
        self.assertEqual(
            [round(m["magnetization"], 3) for m in data["site_moments"]], [2.086, 2.086]
        )
        self.assertEqual(data["calculation"], "phonon")


if __name__ == "__main__":
    unittest.main()
