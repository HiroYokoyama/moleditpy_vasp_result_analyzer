"""
tests/test_extra_analyses.py

The readers for what sits beside vasprun.xml, on real VASP 6.5.1 outputs:
volumetric files, the elastic tensor of OUTCAR and the images of a NEB run.
Expected values come from the files themselves (OUTCAR's NELECT, E-fermi
and tensor, OSZICAR's energies) or, where noted, from pymatgen 2026.5.4 on
the same files.
"""

import importlib
import math
import os
import re
import shutil
import sys
import tempfile
import unittest

import pytest

np = pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded

P = load_standalone_parser("vasp_extra_analyses")
_PKG = P.__name__.rsplit(".", 1)[0]
V = importlib.import_module(_PKG + ".volumetric")
E = importlib.import_module(_PKG + ".elastic")
N = importlib.import_module(_PKG + ".neb")
POS = importlib.import_module(_PKG + ".poscar")
X = importlib.import_module(_PKG + ".extras")


def outcar(case):
    with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
        return f.read()


def nelect(case):
    return float(re.search(r"NELECT =\s*([\d.]+)", outcar(case)).group(1))


def efermi(case):
    return float(re.findall(r"E-fermi :\s*(\S+)", outcar(case))[-1])


def vol(case, name):
    return V.read(os.path.join(expanded(case), name))


class TestPoscar(unittest.TestCase):
    def test_direct_and_names(self):
        s = POS.read(os.path.join(SAMPLES, "si_scf", "POSCAR"))
        self.assertEqual(s["atoms"], ["Si", "Si"])
        self.assertAlmostEqual(s["lattice"][0][1], 2.715, places=6)
        np.testing.assert_allclose(s["coords"][1], [1.3575] * 3, atol=1e-6)

    def test_cartesian_and_selective(self):
        s = POS.read(os.path.join(SAMPLES, "si_seldyn_cart", "POSCAR"))
        self.assertEqual(len(s["atoms"]), len(s["coords"]))

    def test_negative_scale_is_a_volume(self):
        text = "x\n-8.0\n1 0 0\n0 1 0\n0 0 1\nH\n1\nDirect\n0.5 0.5 0.5\n"
        s, used = POS.parse_lines(text.splitlines())
        self.assertAlmostEqual(s["lattice"][0][0], 2.0)
        self.assertEqual(s["coords"], [[1.0, 1.0, 1.0]])
        self.assertEqual(used, 9)

    def test_no_names_and_suffixes(self):
        s, _ = POS.parse_lines(
            "x\n1\n2 0 0\n0 2 0\n0 0 2\n2\nCart\n0 0 0\n1 1 1\n".splitlines()
        )
        self.assertEqual(s["atoms"], ["X", "X"])
        s, _ = POS.parse_lines(
            "x\n1\n2 0 0\n0 2 0\n0 0 2\nFe_pv/abc O\n1 1\nD\n0 0 0\n.5 .5 .5\n".splitlines()
        )
        self.assertEqual(s["atoms"], ["Fe", "O"])

    def test_three_scaling_factors(self):
        # VASP 6: one factor per Cartesian axis (ASE reads it the same way).
        text = "x\n2.0 3.0 4.0\n1 0 0\n0 1 0\n0 0 1\nH\n2\nCart\n0 0 0\n.5 .5 .5\n"
        s, _ = POS.parse_lines(text.splitlines())
        self.assertEqual(s["lattice"], [[2.0, 0, 0], [0, 3.0, 0], [0, 0, 4.0]])
        self.assertEqual(s["coords"][1], [1.0, 1.5, 2.0])
        s, _ = POS.parse_lines(text.replace("Cart", "Direct").splitlines())
        self.assertEqual(s["coords"][1], [1.0, 1.5, 2.0])
        with self.assertRaises(ValueError):
            POS.parse_lines(text.replace("2.0 3.0", "-2.0 3.0").splitlines())

    def test_unreadable(self):
        self.assertIsNone(
            POS.read(os.path.join(SAMPLES, "si_parchg", "CONTCAR"))
        )  # empty
        self.assertIsNone(POS.read(os.path.join(SAMPLES, "missing", "POSCAR")))
        with self.assertRaises(ValueError):
            POS.parse_lines(["x"] * 3)


class TestVolumetricRead(unittest.TestCase):
    def test_charge_integrates_to_nelect(self):
        for case, name in (
            ("si_aeccar", "CHGCAR"),
            ("si_elf", "CHGCAR"),
            ("al111_slab_locpot", "CHGCAR"),
            ("h2o_dimer_ab", "CHGCAR"),
            ("h2o_dimer_a", "CHGCAR"),
        ):
            with self.subTest(case=case):
                v = vol(case, name)
                self.assertEqual(v["kind"], V.CHARGE)
                self.assertAlmostEqual(V.electrons(v), nelect(case), delta=1e-4)

    def test_grids_and_blocks(self):
        self.assertEqual(vol("si_aeccar", "CHGCAR")["grid"], (32, 32, 32))
        self.assertEqual(vol("h2o_dimer_ab", "CHGCAR")["grid"], (96, 80, 80))
        self.assertEqual(vol("al111_slab_locpot", "LOCPOT")["grid"], (24, 24, 168))
        v = vol("si_elf", "ELFCAR")
        self.assertEqual(
            (v["kind"], v["grid"], len(v["blocks"])), (V.ELF, (16, 16, 16), 1)
        )
        self.assertEqual(V.block_names(v), ["total"])
        self.assertIsNone(V.electrons(v))

    def test_elf_is_between_zero_and_one(self):
        for case in ("si_elf", "h2o_elf"):
            data = vol(case, "ELFCAR")["blocks"][0]
            self.assertGreaterEqual(data.min(), -1e-12)  # h2o_elf has -2.8e-16
            self.assertLessEqual(data.max(), 1.0)

    def test_matches_pymatgen(self):
        vasp = pytest.importorskip("pymatgen.io.vasp")
        v = vol("si_aeccar", "CHGCAR")
        ref = vasp.Chgcar.from_file(v["path"]).data["total"]
        np.testing.assert_allclose(v["blocks"][0] * v["volume"], ref, rtol=1e-12)
        e = vol("si_elf", "ELFCAR")
        np.testing.assert_allclose(
            e["blocks"][0], vasp.Elfcar.from_file(e["path"]).data["total"]
        )
        loc = vol("al111_slab_locpot", "LOCPOT")
        ref = vasp.Locpot.from_file(loc["path"]).get_average_along_axis(2)
        np.testing.assert_allclose(V.planar_average(loc, 2)[1], ref, atol=1e-10)

    def test_partial_charge_of_one_band_at_one_k_point(self):
        # One k point of the 6x6x6 grid (weight 1/216), two electrons per band.
        for band in ("0004", "0005"):
            v = vol("si_parchg", f"PARCHG.{band}.ALLK")
            self.assertAlmostEqual(V.electrons(v), 2 / 216, delta=1e-7)

    def test_aeccar_sum(self):
        a0, a2 = vol("si_aeccar", "AECCAR0"), vol("si_aeccar", "AECCAR2")
        total = V.total_charge(a0, a2)
        np.testing.assert_allclose(
            total["blocks"][0], a0["blocks"][0] + a2["blocks"][0]
        )
        # AECCAR2 is the valence density on the fine grid: about NELECT.
        self.assertAlmostEqual(V.electrons(a2), nelect("si_aeccar"), delta=0.2)

    def test_files_beside(self):
        folder = expanded("si_aeccar")
        names = [
            os.path.basename(p)
            for p in V.files_beside(os.path.join(folder, "vasprun.xml"))
        ]
        self.assertEqual(names, ["AECCAR0", "AECCAR2", "CHGCAR"])
        # The committed folder holds them gzipped: those are not offered.
        self.assertEqual(
            V.files_beside(os.path.join(SAMPLES, "si_aeccar", "vasprun.xml")), []
        )
        self.assertEqual(V.files_beside(os.path.join(SAMPLES, "missing", "x")), [])

    def test_kinds(self):
        for name, kind in (
            ("LOCPOT", V.POTENTIAL),
            ("ELFCAR", V.ELF),
            ("CHGCAR", V.CHARGE),
            ("AECCAR0", V.CHARGE),
            ("PARCHG.0004.ALLK", V.CHARGE),
            ("OUTCAR", None),
        ):
            self.assertEqual(V.kind_of(name), kind)

    def test_broken_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            head = "Si\n1\n5 0 0\n0 5 0\n0 0 5\nSi\n1\nDirect\n0 0 0\n\n"
            for text in (head, head + "  2 2 2\n1 2 3\n", head + "  0 2 2\n"):
                path = os.path.join(tmp, "CHGCAR")
                with open(path, "w", encoding="utf-8") as f:
                    f.write(text)
                with self.assertRaises(ValueError):
                    V.read(path)
            with open(path, "w", encoding="utf-8") as f:
                f.write(head + "  1 1 2\n1 NaN\n")
            with self.assertRaises(ValueError):
                V.read(path)

    def test_spin_blocks_and_augmentation(self):
        head = "Fe\n1\n2 0 0\n0 2 0\n0 0 2\nFe\n1\nDirect\n0 0 0\n\n  1 1 2\n"
        text = head + "8 8\naugmentation occupancies 1 2\n 0.1 0.2\n\n  1 1 2\n2 -2\n"
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "CHGCAR")
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            v = V.read(path)
        self.assertEqual(len(v["blocks"]), 2)
        self.assertEqual(V.block_names(v), ["total", "magnetization"])
        self.assertAlmostEqual(V.electrons(v, 0), 8.0)
        self.assertAlmostEqual(V.electrons(v, 1), 0.0)


class TestWorkFunction(unittest.TestCase):
    def test_al111_without_dipole(self):
        v = vol("al111_slab_locpot", "LOCPOT")
        levels = V.vacuum_levels(v)
        self.assertLess(levels["flat"], 0.01)
        self.assertAlmostEqual(levels["upper"], levels["lower"], places=6)
        self.assertAlmostEqual(levels["gap"][2], 15.0, places=3)
        # PBE Al(111): about 4.0 eV; pymatgen's WorkFunctionAnalyzer gives 4.0415.
        work = levels["upper"] - efermi("al111_slab_locpot")
        self.assertAlmostEqual(work, 4.0415, delta=0.005)

    def test_unconverged_dipole_run_has_no_plateau(self):
        # This run stopped at NELM with its SCF oscillating: the potential is
        # not flat in the vacuum, which the window reports.
        levels = V.vacuum_levels(vol("al111_slab_locpot_dipole", "LOCPOT"))
        self.assertGreater(levels["flat"], 0.05)

    def test_no_vacuum_in_a_bulk_cell(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "LOCPOT")
            head = (
                "Si\n1\n3 0 0\n0 3 0\n0 0 3\nSi\n1\nDirect\n0 0 0\n\n  1 1 4\n1 2 3 4\n"
            )
            with open(path, "w", encoding="utf-8") as f:
                f.write(head)
            self.assertIsNone(V.vacuum_levels(V.read(path)))

    def test_planar_average_of_an_oblique_cell_uses_the_height(self):
        v = vol("si_aeccar", "CHGCAR")
        pos, values = V.planar_average(v, 0)
        height = v["volume"] / np.linalg.norm(
            np.cross(v["structure"]["lattice"][1], v["structure"]["lattice"][2])
        )
        self.assertAlmostEqual(pos[1] * len(pos), height)
        # The plane averages times the height give back the electrons per area.
        self.assertAlmostEqual(
            values.mean() * v["volume"], nelect("si_aeccar"), delta=1e-4
        )


class TestChargeDifference(unittest.TestCase):
    def test_dimer_minus_monomers(self):
        ab = vol("h2o_dimer_ab", "CHGCAR")
        diff = V.difference(
            ab, vol("h2o_dimer_a", "CHGCAR"), vol("h2o_dimer_b", "CHGCAR")
        )
        # Nothing is created or lost: the difference integrates to zero...
        self.assertAlmostEqual(V.electrons(diff), 0.0, delta=1e-4)
        # ...but the hydrogen bond moves charge.
        self.assertGreater(diff["blocks"][0].max(), 0.05)
        self.assertLess(diff["blocks"][0].min(), -0.02)

    def test_grids_must_match(self):
        with self.assertRaises(ValueError):
            V.difference(vol("h2o_dimer_ab", "CHGCAR"), vol("si_aeccar", "CHGCAR"))
        a0 = vol("si_aeccar", "AECCAR0")
        small = dict(a0, grid=(1, 1, 1))
        with self.assertRaises(ValueError):
            V.total_charge(small, a0)
        moved = dict(
            a0,
            structure=dict(a0["structure"], lattice=[[9, 0, 0], [0, 9, 0], [0, 0, 9]]),
        )
        with self.assertRaises(ValueError):
            V.difference(a0, moved)


class TestVolumetricWrite(unittest.TestCase):
    def test_vasp_round_trip(self):
        v = vol("si_aeccar", "CHGCAR")
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "CHGCAR")
            with open(path, "w", encoding="utf-8") as f:
                f.write(V.to_vasp_text(v))
            back = V.read(path)
        np.testing.assert_allclose(back["blocks"][0], v["blocks"][0], rtol=1e-10)
        np.testing.assert_allclose(
            back["structure"]["coords"], v["structure"]["coords"], atol=1e-5
        )

    def test_cube_holds_the_same_electrons(self):
        v = vol("si_aeccar", "CHGCAR")
        lines = V.to_cube_text(v).splitlines()
        self.assertEqual(int(lines[2].split()[0]), 2)
        self.assertEqual([int(lines[i].split()[0]) for i in (3, 4, 5)], [32, 32, 32])
        self.assertEqual(lines[6].split()[:2], ["14", "14.000000"])
        values = np.array(" ".join(lines[8:]).split(), dtype=float)
        self.assertEqual(len(values), 32**3)
        voxel_bohr3 = v["volume"] / V.BOHR**3 / 32**3
        self.assertAlmostEqual(
            values.sum() * voxel_bohr3, nelect("si_aeccar"), delta=1e-3
        )

    def test_cube_order_is_z_fastest(self):
        pymatgen = pytest.importorskip("pymatgen.io.common")
        v = vol("al111_slab_locpot", "CHGCAR")
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "x.cube")
            with open(path, "w", encoding="utf-8") as f:
                f.write(V.to_cube_text(v))
            cube = pymatgen.VolumetricData.from_cube(path)
        np.testing.assert_allclose(
            cube.data["total"], v["blocks"][0] * V.BOHR**3, rtol=1e-4, atol=1e-9
        )

    def test_cube_header_is_ascii(self):
        for case, name in (
            ("si_aeccar", "CHGCAR"),
            ("al111_slab_locpot", "LOCPOT"),
            ("si_elf", "ELFCAR"),
        ):
            text = V.to_cube_text(vol(case, name), title="Si \u00c5 run")
            text.split("\n", 2)[1].encode("ascii")
            self.assertTrue(text.split("\n", 1)[0].isascii())
        self.assertIn(
            "e/Bohr^3", V.to_cube_text(vol("si_aeccar", "CHGCAR")).split("\n")[1]
        )

    def test_summary(self):
        rows = dict(V.summary(vol("si_aeccar", "CHGCAR")))
        self.assertEqual(rows["Grid"], "32 x 32 x 32")
        self.assertEqual(rows["Integral"], "8.0000 electrons")
        self.assertNotIn("Integral", dict(V.summary(vol("si_elf", "ELFCAR"))))


SI_TOTAL_KBAR = (1533.7220, 569.3738, 748.6021)  # OUTCAR: C11, C12, C44


class TestElastic(unittest.TestCase):
    def test_si_cubic(self):
        t = E.read_outcar(os.path.join(SAMPLES, "si_elastic", "OUTCAR"))
        self.assertEqual(set(t), {"total", "clamped", "ionic"})
        c = t["total"]
        c11, c12, c44 = (v / 10 for v in SI_TOTAL_KBAR)
        for i in range(3):
            self.assertAlmostEqual(c[i][i], c11)
            self.assertAlmostEqual(c[i + 3][i + 3], c44)
        self.assertAlmostEqual(c[0][1], c12)
        m = E.moduli(c)
        # Cubic: K = (C11 + 2 C12) / 3 for every bound.
        self.assertAlmostEqual(m["K_V"], (c11 + 2 * c12) / 3)
        self.assertAlmostEqual(m["K_R"], (c11 + 2 * c12) / 3)
        # pymatgen ElasticTensor on the same tensor.
        self.assertAlmostEqual(m["G_V"], 64.203, places=3)
        self.assertAlmostEqual(m["G_R"], 61.309, places=3)
        self.assertAlmostEqual(m["E"], 152.466, places=3)
        self.assertAlmostEqual(m["nu"], 0.215, places=3)
        self.assertAlmostEqual(m["A_U"], 0.236, places=3)
        self.assertTrue(m["stable"])

    def test_hexagonal_voigt_order(self):
        # Hexagonal: C66 = (C11 - C12) / 2, which only holds with xy last.
        c = E.read_outcar(os.path.join(SAMPLES, "sic4h_elastic", "OUTCAR"))["total"]
        self.assertAlmostEqual(c[5][5], (c[0][0] - c[0][1]) / 2, delta=0.01)
        self.assertAlmostEqual(c[3][3], c[4][4], delta=0.01)  # C44 = C55 (yz, zx)
        self.assertAlmostEqual(c[3][3], 158.07911)
        m = E.moduli(c)
        self.assertAlmostEqual(m["K_VRH"], 213.112, places=3)  # pymatgen
        self.assertAlmostEqual(m["G_VRH"], 186.228, places=3)

    def test_ionic_only_runs_have_no_total(self):
        self.assertEqual(
            E.read_outcar(os.path.join(SAMPLES, "sic_phonon_gamma", "OUTCAR")), {}
        )
        self.assertEqual(E.read_outcar(os.path.join(SAMPLES, "missing", "OUTCAR")), {})
        text = outcar("sic_phonon_gamma")
        self.assertEqual(list(E.read_outcar_text(text)), ["ionic"])

    def test_unstable_and_singular(self):
        c = [[100 if i == j else 0 for j in range(6)] for i in range(6)]
        c[3][3] = -5
        m = E.moduli(c)
        self.assertFalse(m["stable"])
        self.assertAlmostEqual(m["eigenvalues"][0], -5)
        c[3][3] = 0
        m = E.moduli(c)
        self.assertIsNone(m["K_R"])
        self.assertIsNone(m["E"])

    def test_has_tensor_reads_line_by_line(self):
        self.assertTrue(E.has_tensor(os.path.join(SAMPLES, "si_elastic", "OUTCAR")))
        self.assertFalse(
            E.has_tensor(os.path.join(SAMPLES, "sic_phonon_gamma", "OUTCAR"))
        )
        self.assertFalse(E.has_tensor(os.path.join(SAMPLES, "missing", "OUTCAR")))

    def test_broken_block(self):
        text = " TOTAL ELASTIC MODULI (kBar)\n Direction XX\n XX 1 2 3 4 5 x\n"
        self.assertEqual(E.read_outcar_text(text), {})
        self.assertEqual(len(E.matrix_text([[1.0] * 6] * 6)), 6)


class TestNEB(unittest.TestCase):
    OSZICAR_F = (
        -19.51878,
        -19.518588,
        -19.412151,
        -19.306358,
        -19.41215,
        -19.518588,
        -19.51878,
    )

    def setUp(self):
        self.neb = N.read_neb(os.path.join(SAMPLES, "nh3_neb"))

    def test_energies_from_oszicar(self):
        self.assertEqual(
            [i["folder"] for i in self.neb["images"]], [f"{n:02d}" for n in range(7)]
        )
        for image, f in zip(self.neb["images"], self.OSZICAR_F):
            self.assertAlmostEqual(image["energy_ev"], f)
        self.assertTrue(all(i["converged"] for i in self.neb["images"]))

    def test_barrier(self):
        self.assertAlmostEqual(self.neb["forward_ev"], 0.212422, places=6)
        self.assertAlmostEqual(self.neb["reverse_ev"], 0.212422, places=6)
        self.assertAlmostEqual(self.neb["reaction_ev"], 0.0, places=6)
        self.assertEqual(self.neb["top_image"], "03")

    def test_coordinate_and_forces_as_pymatgen(self):
        # pymatgen NEBAnalysis.from_outcars on the same OUTCARs and CONTCARs.
        coords = [0.0, 0.2049, 0.3885, 0.5775, 0.7665, 0.9501, 1.155]
        forces = [0.0, 0.056701, -0.939891, 9e-06, 0.93989, -0.056697, 0.0]
        for image, x, f in zip(self.neb["images"], coords, forces):
            self.assertAlmostEqual(image["coordinate"], x, places=4)
            self.assertAlmostEqual(image["tangent_force"], f, places=6)

    def test_finding_the_run(self):
        root = os.path.join(SAMPLES, "nh3_neb")
        self.assertEqual(
            N.neb_directory(os.path.join(root, "03", "OUTCAR")), os.path.abspath(root)
        )
        self.assertEqual(N.neb_directory(root), os.path.abspath(root))
        self.assertIsNone(
            N.neb_directory(os.path.join(SAMPLES, "si_scf", "vasprun.xml"))
        )
        self.assertEqual(len(N.image_folders(root)), 7)
        self.assertEqual(N.image_folders(os.path.join(SAMPLES, "missing")), [])

    def test_steps(self):
        steps = N.steps(self.neb)
        self.assertEqual(len(steps), 7)
        self.assertEqual(steps[3]["atoms"], ["N", "H", "H", "H"])

    def test_gaps_and_missing_energies(self):
        with tempfile.TemporaryDirectory() as tmp:
            for n in (0, 1, 3):
                os.mkdir(os.path.join(tmp, f"{n:02d}"))
            self.assertEqual(N.image_folders(tmp), [])
            os.mkdir(os.path.join(tmp, "02"))
            result = N.read_neb(tmp)
            self.assertIsNone(result["forward_ev"])
            self.assertIsNone(N.distance(None, None))

    def test_interrupted_outcar_is_not_read_mid_scf(self):
        # The electronic steps print "free energy    TOTEN" (one space): an OUTCAR
        # cut off during an SCF must give its last ionic step, not that line.
        with tempfile.TemporaryDirectory() as tmp:
            for n in range(3):
                folder = os.path.join(tmp, f"{n:02d}")
                os.mkdir(folder)
                text = "  free  energy   TOTEN  =       -10.00000000 eV\n"
                if n == 1:
                    text += "  free energy    TOTEN  =        58.64712652 eV\n"
                with open(os.path.join(folder, "OUTCAR"), "w", encoding="utf-8") as f:
                    f.write(text)
            result = N.read_neb(tmp)
        self.assertEqual([i["energy_ev"] for i in result["images"]], [-10.0] * 3)

    def test_oszicar_missing_uses_outcar(self):
        with tempfile.TemporaryDirectory() as tmp:
            for n in range(3):
                folder = os.path.join(tmp, f"{n:02d}")
                os.mkdir(folder)
                with open(os.path.join(folder, "OUTCAR"), "w", encoding="utf-8") as f:
                    f.write(f"  free  energy   TOTEN  =       -{10 - n % 2:.8f} eV\n")
            result = N.read_neb(tmp)
        self.assertEqual(
            [i["energy_ev"] for i in result["images"]], [-10.0, -9.0, -10.0]
        )
        self.assertAlmostEqual(result["forward_ev"], 1.0)
        self.assertTrue(math.isclose(result["images"][1]["coordinate"], 0.0))


class TestAvailable(unittest.TestCase):
    def test_a_suffixed_copy_has_its_own_outcar_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "vasprun.xml.relax1")
            shutil.copy(os.path.join(SAMPLES, "si_elastic", "OUTCAR"), tmp)
            # OUTCAR is of the later run vasprun.xml, not of the first relaxation.
            self.assertEqual(X.available(path), [])
            self.assertEqual(
                [kind for kind, _ in X.available(os.path.join(tmp, "vasprun.xml"))],
                ["elastic"],
            )
            own = os.path.join(tmp, "OUTCAR.relax1")
            os.rename(os.path.join(tmp, "OUTCAR"), own)
            self.assertEqual(X.outcar_beside(path), own)

    def test_beside_each_kind(self):
        def kinds(path):
            return [k for k, _t in X.available(path)]

        self.assertEqual(
            kinds(os.path.join(expanded("si_aeccar"), "vasprun.xml")), ["volumetric"]
        )
        self.assertEqual(
            kinds(os.path.join(SAMPLES, "si_elastic", "vasprun.xml")), ["elastic"]
        )
        self.assertEqual(
            kinds(os.path.join(SAMPLES, "nh3_neb", "03", "OUTCAR")), ["neb"]
        )
        self.assertEqual(kinds(os.path.join(SAMPLES, "si_scf", "vasprun.xml")), [])
        self.assertEqual(kinds(""), [])
