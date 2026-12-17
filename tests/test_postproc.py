"""
tests/test_postproc.py

postproc.py (the projected DOS, band projections, Gamma-point modes and the
dielectric function in vasprun.xml) on the real VASP 6.5.1 samples, checked
against what VASP printed in the OUTCAR beside each one.
"""

import importlib.util
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import _PKG_DIR, load_standalone_parser

P = load_standalone_parser("vasp_postproc_parser")
_spec = importlib.util.spec_from_file_location(
    f"{P.__package__}.postproc", os.path.join(_PKG_DIR, "postproc.py")
)
PP = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = PP
_spec.loader.exec_module(PP)

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "fe_dos"))
_CACHE = {}


def parsed(case):
    if case not in _CACHE:
        path = os.path.join(SAMPLES, case, "vasprun.xml")
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
        _CACHE[case] = parser
    return _CACHE[case]


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestAvailable(unittest.TestCase):
    def test_what_each_run_holds(self):
        expected = {
            "fe_dos": ["pdos", "fatbands"],
            "si_bands": ["pdos", "fatbands"],
            "si_optics": ["optics"],
            "si_phonon_fd": ["modes"],
            "sic_phonon_gamma": ["modes", "optics"],
            "si_scf": [],
        }
        for case, kinds in expected.items():
            with self.subTest(case=case):
                self.assertEqual([k for k, _t in PP.available(parsed(case))], kinds)

    def test_no_parser_data(self):
        self.assertEqual(PP.available(P.VASPParser()), [])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestProjectedDOS(unittest.TestCase):
    def test_iron_spin_channels_and_groups(self):
        pdos = PP.read_pdos(parsed("fe_dos"))
        self.assertTrue(pdos["spin"])
        self.assertEqual(set(pdos["total"]), {"up", "down"})
        self.assertEqual(list(PP.group_pdos(pdos, "element_l")), ["Fe s", "Fe p", "Fe d"])
        n = len(pdos["energies"])
        for p in pdos["projections"]:
            self.assertEqual(len(p["up"]), n)
        # The projections miss what lies outside the PAW spheres.
        for c in ("up", "down"):
            self.assertLessEqual(sum(pdos["sum"][c]), sum(pdos["total"][c]))

    def test_noncollinear_uses_the_density_only(self):
        pdos = PP.read_pdos(parsed("au_soc_scf"))
        self.assertFalse(pdos["spin"])
        self.assertEqual(set(pdos["total"]), {"none"})

    def test_run_without_projections(self):
        with self.assertRaises(ValueError):
            PP.read_pdos(parsed("si_scf"))


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestProjections(unittest.TestCase):
    def test_charges_match_outcar(self):
        # OUTCAR "total charge": ion 1  s 0.486  p 0.546  d 6.235  tot 7.267
        proj = PP.read_projections(parsed("fe_dos"))
        ((atom, element, total, charges),) = proj["charges"]
        self.assertEqual((atom, element), (1, "Fe"))
        self.assertAlmostEqual(total, 7.267, delta=0.002)
        for l, value in (("s", 0.486), ("p", 0.546), ("d", 6.235)):
            self.assertAlmostEqual(charges[l], value, delta=0.002)
        # Spin up, then spin down.
        self.assertTrue(proj["spin"])
        self.assertEqual(len(proj["kpoints"]), 2 * len(parsed("fe_dos").data["kpoint_list"]))

    def test_silicon_charges_match_outcar(self):
        # OUTCAR: each Si  s 0.752  p 0.946  tot 1.697
        proj = PP.read_projections(parsed("si_dos"))
        for _atom, _el, total, charges in proj["charges"]:
            self.assertAlmostEqual(total, 1.697, delta=0.002)
            self.assertAlmostEqual(charges["s"], 0.752, delta=0.002)

    def test_band_path_weights(self):
        proj = PP.read_projections(parsed("si_bands"))
        self.assertEqual(len(proj["kpoints"]), 80)
        weights = PP.fat_weights(proj, "element_l")
        self.assertEqual(set(weights), {"Si s", "Si p", "Si d"})
        # The lowest band at Gamma is the s band.
        gamma = 19
        self.assertGreater(weights["Si s"][gamma][0], weights["Si p"][gamma][0])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestModes(unittest.TestCase):
    def test_finite_differences_match_outcar(self):
        # OUTCAR: three modes at 515.13 cm-1 and three acoustic ones at ~0.
        data = PP.read_modes(parsed("si_phonon_fd"))
        cm1 = [m["cm1"] for m in data["modes"]]
        self.assertEqual(len(cm1), 6)
        for value in cm1[:3]:
            self.assertLess(abs(value), 0.1)
        for value in cm1[3:]:
            self.assertAlmostEqual(value, 515.13, delta=0.02)
        self.assertEqual([m["index"] for m in data["modes"]], [1, 2, 3, 4, 5, 6])
        self.assertNotIn("ir", data["modes"][0])

    def test_dfpt_with_born_charges(self):
        # OUTCAR: 786.545737 cm-1 (x3); ε∞ 7.550717; ionic 3.423573
        data = PP.read_modes(parsed("sic_phonon_gamma"))
        top = data["modes"][-1]
        self.assertAlmostEqual(top["cm1"], 786.5457, places=2)
        self.assertAlmostEqual(top["thz"], 23.580048, places=4)
        self.assertAlmostEqual(data["epsilon"][0][0], 7.550717, places=5)
        self.assertAlmostEqual(data["epsilon_ion"][0][0], 3.423573, places=5)
        # Z* = 2.739: I = Z*^2 (m_Si + m_C) / (m_Si m_C) for the TO mode.
        masses = data["structure"]["masses"]
        expected = 2.73931**2 * (masses[0] + masses[1]) / (masses[0] * masses[1])
        self.assertAlmostEqual(top["ir"], expected, places=3)
        self.assertLess(data["modes"][0]["ir"], 1e-6)  # acoustic

    def test_displacements_are_mass_weighted(self):
        data = PP.read_modes(parsed("sic_phonon_gamma"))
        masses = data["structure"]["masses"]
        top = data["modes"][-1]
        # Optical mode: the momenta cancel, m_Si u_Si = -m_C u_C.
        u_si = [c.real for c in top["vector"][0]]
        u_c = [c.real for c in top["vector"][1]]
        for a, b in zip(u_si, u_c):
            # vasprun.xml's eigenvectors carry about four digits.
            self.assertAlmostEqual(masses[0] * a, -masses[1] * b, delta=1e-3)

    def test_mode_frame_moves_the_atoms(self):
        data = PP.read_modes(parsed("si_phonon_fd"))
        structure = data["structure"]
        mode = data["modes"][-1]
        elements, coords, lattice = PP.mode_frame(
            structure, mode, data["q"], 0.0, 0.5, (2, 1, 1)
        )
        self.assertEqual(elements, ["Si"] * 4)
        self.assertEqual(len(lattice), 3)
        moved = math.dist(coords[0], structure["atoms"][0][1])
        self.assertAlmostEqual(moved, 0.5, places=6)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestOptics(unittest.TestCase):
    def test_loptics_matches_outcar(self):
        # OUTCAR, REAL density-density at 0 eV: 16.838705 for x, y, z.
        variants = PP.read_optics(parsed("si_optics"))
        self.assertEqual(list(variants), ["density-density", "current-current"])
        dd = variants["density-density"]
        self.assertEqual(set(dd), {"epsr", "epsi", "eels"})
        for axis in "xyz":
            # vasprun.xml prints four decimals.
            self.assertAlmostEqual(dd["epsr"]["components"][axis][0], 16.838705, places=4)
        self.assertEqual(dd["epsr"]["energies"][0], 0.0)

    def test_eels_is_im_of_minus_inverse(self):
        dd = PP.read_optics(parsed("si_optics"))["density-density"]
        i = 500
        e1 = dd["epsr"]["components"]["x"][i]
        e2 = dd["epsi"]["components"]["x"][i]
        self.assertAlmostEqual(dd["eels"]["components"]["x"][i], e2 / (e1 * e1 + e2 * e2))

    def test_ionic_function_of_dfpt(self):
        # IBRION 8 + LEPSILON: the block is the ionic function, not an electronic one.
        variants = PP.read_optics(parsed("sic_phonon_gamma"))
        self.assertEqual(list(variants), [PP.IONIC_NAME, PP.TOTAL_NAME])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSiteMoments(unittest.TestCase):
    def test_collinear_and_noncollinear(self):
        # OUTCAR's last tables: Fe 2.058 (collinear), (0, 0, 2.025) noncollinear.
        (site,) = parsed("fe_scf").data["site_moments"]
        self.assertAlmostEqual(site["magnetization"], 2.058)
        self.assertAlmostEqual(site["charge"], 7.269)
        (site,) = parsed("fe_noncolin_scf").data["site_moments"]
        self.assertAlmostEqual(site["vector"][2], 2.025)
        self.assertEqual(parsed("si_scf").data["site_moments"], [])


if __name__ == "__main__":
    unittest.main()
