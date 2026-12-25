"""
tests/test_structure_analyses.py

The RDF / MSD of an MD run, the effective masses at the band edges and the
space group, on the real VASP 6.5.1 outputs and on hand-made cases with a
known answer.
"""

import importlib
import math
import os
import sys
import unittest
from unittest import mock

import pytest

np = pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_structure_analyses")
_PKG = P.__name__.rsplit(".", 1)[0]
MD = importlib.import_module(_PKG + ".md_structure")
EM = importlib.import_module(_PKG + ".effective_mass")
SYM = importlib.import_module(_PKG + ".symmetry")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
_CACHE = {}


def parsed(case):
    if case not in _CACHE:
        path = os.path.join(SAMPLES, case, "vasprun.xml")
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
        _CACHE[case] = parser.data
    return _CACHE[case]


def _steps(frames, dt=0.001):
    """MD steps from [(atoms, cart coords, lattice)]."""
    return [
        {"atoms": a, "coords": c, "lattice": l, "time_ps": i * dt}
        for i, (a, c, l) in enumerate(frames)
    ]


class TestRdf(unittest.TestCase):
    def test_simple_cubic_shells(self):
        # One atom in a 3 A cube: 6 neighbours at 3, 12 at 3*sqrt(2), 8 at 3*sqrt(3).
        cell = [[3.0, 0, 0], [0, 3.0, 0], [0, 0, 3.0]]
        steps = _steps([(["Ar"], [[0.1, 0.2, 0.3]], cell)] * 3)
        r = MD.rdf(steps, r_max=5.3, dr=0.01)
        n = r["n"]

        def at(x):
            return n[np.searchsorted(r["r"], x)]

        self.assertEqual(at(2.9), 0)
        self.assertEqual(at(3.1), 6)
        self.assertEqual(at(4.3), 18)
        self.assertEqual(at(5.3 - 0.01), 26)
        self.assertEqual(r["frames"], 3)

    def test_ideal_gas_density_normalisation(self):
        # Random points: g(r) tends to 1 (to sampling noise) at every r.
        rng = np.random.default_rng(1)
        cell = np.eye(3) * 10.0
        frames = [(["X"] * 200, rng.random((200, 3)) * 10.0, cell) for _ in range(5)]
        r = MD.rdf(_steps(frames), r_max=4.0, dr=0.5)
        self.assertTrue(np.all(np.abs(r["g"][2:] - 1.0) < 0.1), r["g"])

    def test_species_pair(self):
        # NaCl rock salt (conventional, a = 5.64): Na-Cl first shell 6 at a/2, Na-Na 12 at a/sqrt(2).
        a = 5.64
        na = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
        cl = [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5], [0.5, 0.5, 0.5]]
        coords = [[x * a for x in p] for p in na + cl]
        cell = [[a, 0, 0], [0, a, 0], [0, 0, a]]
        steps = _steps([(["Na"] * 4 + ["Cl"] * 4, coords, cell)] * 3)
        nacl = MD.rdf(steps, "Na", "Cl", r_max=4.5, dr=0.01)
        nana = MD.rdf(steps, "Na", "Na", r_max=4.5, dr=0.01)
        self.assertAlmostEqual(nacl["n"][np.searchsorted(nacl["r"], 3.0)], 6)
        self.assertAlmostEqual(nana["n"][np.searchsorted(nana["r"], 3.0)], 0)
        self.assertAlmostEqual(nana["n"][np.searchsorted(nana["r"], 4.2)], 12)

    def test_real_md_starts_tetrahedral(self):
        # si_md stays crystalline: four neighbours at 2.35 A.
        r = MD.rdf(parsed("si_md")["scan_steps"], r_max=3.0)
        first = r["r"][np.argmax(r["g"])]
        self.assertAlmostEqual(first, 2.35, delta=0.05)
        self.assertAlmostEqual(r["n"][np.searchsorted(r["r"], 2.8)], 4.0, places=6)

    def test_matches_ase(self):
        ase = pytest.importorskip("ase")
        from ase.geometry.rdf import get_rdf

        steps = parsed("si_md_long")["scan_steps"]
        frames = MD.md_frames(steps)
        ref = np.mean(
            [
                get_rdf(ase.Atoms("Si8", positions=c, cell=l, pbc=True), 2.7, 135)[0]
                for _a, c, l, _t in frames
            ],
            axis=0,
        )
        ours = MD.rdf(steps, r_max=2.7, dr=0.02, max_frames=None)["g"]
        np.testing.assert_allclose(ours, ref, atol=1e-10)

    def test_nothing_to_average(self):
        self.assertIsNone(MD.rdf([]))
        cell = np.eye(3) * 3
        steps = _steps([(["Ar"], [[0, 0, 0]], cell)] * 3)
        self.assertIsNone(MD.rdf(steps, "Kr", "Ar"))
        self.assertIsNone(MD.rdf(steps, skip=5))

    def test_long_runs_average_evenly_spread_steps(self):
        steps = parsed("si_md_long")["scan_steps"]
        n = len(MD.md_frames(steps))
        self.assertGreater(n, 10)
        r = MD.rdf(steps, max_frames=10)
        self.assertEqual(r["frames"], 10)
        self.assertEqual(MD.rdf(steps, max_frames=None)["frames"], n)

    def test_triclinic_and_unfolded_positions_match_ase(self):
        ase = pytest.importorskip("ase")
        from ase.neighborlist import neighbor_list

        cell = np.array([[5.0, 0, 0], [2.5, 4.33, 0], [1.0, 1.2, 6.0]])
        rng = np.random.default_rng(1)
        frames = []
        for _ in range(3):
            frac = rng.random((9, 3)) + rng.integers(-2, 3, (9, 3))  # not folded
            frames.append((["Si"] * 9, frac @ cell, cell))
        r = MD.rdf(_steps(frames), r_max=8.0, dr=0.1)
        counts = np.zeros(80)
        for _a, c, l in frames:
            atoms = ase.Atoms("Si9", positions=c, cell=l, pbc=True)
            counts += np.histogram(
                neighbor_list("d", atoms, 8.0), bins=np.arange(81) * 0.1
            )[0]
        np.testing.assert_allclose(r["n"], np.cumsum(counts / (3 * 9)), atol=1e-12)

    def test_max_radius_is_half_the_thinnest_cell(self):
        self.assertAlmostEqual(MD.max_rdf_radius(np.diag([4.0, 6.0, 8.0])), 2.0)


class TestMsd(unittest.TestCase):
    def test_equals_the_direct_sum(self):
        rng = np.random.default_rng(0)
        pos = np.cumsum(rng.normal(size=(60, 4, 3)), axis=0) + 50.0
        direct = np.zeros((60, 4))
        for lag in range(1, 60):
            d = pos[lag:] - pos[:-lag]
            direct[lag] = (d * d).sum(-1).mean(0)
        np.testing.assert_allclose(MD._msd_per_atom(pos), direct, atol=1e-9)

    def test_crossing_the_cell_face_is_unwrapped(self):
        # An atom walking +0.4 A per step in a 1 A cell: VASP folds it back each time.
        cell = np.eye(3)
        frames = []
        for i in range(6):
            x = (0.05 + 0.4 * i) % 1.0
            frames.append((["H"], [[x, 0.5, 0.5]], cell))
        m = MD.msd(_steps(frames))
        np.testing.assert_allclose(m["msd"]["All"], [(0.4 * k) ** 2 for k in range(6)])

    def test_time_origin_average_and_species(self):
        cell = np.eye(3) * 10
        frames = []
        for i in range(4):
            frames.append((["H", "O"], [[1 + i * 0.1, 1, 1], [5, 5, 5]], cell))
        m = MD.msd(_steps(frames, dt=0.002))
        np.testing.assert_allclose(m["t"], [0, 0.002, 0.004, 0.006])
        np.testing.assert_allclose(m["msd"]["H"], [0, 0.01, 0.04, 0.09])
        np.testing.assert_allclose(m["msd"]["O"], [0, 0, 0, 0])
        np.testing.assert_allclose(m["msd"]["All"], [0, 0.005, 0.02, 0.045])

    def test_diffusion_coefficient_of_a_line(self):
        t = np.linspace(0, 10, 101)
        d, slope, window, intercept = MD.diffusion_coefficient(t, 6 * 0.5 * t + 0.2)
        self.assertAlmostEqual(intercept, 0.2)
        self.assertAlmostEqual(slope, 3.0)
        self.assertAlmostEqual(d, 0.5e-4)
        self.assertEqual(window, (2.0, 5.0))
        self.assertIsNone(MD.diffusion_coefficient([0, 1], [0, 1]))

    def test_real_md_melts(self):
        # The eight-atom cell at 600 K (temperatures up to ~900 K) loses its
        # tetrahedral order: atoms diffuse; no drift of the centre of mass.
        steps = parsed("si_md_long")["scan_steps"]
        pos = MD.unwrapped(MD.md_frames(steps))
        com = pos.mean(axis=1)
        self.assertLess(np.linalg.norm(com[-1] - com[0]), 1e-6)
        m = MD.msd(steps)
        self.assertGreater(m["msd"]["All"][-1], 1.0)
        self.assertAlmostEqual(m["t"][-1], 509 * 0.002, places=6)
        # The crystalline short run moves only by vibration.
        short = MD.msd(parsed("si_md")["scan_steps"])
        self.assertLess(short["msd"]["All"][-1], 0.2)

    def test_available(self):
        self.assertTrue(MD.structure_available(parsed("si_md")["scan_steps"]))
        self.assertFalse(MD.structure_available(parsed("si_relax")["scan_steps"]))
        with mock.patch.object(MD, "np", None):
            self.assertFalse(MD.structure_available(parsed("si_md")["scan_steps"]))


def _parabola_path(mass, n=21, kmax=0.3):
    """A 1D path through k = 0 with E = hbar^2 k^2 / 2m (k in 1/Angstrom)."""
    ks = np.linspace(-kmax, kmax, n)
    return [[k, 0, 0] for k in ks], list(EM.HBAR2_OVER_ME * ks**2 / (2 * mass))


HBAR2 = 7.6199682  # eV Angstrom^2, hbar^2 / m_e


class TestEffectiveMass(unittest.TestCase):
    def test_exact_parabola_both_sides(self):
        kpts, energies = _parabola_path(0.42)
        out = EM.edge_masses(kpts, energies, 10, scale=1.0)
        self.assertEqual([o["direction"] for o in out], [-1, 1])
        for o in out:
            self.assertAlmostEqual(o["mass"], 0.42, places=9)
            self.assertTrue(o["reliable"])

    def test_hole_mass_is_positive(self):
        kpts, energies = _parabola_path(0.3)
        out = EM.edge_masses(kpts, [-e for e in energies], 10, 1.0, hole=True)
        self.assertAlmostEqual(out[0]["mass"], 0.3, places=9)

    def test_repeated_point_and_jump(self):
        kpts, energies = _parabola_path(1.0)
        # The segment ends at the edge and the next starts there again.
        kpts = kpts[:11] + [kpts[10]] + kpts[11:]
        energies = energies[:11] + [energies[10]] + energies[11:]
        out = EM.edge_masses(kpts, energies, 10, 1.0)
        self.assertEqual(len(out), 2)
        self.assertAlmostEqual(out[1]["mass"], 1.0, places=9)
        # A jump right after the edge: nothing on that side.
        out = EM.edge_masses(kpts, energies, 10, 1.0, jumps=(10,))
        self.assertEqual([o["direction"] for o in out], [-1])

    def test_edge_not_at_the_extremum_is_flagged(self):
        kpts, energies = _parabola_path(0.5)
        out = EM.edge_masses(kpts, energies, 12, 1.0)  # off the minimum
        slope_side = next(o for o in out if o["direction"] == -1)
        self.assertAlmostEqual(slope_side["mass"], 0.5, places=9)

    def test_negative_curvature_on_a_minimum_is_unreliable(self):
        kpts = [[0.1 * i, 0, 0] for i in range(5)]
        energies = [0.0, 0.05, 0.0, -0.1, -0.3]
        out = EM.edge_masses(kpts, energies, 1, 1.0)
        right = next(o for o in out if o["direction"] == 1)
        self.assertLess(right["mass"], 0)
        self.assertFalse(right["reliable"])

    def test_si_conduction_band_longitudinal_mass(self):
        # Si's CBM sits near 0.85 Gamma-X; the mass along Gamma-X is the
        # longitudinal one, ~0.92 m_e (PBE gives about the same).
        data = parsed("si_bands")
        m = EM.masses(data, data["bands"])
        cbm = {o["direction"]: o for o in m["cbm"]}
        for o in cbm.values():
            self.assertTrue(o["reliable"])
            self.assertAlmostEqual(o["mass"], 0.95, delta=0.1)
        vbm = m["vbm"]
        self.assertEqual(len(vbm), 2)
        self.assertTrue(all(0.1 < o["mass"] < 1.5 for o in vbm))
        self.assertEqual(m["gap"]["vbm"]["k_index"], 19)  # Gamma

    def test_coarse_hybrid_path_is_flagged(self):
        data = parsed("si_hse_bands")
        idx = data["band_path_indices"]
        b = data["bands"]
        view = {
            "kpoints": [b["kpoints"][i] for i in idx],
            "eigenvalues": {
                c: [v[i] for i in idx] for c, v in b["eigenvalues"].items()
            },
        }
        m = EM.masses(data, view)
        self.assertTrue(m["cbm"])
        self.assertFalse(any(o["reliable"] for o in m["vbm"] + m["cbm"]))

    def test_metal_and_missing_data(self):
        data = parsed("au_soc_bands")
        self.assertIsNone(EM.masses(data, data["bands"]))
        si = parsed("si_bands")
        self.assertIsNone(EM.masses(dict(si, alat_bohr=None), si["bands"]))
        short = {
            "kpoints": si["bands"]["kpoints"][:2],
            "eigenvalues": {c: v[:2] for c, v in si["bands"]["eigenvalues"].items()},
        }
        self.assertIsNone(EM.masses(si, short))

    def test_degenerate_edge_follows_the_outer_band(self):
        # Heavy (0.6) and light (0.2) holes touch at Gamma: whichever band the
        # gap search names, the upper one (heavy hole) is followed.
        alat = 5.0
        scale = 2 * math.pi / alat
        kpoints = [[(i - 5) * 0.01, 0, 0] for i in range(11)]
        rows = []
        for kx, _y, _z in kpoints:
            light, heavy = (-HBAR2 * (kx * scale) ** 2 / (2 * m) for m in (0.2, 0.6))
            rows.append([-10.0, min(light, heavy), max(light, heavy), 3.0])
        rows = [
            r[:3] + [3.0 + HBAR2 * (k[0] * scale) ** 2 / 2]
            for r, k in zip(rows, kpoints)
        ]
        base = {
            "bands": {"kpoints": kpoints, "eigenvalues": {"none": rows}},
            "alat_bohr": alat / 0.529177210903,
            "nelect": 6,
            "noncollinear": False,
            "parameters": {"ISPIN": 1},
        }
        d = dict(base, fermi_energy_ev=1.0)
        m = EM.masses(d, d["bands"])
        self.assertEqual(m["degenerate"], {"vbm": 2, "cbm": 1})
        for o in m["vbm"]:
            self.assertAlmostEqual(o["mass"], 0.6, places=6)
        for o in m["cbm"]:
            self.assertAlmostEqual(o["mass"], 1.0, places=6)
        # Whichever touching band the gap search names, the same one is followed.
        self.assertEqual(EM._edge_band(rows, 5, 1, hole=True), (2, 2))
        self.assertEqual(EM._edge_band(rows, 5, 2, hole=True), (2, 2))
        self.assertEqual(EM._edge_band(rows, 5, 3, hole=False), (3, 1))

    def test_fit_needs_three_points(self):
        self.assertIsNone(EM._fit([(0, 0), (1, 1)]))
        self.assertIsNone(EM._fit([(0, 0), (0, 0), (0, 0)]))


class TestSpaceGroup(unittest.TestCase):
    EXPECTED = {  # noqa: RUF012
        "si_scf": ("Fd-3m", 227, "cubic"),
        "au_soc_scf": ("Fm-3m", 225, "cubic"),
        "fe_scf": ("Im-3m", 229, "cubic"),
        "sic_phonon_gamma": ("F-43m", 216, "cubic"),
        "sio2_quartz_dfpt": ("P3_221", 154, "trigonal"),
        "si_relax_unconverged": ("Imma", 74, "orthorhombic"),
        "si_seldyn_cart": ("C2/m", 12, "monoclinic"),
        "h2o_relax": ("Pmm2", 25, "orthorhombic"),
        "si_md_long": ("P1", 1, "triclinic"),
        # The displacement run shows the undisplaced structure.
        "fe_phonon_fd": ("Im-3m", 229, "cubic"),
    }

    def test_real_structures(self):
        pytest.importorskip("spglib")
        for case, (symbol, number, system) in self.EXPECTED.items():
            d = parsed(case)
            sg = SYM.space_group(d["atoms"], d["coords"], d["lattice"])
            self.assertEqual(
                (sg["symbol"], sg["number"], sg["crystal_system"]),
                (symbol, number, system),
                case,
            )

    def test_without_spglib(self):
        with mock.patch.object(SYM, "_spglib", return_value=None):
            self.assertFalse(SYM.available())
            d = parsed("si_scf")
            self.assertIsNone(SYM.space_group(d["atoms"], d["coords"], d["lattice"]))

    def test_old_and_failing_spglib(self):
        d = parsed("si_scf")
        old = mock.MagicMock()  # spglib < 2.5: a dict
        old.get_symmetry_dataset.return_value = {
            "number": 227,
            "international": "Fd-3m",
        }
        with mock.patch.object(SYM, "_spglib", return_value=old):
            sg = SYM.space_group(d["atoms"], d["coords"], d["lattice"])
        self.assertEqual((sg["symbol"], sg["number"]), ("Fd-3m", 227))

        class SpglibError(Exception):
            pass

        new = mock.MagicMock()  # spglib 3: raises
        new.get_symmetry_dataset.side_effect = SpglibError("no symmetry")
        with mock.patch.object(SYM, "_spglib", return_value=new):
            self.assertIsNone(SYM.space_group(d["atoms"], d["coords"], d["lattice"]))

    def test_bad_input(self):
        self.assertIsNone(SYM.space_group([], [], []))
        if SYM.available():
            self.assertIsNone(
                SYM.space_group(["Si"], [[0, 0, 0]], [[0, 0, 0], [0, 0, 0], [0, 0, 0]])
            )

    def test_crystal_systems(self):
        self.assertEqual(
            [SYM.crystal_system(n) for n in (1, 3, 16, 75, 143, 168, 195, 230, 231)],
            [
                "triclinic",
                "monoclinic",
                "orthorhombic",
                "tetragonal",
                "trigonal",
                "hexagonal",
                "cubic",
                "cubic",
                "",
            ],
        )
        self.assertTrue(math.isfinite(SYM.SYMPREC))


class TestForceFieldTrajectory(unittest.TestCase):
    """The same ML force-field run with every step written, and with every fifth."""

    def test_rdf_and_msd_agree_at_the_common_steps(self):
        common = parsed("si_mlff_run")["scan_steps"][4::5]
        fifth = parsed("si_mlff_run_outblock5")["scan_steps"]
        self.assertAlmostEqual(MD.msd(fifth)["t"][1], 0.01)  # 5 steps of 2 fs
        np.testing.assert_allclose(MD.msd(common)["msd"]["All"], MD.msd(fifth)["msd"]["All"])
        np.testing.assert_allclose(MD.rdf(common)["g"], MD.rdf(fifth)["g"])
        self.assertGreater(MD.msd(fifth)["msd"]["All"][-1], 0)

class TestMassAtAPathCorner(unittest.TestCase):
    """Silicon's conduction valley (m_l = 0.98, m_t = 0.19) along G-X-W."""

    UNIT = 2 * math.pi / 5.43

    def _masses(self, n):
        def segment(a, b):
            return [
                [p + (q - p) * i / (n - 1) for p, q in zip(a, b)] for i in range(n)
            ]

        def energy(k):
            across = (k[1] ** 2 + k[2] ** 2) / 0.19
            along = (k[0] - 0.85) ** 2 / 0.98
            return EM.HBAR2_OVER_ME / 2 * self.UNIT**2 * (along + across)

        path = segment((0, 0, 0), (1, 0, 0)) + segment((1, 0, 0), (1, 0.5, 0))
        band = [energy(k) for k in path]
        edge = min(range(len(band)), key=band.__getitem__)
        found = EM.edge_masses(path, band, edge, self.UNIT)
        return {m["direction"]: m["mass"] for m in found}

    def test_no_value_across_the_corner(self):
        masses = self._masses(10)  # one point between the edge and X
        self.assertEqual(list(masses), [-1])
        self.assertAlmostEqual(masses[-1], 0.98, places=6)

    def test_both_sides_when_the_points_are_on_one_line(self):
        masses = self._masses(15)  # the second point is X itself
        self.assertAlmostEqual(masses[-1], 0.98, places=6)
        self.assertAlmostEqual(masses[1], 0.98, places=6)

