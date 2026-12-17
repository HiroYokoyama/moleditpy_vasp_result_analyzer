"""
tests/test_windows.py

The windows copied from the Quantum ESPRESSO Result Analyzer, fed by
VASPParser: Properties rows, the Bands series, DOS, the cell table, the cell
box and supercell, and energy terms. The synthetic files' numbers are
invented, so the checks are on what the windows make of the data, not on
physics.
"""

import copy
import json
import os
import sys
import types
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_windows_parser")
U = gui_harness.load_isolated("utils")
R = gui_harness.load_isolated("results")
PROPS = gui_harness.load_isolated("property_analysis")
BANDS = gui_harness.load_isolated("bands_analysis")
DOS = gui_harness.load_isolated("dos_analysis")
SCF = gui_harness.load_isolated("scf_analysis")
ENERGY = gui_harness.load_isolated("energy_analysis")
RY = 13.605693122990


def parsed(name):
    parser = P.VASPParser()
    parser.load_from_memory(synthetic.text(name), synthetic.path(name))
    return parser


def _has_numpy():
    try:
        import numpy  # noqa: F401  pylint: disable=import-outside-toplevel,unused-import
    except ImportError:
        return False
    return True


class TestProperties(unittest.TestCase):
    def test_rows(self):
        rows = dict(PROPS.property_rows(parsed("si_scf.xml").data))
        self.assertEqual(rows["VASP version"], "6.4.2")
        self.assertEqual(rows["Calculation"], "scf")
        self.assertEqual(rows["Fermi energy"], "6.2000 eV")
        self.assertTrue(rows["Free energy F (TOTEN)"].startswith(f"{-10.851:.6f} eV ("))

    def test_kpoint_rows(self):
        rows = PROPS.kpoint_rows(parsed("si_scf.xml").data)
        # vasprun.xml's weight 0.25, not the doubled one the DOS uses.
        self.assertEqual(rows[0], [1, "0.0000000", "0.0000000", "0.0000000", "0.2500000"])


class TestBands(unittest.TestCase):
    def test_series_shifted_to_the_fermi_level(self):
        data = parsed("si_scf.xml").data
        ref, name = BANDS.reference_level(data)
        self.assertEqual((ref, name), (6.2, "Fermi energy"))
        series = BANDS.band_series(data["bands"], use_distance=False, shift=ref)
        xs, lines = series["none"]
        self.assertEqual(xs, [1, 2])
        self.assertAlmostEqual(lines[0][0], -5.8 - 6.2)

    def test_spin_channels(self):
        series = BANDS.band_series(parsed("fe_spin_scf.xml").data["bands"])
        self.assertEqual(set(series), {"up", "down"})

    def test_path_lengths(self):
        self.assertEqual(
            BANDS.path_distances([[0, 0, 0], [3, 4, 0], [3, 4, 1]]), [0, 5, 6]
        )


class TestDOS(unittest.TestCase):
    def test_available(self):
        self.assertTrue(R.dos_available(parsed("si_scf.xml").data))
        self.assertTrue(R.dos_available(parsed("fe_spin_scf.xml").data))
        self.assertFalse(R.dos_available(parsed("si_bands.xml").data))

    def test_unavailable_without_finite_eigenvalues(self):
        data = copy.deepcopy(parsed("si_scf.xml").data)
        for per_k in data["bands"]["eigenvalues"].values():
            for values in per_k:
                values[:] = [float("nan")] * len(values)
        self.assertFalse(R.dos_available(data))

    def test_the_weights_count_both_spins(self):
        # 2 k points x 4 occupied bands, weights summing to 2: 8 electrons.
        data = parsed("si_scf.xml").data
        sigma = 0.05
        grid = DOS.energy_grid(data, sigma)
        dos = DOS.gaussian_dos(data, grid, sigma)["none"]
        self.assertAlmostEqual(DOS.integrate(grid, dos, 6.5), 8.0, places=2)

    def test_spin_polarized_channels_each_hold_one_electron_per_band(self):
        data = parsed("fe_spin_scf.xml").data
        grid = DOS.energy_grid(data, 0.05)
        dos = DOS.gaussian_dos(data, grid, 0.05)
        up = DOS.integrate(grid, dos["up"], 6.0)
        down = DOS.integrate(grid, dos["down"], 6.0)
        self.assertAlmostEqual(up, 2.0, places=2)
        self.assertAlmostEqual(down, 1.0, places=2)


class TestCellTable(unittest.TestCase):
    def test_parameters(self):
        p = R.cell_parameters(synthetic.SI_CELL)
        self.assertAlmostEqual(p["alpha"], 60.0)
        self.assertAlmostEqual(p["volume"], 2 * 2.715**3)

    def test_fixed_cell_does_not_change(self):
        self.assertFalse(R.cell_changes(parsed("si_relax.xml").data["scan_steps"]))

    def test_pressure_per_step(self):
        rows = R.cell_rows(parsed("si_relax.xml").data["scan_steps"])
        self.assertEqual([r["pressure"] for r in rows], [-5.0, -5.0])


class TestMD(unittest.TestCase):
    def test_rows(self):
        rows = R.md_rows(parsed("si_md.xml").data["scan_steps"])
        self.assertEqual(len(rows), 3)
        self.assertTrue(R.md_available(parsed("si_md.xml").data["scan_steps"]))
        self.assertAlmostEqual(rows[0]["constant_ev"], -10.75)


class TestScf(unittest.TestCase):
    def test_no_magnetization_per_iteration(self):
        # vasprun.xml has no magnetization per electronic step (OSZICAR has).
        self.assertFalse(SCF.has_magnetization(parsed("fe_spin_scf.xml").data["scf_traces"]))


class TestEnergyTerms(unittest.TestCase):
    def test_rows_in_ry_and_ev_with_the_free_energy_once(self):
        rows = ENERGY.energy_rows(parsed("si_scf.xml").data)
        one = dict((r[0], r) for r in rows)["Ewald energy (TEWEN) [ewald]"]
        self.assertAlmostEqual(float(one[2]), -100.0, places=4)
        free = [r[0] for r in rows if "e_fr_energy" in r[0]]
        self.assertEqual(free, ["Free energy F (TOTEN) [e_fr_energy]"])


@unittest.skipUnless(_has_numpy(), "numpy is not installed")
class TestCellBoxAndSupercell(unittest.TestCase):
    def setUp(self):
        self.plotter = MagicMock()
        self.ctx = types.SimpleNamespace(plotter=self.plotter)
        self.data = parsed("si_scf.xml").data

    def test_box_with_axis_labels(self):
        self.assertTrue(U.draw_cell_box(self.ctx, self.data["lattice"]))
        self.assertEqual(self.plotter.add_lines.call_count, 12)

    def test_two_by_two_by_two(self):
        d = self.data
        cell = U.supercell(d["atoms"], d["coords"], d["lattice"], (2, 2, 2))
        self.assertEqual(len(cell.atoms), 8 * len(d["atoms"]))
        self.assertEqual(cell.atoms[0].element, "Si")

    def test_isolated_molecule_keeps_its_bonds_source(self):
        d = parsed("n2_box.xml").data
        cell = U.supercell(d["atoms"], d["coords"], d["lattice"], (2, 1, 1), isolated=True)
        self.assertEqual(cell.source, "molecule")


class TestCellOnFrames(unittest.TestCase):
    def test_attach(self):
        mol = MagicMock()
        U.attach_cell_to(mol, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        record = json.loads(mol.SetProp.call_args[0][1])
        self.assertEqual(record["lattice"][2], [0, 0, 1])


if __name__ == "__main__":
    unittest.main()
