"""
tests/test_molecule.py

The molecule the hub hands to MoleditPy (build_molecule) on the real VASP
outputs of tests/sample_outputs: its atoms and positions, its bonds and its
moleditpy_cell record, for one cell, a 2x2x2 supercell and a molecule in a
box. Needs RDKit; skipped without it.

The expectations come from the structures VASP wrote (POSCAR / CONTCAR) and
from the geometry of the diamond lattice, not from the code: in a diamond
cell of side a, each atom has four neighbours at a*sqrt(3)/4 (2.35 Angstrom
for a = 5.43) and the next shell is at a/sqrt(2) (3.84 Angstrom), so a bond
table has to pick out exactly the first shell.
"""

import itertools
import json
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

G = gui_harness.load_isolated("gui")
P = load_standalone_parser("vasp_molecule_parser")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

try:
    from rdkit import Chem  # noqa: F401

    HAS_RDKIT = G.Chem is not None
except ImportError:
    HAS_RDKIT = False

#: si_scf/POSCAR: the fcc primitive cell of diamond Si, a = 5.43 Angstrom.
SI_A = 5.43
SI_CELL = [[0.0, SI_A / 2, SI_A / 2], [SI_A / 2, 0.0, SI_A / 2], [SI_A / 2, SI_A / 2, 0.0]]
SI_BOND = SI_A * math.sqrt(3) / 4


def positions(mol):
    conf = mol.GetConformer()
    return [
        (p.x, p.y, p.z)
        for p in (conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms()))
    ]


def bond_lengths(mol):
    xyz = positions(mol)
    return [
        math.dist(xyz[b.GetBeginAtomIdx()], xyz[b.GetEndAtomIdx()])
        for b in mol.GetBonds()
    ]


def pairs_within(mol, cutoff):
    """Atom pairs closer than *cutoff*, by plain distance."""
    xyz = positions(mol)
    return sum(
        1 for i, j in itertools.combinations(range(len(xyz)), 2)
        if math.dist(xyz[i], xyz[j]) < cutoff
    )


@unittest.skipUnless(HAS_RDKIT, "RDKit not installed")
class _Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def hub(self, case):
        path = os.path.join(SAMPLES, case, "vasprun.xml")
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
        return G.VASPResultAnalyzerDialog(MagicMock(), parser, path, MagicMock())

    def assertCell(self, mol, expected):
        record = json.loads(mol.GetProp("moleditpy_cell"))
        self.assertEqual(record["pbc"], [True, True, True])
        for row, want in zip(record["lattice"], expected):
            for value, w in zip(row, want):
                self.assertAlmostEqual(value, w, places=6)


class TestOneCell(_Case):
    def test_atoms_positions_and_cell(self):
        mol = self.hub("si_scf").build_molecule()
        self.assertEqual([a.GetSymbol() for a in mol.GetAtoms()], ["Si", "Si"])
        # POSCAR's direct (0,0,0) and (1/4,1/4,1/4) in the fcc cell.
        expected = [(0.0, 0.0, 0.0), (SI_A / 4,) * 3]
        for got, want in zip(positions(mol), expected):
            for g, w in zip(got, want):
                self.assertAlmostEqual(g, w, places=6)
        self.assertCell(mol, SI_CELL)

    def test_the_two_atoms_are_bonded(self):
        mol = self.hub("si_scf").build_molecule()
        self.assertEqual(mol.GetNumBonds(), 1)
        self.assertAlmostEqual(bond_lengths(mol)[0], SI_BOND, places=4)


class TestSupercell(_Case):
    def molecule(self, whole_box=False, attach=True):
        hub = self.hub("si_scf")
        hub.supercell_box = whole_box
        hub.attach_cell = attach
        return hub.build_molecule(hub._supercell_structure((2, 2, 2)))

    def test_sixteen_atoms_in_the_doubled_cell(self):
        mol = self.molecule()
        self.assertEqual(mol.GetNumAtoms(), 16)
        # The record is the repeated cell, even while the box shows one cell.
        self.assertCell(mol, [[2 * v for v in row] for row in SI_CELL])
        self.assertCell(self.molecule(whole_box=True), [[2 * v for v in row] for row in SI_CELL])

    def test_bonds_are_the_first_shell_only(self):
        mol = self.molecule()
        # Atom B of cell (n1, n2, n3) bonds to A of the same cell and to A of
        # the cells one step along each of a1, a2, a3; in a 2x2x2 block that
        # is 8 + 3 * 4 = 20 bonds.
        self.assertEqual(mol.GetNumBonds(), 20)
        self.assertEqual(pairs_within(mol, (SI_BOND + SI_A / math.sqrt(2)) / 2), 20)
        for length in bond_lengths(mol):
            self.assertAlmostEqual(length, SI_BOND, places=4)
        self.assertLessEqual(
            max(a.GetDegree() for a in mol.GetAtoms()), 4
        )

    def test_cell_can_be_left_off(self):
        self.assertFalse(self.molecule(attach=False).HasProp("moleditpy_cell"))


class TestMoleculeInABox(_Case):
    def test_water_has_two_oh_bonds(self):
        mol = self.hub("h2o_relax").build_molecule()
        self.assertEqual([a.GetSymbol() for a in mol.GetAtoms()], ["O", "H", "H"])
        pairs = sorted(
            sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in mol.GetBonds()
        )
        self.assertEqual(pairs, [[0, 1], [0, 2]])
        for bond in mol.GetBonds():
            self.assertEqual(bond.GetBondTypeAsDouble(), 1.0)
        # CONTCAR: O-H 0.973 Angstrom.
        for length in bond_lengths(mol):
            self.assertAlmostEqual(length, 0.9728, places=3)

    def test_the_box_is_recorded(self):
        mol = self.hub("h2o_relax").build_molecule()
        self.assertCell(mol, [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]])


if __name__ == "__main__":
    unittest.main()
