"""
tests/test_gui.py

The hub window against the Qt stand-ins of gui_harness, on the synthetic
vasprun.xml files: the cell record, the status line, the buttons, the files
it takes, and the molecule handed to MoleditPy.
"""

import json
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import synthetic
from _parser_loader import load_standalone_parser

G = gui_harness.load_isolated("gui")
U = gui_harness.load_isolated("utils")
P = load_standalone_parser("vasp_gui_parser")

try:
    from rdkit import Chem  # noqa: F401

    HAS_RDKIT = G.Chem is not None
except ImportError:
    HAS_RDKIT = False


def parsed(name):
    """A VASPParser loaded with the synthetic file *name*."""
    parser = P.VASPParser()
    parser.load_from_memory(synthetic.text(name), synthetic.path(name))
    return parser


class _Case(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def dialog(self, name=None):
        parser = parsed(name) if name else P.VASPParser()
        path = synthetic.path(name) if name else ""
        return G.VASPResultAnalyzerDialog(MagicMock(), parser, path, MagicMock())

    def enabled(self, name):
        dlg = self.dialog(name)
        return {
            attr: getattr(dlg, attr).isEnabled()
            for attr in (
                "btn_traj",
                "btn_forces",
                "btn_scf",
                "btn_bands",
                "btn_dos",
                "btn_props",
            )
        }


class TestCellRecord(unittest.TestCase):
    def test_record(self):
        record = json.loads(U.cell_property_json([[1, 0, 0], [0, 2, 0], [0, 0, 3]]))
        self.assertEqual(record["version"], 1)
        self.assertEqual(record["lattice"], [[1, 0, 0], [0, 2, 0], [0, 0, 3]])
        self.assertEqual(record["pbc"], [True, True, True])

    def test_degenerate_or_broken_cells_give_none(self):
        self.assertIsNone(U.cell_property_json([[1, 0, 0], [2, 0, 0], [0, 0, 1]]))
        self.assertIsNone(
            U.cell_property_json([[math.nan, 0, 0], [0, 1, 0], [0, 0, 1]])
        )


class TestStatus(unittest.TestCase):
    def test_status_colours(self):
        self.assertEqual(G.status_kind("Terminated normally"), "ok")
        self.assertEqual(G.status_kind("Terminated (SCF not converged)"), "warn")
        self.assertEqual(G.status_kind("Running or stopped early (1 complete ionic steps)"), "warn")
        self.assertEqual(G.status_kind("Terminated (geometry not converged)"), "warn")
        self.assertEqual(G.status_kind("No file loaded"), "idle")
        self.assertEqual(G.status_kind("Error termination (not a vasprun.xml)"), "error")


class TestWindow(_Case):
    def test_loaded_file(self):
        dlg = self.dialog("si_scf.xml")
        self.assertEqual(dlg.lbl_status.text(), "Status: Terminated normally")
        self.assertIn("#28a745", dlg.lbl_status.styleSheet())
        self.assertEqual(dlg.lbl_version.text(), "VASP Version: 6.4.2")
        self.assertEqual(dlg.lbl_file_path.text(), "si_scf.xml")

    def test_unconverged_scf_is_orange(self):
        dlg = self.dialog("si_scf_unconverged.xml")
        self.assertIn("#fd7e14", dlg.lbl_status.styleSheet())

    def test_empty_window(self):
        dlg = self.dialog()
        self.assertEqual(dlg.lbl_status.text(), "Status: No file loaded")
        self.assertFalse(dlg.btn_scf.isEnabled())

    def test_purple_theme(self):
        self.assertEqual(
            (G.THEME_WINDOW, G.THEME_PANEL, G.THEME_MENU),
            ("#f8f3fb", "#ede2f5", "#e1d0ed"),
        )

    def test_post_processing_button_needs_its_data(self):
        self.assertIn("postproc_dlg", G.VASPResultAnalyzerDialog.SUB_DIALOGS)
        dlg = self.dialog("si_scf.xml")
        # The synthetic run has no projections, dynamical matrix or optics.
        self.assertFalse(dlg.btn_postproc.isEnabled())
        self.assertIn("LORBIT", dlg.btn_postproc.toolTip())

    def test_attach_cell_choice_is_saved(self):
        dlg = self.dialog("si_scf.xml")
        with patch.object(dlg, "load_structure_3d"):
            dlg._toggle_attach_cell(False)
        with open(dlg.settings_file, encoding="utf-8") as f:
            self.assertEqual(json.load(f)["structure_settings"], {"attach_cell": False})

    def test_directory_picker_opens_a_single_file_directly(self):
        dlg = self.dialog()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "vasprun.xml")
            with open(path, "w", encoding="utf-8") as f:
                f.write("x")
            with open(os.path.join(tmp, "OUTCAR"), "w", encoding="utf-8") as f:
                f.write("x")
            with patch.object(dlg, "load_file") as load:
                dlg._open_directory_path(tmp)
            load.assert_called_once_with(path)

    def test_other_xml_is_refused(self):
        dlg = self.dialog()
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "other.xml")
            with open(path, "w", encoding="utf-8") as f:
                f.write("<project/>\n")
            with patch.object(G, "QMessageBox") as box:
                dlg.load_file(path)
        box.warning.assert_called_once()

    def test_outcar_stands_for_its_vasprun(self):
        with tempfile.TemporaryDirectory() as tmp:
            vasprun = os.path.join(tmp, "vasprun.xml")
            outcar = os.path.join(tmp, "OUTCAR")
            for path in (vasprun, outcar):
                with open(path, "w", encoding="utf-8") as f:
                    f.write("x")
            self.assertEqual(G.vasprun_for(outcar), vasprun)
            self.assertEqual(G.vasprun_for(vasprun), vasprun)
            self.assertIsNone(G.vasprun_for(os.path.join(tmp, "INCAR")))

    def test_reload_without_a_file_warns(self):
        dlg = self.dialog()
        with patch.object(G, "QMessageBox") as box:
            dlg.reload_file()
        box.warning.assert_called_once()

    def test_close_deregisters(self):
        dlg = self.dialog("si_scf.xml")
        event = MagicMock()
        dlg.closeEvent(event)
        event.accept.assert_called_once()
        dlg.context.register_window.assert_called_with("analyzer", None)


class TestHubButtons(_Case):
    def test_relax(self):
        self.assertTrue(all(self.enabled("si_relax.xml").values()))

    def test_single_point_has_no_trajectory(self):
        state = self.enabled("si_scf.xml")
        self.assertFalse(state["btn_traj"])
        self.assertTrue(state["btn_dos"])

    def test_bands_run_has_no_dos(self):
        state = self.enabled("si_bands.xml")
        self.assertTrue(state["btn_bands"])
        self.assertFalse(state["btn_dos"])

    def test_md(self):
        self.assertTrue(self.enabled("si_md.xml")["btn_traj"])


@unittest.skipUnless(HAS_RDKIT, "RDKit not installed")
class TestMolecule(_Case):
    def test_bulk_gets_its_cell(self):
        mol = self.dialog("si_scf.xml").build_molecule()
        self.assertEqual(mol.GetNumAtoms(), 2)
        record = json.loads(mol.GetProp("moleditpy_cell"))
        self.assertEqual(len(record["lattice"]), 3)

    def test_cell_can_be_left_off(self):
        dlg = self.dialog("si_scf.xml")
        dlg.attach_cell = False
        self.assertFalse(dlg.build_molecule().HasProp("moleditpy_cell"))

    def test_molecule_in_a_box_gets_its_bond(self):
        mol = self.dialog("n2_box.xml").build_molecule()
        self.assertEqual(mol.GetNumBonds(), 1)

    def test_no_structure_gives_none(self):
        self.assertIsNone(self.dialog().build_molecule())


if __name__ == "__main__":
    unittest.main()
