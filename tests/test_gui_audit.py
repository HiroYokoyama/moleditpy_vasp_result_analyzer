"""
tests/test_gui_audit.py

Regression tests for the hub and the Optimization / MD window found in the
audit: GIF export, restoring on File > New, the supercell's cell record, the
structure settings, drawing failures and the finite-difference phonon title.
"""

import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

T = gui_harness.load_isolated("traj_analysis")
G = gui_harness.load_isolated("gui")
S = gui_harness.load_isolated("settings")
U = gui_harness.load_isolated("utils")
X = gui_harness.load_isolated("structure_export")
P = load_standalone_parser("vasp_gui_audit_parser")

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


def sample_parser(name):
    """A VASPParser loaded with tests/sample_outputs/<name>/vasprun.xml."""
    path = os.path.join(SAMPLES, name, "vasprun.xml")
    parser = P.VASPParser()
    with open(path, encoding="utf-8") as f:
        parser.load_from_memory(f.read(), path)
    return parser


def _figure():
    """A stand-in Figure whose axes.plot() returns the 1-tuple matplotlib returns."""
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return fig


class _TrajCase(unittest.TestCase):
    def setUp(self):
        patcher = patch.object(T, "Figure", return_value=_figure())
        patcher.start()
        self.addCleanup(patcher.stop)
        self.steps = sample_parser("si_md").data["scan_steps"]
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)


class TestSaveGif(_TrajCase):
    def _save(self, dlg, path):
        settings = MagicMock()
        settings.return_value.exec.return_value = settings.DialogCode.Accepted
        with patch.object(T, "QDialog", settings), patch.object(
            T.QFileDialog, "getSaveFileName", return_value=(path, "")
        ), patch.object(T, "QMessageBox") as box, patch.object(
            T, "HAS_PIL", True
        ), patch.object(T, "Image") as image, patch.object(
            T, "encode_frames_to_gif"
        ) as encode:
            image.fromarray.side_effect = lambda array: ("frame", array)
            dlg.save_gif()
        return box, encode

    def test_gif_uses_the_3d_managers_plotter(self):
        # MoleditPy 5 keeps the plotter on view_3d_manager, not on the window.
        plotter = MagicMock()
        plotter.screenshot.side_effect = lambda **kw: object()
        mw = types.SimpleNamespace(view_3d_manager=types.SimpleNamespace(plotter=plotter))
        context = types.SimpleNamespace(plotter=None, draw_molecule_3d=MagicMock())
        dlg = T.TrajectoryResultDialog(mw, self.steps, context=context)
        box, encode = self._save(dlg, "/tmp/never_written.gif")
        box.critical.assert_not_called()
        box.warning.assert_not_called()
        encode.assert_called_once()
        path = encode.call_args[0][1]
        frames = encode.call_args[0][0]
        self.assertEqual(path, "/tmp/never_written.gif")
        self.assertEqual(len(frames), len(dlg.steps))
        self.assertEqual(plotter.screenshot.call_count, len(dlg.steps))
        self.assertTrue(dlg.btn_save_gif.isEnabled())
        self.assertFalse(dlg._gif_saving)

    def test_no_plotter_is_reported(self):
        mw = types.SimpleNamespace()
        context = types.SimpleNamespace(plotter=None, draw_molecule_3d=MagicMock())
        dlg = T.TrajectoryResultDialog(mw, self.steps, context=context)
        box, encode = self._save(dlg, "/tmp/never_written.gif")
        box.warning.assert_called_once()
        encode.assert_not_called()

    def test_encoder_failure_is_shown_and_logged(self):
        plotter = MagicMock()
        plotter.screenshot.side_effect = lambda **kw: object()
        mw = types.SimpleNamespace(plotter=plotter)
        dlg = T.TrajectoryResultDialog(mw, self.steps, context=None)
        settings = MagicMock()
        settings.return_value.exec.return_value = settings.DialogCode.Accepted
        with patch.object(T, "QDialog", settings), patch.object(
            T.QFileDialog, "getSaveFileName", return_value=("/tmp/x.gif", "")
        ), patch.object(T, "QMessageBox") as box, patch.object(
            T, "HAS_PIL", True
        ), patch.object(T, "Image"), patch.object(
            T, "encode_frames_to_gif", side_effect=OSError("disk full")
        ), self.assertLogs(level="ERROR") as logs:
            dlg.save_gif()
        box.critical.assert_called_once()
        self.assertIn("/tmp/x.gif", logs.output[0])
        self.assertTrue(dlg.btn_save_gif.isEnabled())


class TestRestoreOnDocumentReset(_TrajCase):
    def _close(self, suppress):
        restore = MagicMock()
        hub = types.SimpleNamespace(_suppress_restore=suppress)
        dlg = T.TrajectoryResultDialog(
            MagicMock(), self.steps, context=MagicMock(),
            restore_structure=restore, parent_dlg=hub,
        )
        dlg.parent = lambda: None  # top-level window under real Qt
        dlg.closeEvent(MagicMock())
        return restore

    def test_file_new_does_not_restore(self):
        self.assertFalse(self._close(True).called)

    def test_ordinary_close_restores(self):
        self.assertTrue(self._close(False).called)

    def test_hub_passes_itself(self):
        hub = G.VASPResultAnalyzerDialog(
            MagicMock(), sample_parser("si_md"), "vasprun.xml", MagicMock()
        )
        captured = {}
        fake = types.ModuleType("traj_analysis")
        fake.TrajectoryResultDialog = lambda *a, **kw: captured.update(kw) or MagicMock()
        with patch.dict(sys.modules, {f"{G.__package__}.traj_analysis": fake}):
            hub.show_trajectory()
        self.assertIs(captured["parent_dlg"], hub)


class _HubCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name
        saved = G.__file__
        G.__file__ = os.path.join(tmp.name, "gui.py")
        self.addCleanup(setattr, G, "__file__", saved)

    def hub(self, name):
        return G.VASPResultAnalyzerDialog(
            MagicMock(), sample_parser(name), os.path.join(SAMPLES, name, "vasprun.xml"),
            MagicMock(),
        )


class TestSupercellCellRecord(_HubCase):
    def _record_and_box(self, whole_box):
        hub = self.hub("si_vcrelax")
        hub.supercell_box = whole_box
        one_cell = hub.parser.data["lattice"]
        for spin in hub.supercell_spins:
            spin.setValue(2)
        attached, drawn = [], []
        with patch.object(G, "Chem", MagicMock()), patch.object(
            G, "Point3D", MagicMock()
        ), patch.object(G, "determine_bonds_without_dummies"), patch.object(
            G, "attach_cell_to", side_effect=lambda mol, lat, on: attached.append(lat)
        ), patch.object(
            G, "draw_cell_box", side_effect=lambda ctx, lat, mw: drawn.append(lat)
        ):
            hub.show_supercell()
        return one_cell, attached[-1], drawn[-1]

    def test_record_is_the_repeated_cell(self):
        one_cell, record, box = self._record_and_box(whole_box=False)
        for row, one in zip(record, one_cell):
            for value, base in zip(row, one):
                self.assertAlmostEqual(value, 2 * base, places=9)
        # "Box: cell" still draws only the original cell.
        self.assertEqual(box, [[float(v) for v in row] for row in one_cell])

    def test_whole_box_draws_the_repeated_cell(self):
        _, record, box = self._record_and_box(whole_box=True)
        self.assertEqual(box, record)


class TestStructureSettings(_HubCase):
    def test_options_survive_each_other(self):
        hub = self.hub("si_relax")
        hub._supercell_box_toggled(True)
        hub._toggle_attach_cell(False)
        saved = S.load_section(hub.settings_file, "structure_settings")
        self.assertEqual(saved, {"attach_cell": False, "supercell_box": True})
        again = self.hub("si_relax")
        self.assertFalse(again.attach_cell)
        self.assertTrue(again.supercell_box)


class TestSettingsFile(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = os.path.join(tmp.name, "settings.json")

    def test_section_keys_are_merged(self):
        S.save_section(self.path, "a", {"x": 1})
        S.save_section(self.path, "b", {"z": 3})
        S.save_section(self.path, "a", {"y": 2})
        self.assertEqual(S.load_all(self.path), {"a": {"x": 1, "y": 2}, "b": {"z": 3}})

    def test_unreadable_file_is_not_overwritten(self):
        S.save_section(self.path, "other", {"kept": True})
        # A transient sharing violation, as a scanner or a second instance causes.
        locked = MagicMock(side_effect=PermissionError("locked"))
        with patch.object(S, "open", locked, create=True), self.assertLogs(
            level="WARNING"
        ):
            self.assertFalse(S.save_section(self.path, "a", {"x": 1}))
        self.assertEqual(S.load_all(self.path), {"other": {"kept": True}})

    def test_temp_files_are_unique_and_cleaned_up(self):
        names = []
        real_open = open

        def recording_open(path, *args, **kwargs):
            if str(path).endswith(".tmp"):
                names.append(path)
            return real_open(path, *args, **kwargs)

        with patch.object(U, "open", recording_open, create=True):
            U.save_json_atomic(self.path, {"n": 1})
            U.save_json_atomic(self.path, {"n": 2})
        self.assertEqual(len(set(names)), 2)
        self.assertEqual(os.listdir(os.path.dirname(self.path)), ["settings.json"])
        self.assertEqual(S.load_all(self.path), {"n": 2})


class TestDrawFailureIsReported(_HubCase):
    def test_load_file_warns_instead_of_success(self):
        hub = self.hub("si_scf")
        path = os.path.join(SAMPLES, "si_relax", "vasprun.xml")
        drawn = []

        def draw(mol):
            drawn.append(mol)
            if mol is not None:
                raise RuntimeError("VTK render window lost")

        hub.context.draw_molecule_3d.side_effect = draw
        with patch.object(
            G, "load_vasp_parser", return_value=sample_parser("si_relax")
        ), patch.object(hub, "build_molecule", return_value=MagicMock()), patch.object(
            G, "QMessageBox"
        ) as box, patch.object(G, "notify") as note, patch.object(
            G, "draw_cell_box"
        ), self.assertLogs(level="ERROR"):
            hub.load_file(path)
        box.warning.assert_called_once()
        self.assertIn("VTK render window lost", box.warning.call_args[0][2])
        self.assertFalse(
            any("Successfully" in str(c) for c in note.call_args_list), note.call_args_list
        )
        # The previous molecule is cleared rather than left under the new name.
        self.assertIsNone(drawn[-1])
        self.assertEqual(hub.file_path, path)

    def test_successful_draw_returns_true(self):
        hub = self.hub("si_relax")
        with patch.object(hub, "build_molecule", return_value=MagicMock()), patch.object(
            G, "draw_cell_box"
        ):
            self.assertTrue(hub.load_structure_3d())
        self.assertIsNone(hub.draw_error)


class TestTrajectorySilentFailures(_TrajCase):
    def test_bad_frame_is_logged_and_shown(self):
        dlg = T.TrajectoryResultDialog(MagicMock(), self.steps, context=MagicMock())
        dlg.lbl_info.setText("Step 3/30")
        with patch.object(T, "Chem", MagicMock()), patch.object(
            T, "Point3D", MagicMock()
        ), self.assertLogs(level="WARNING") as logs:
            dlg.update_structure(["Si", "Si"], [[0.0, 0.0, 0.0]])
        self.assertIn("Trajectory", logs.output[0])
        self.assertIn("could not be drawn", dlg.lbl_info.text())

    def test_csv_failure_is_logged(self):
        dlg = T.TrajectoryResultDialog(MagicMock(), self.steps, context=MagicMock())
        blocker = os.path.join(self.tmp, "file")
        with open(blocker, "w", encoding="utf-8") as f:
            f.write("x")
        target = os.path.join(blocker, "out.csv")  # a path under a file
        with patch.object(
            T.QFileDialog, "getSaveFileName", return_value=(target, "")
        ), patch.object(T, "QMessageBox") as box, self.assertLogs(level="ERROR") as logs:
            dlg.save_csv()
        box.critical.assert_called_once()
        self.assertIn(target, logs.output[0])


class TestTrajectoryTitle(_HubCase):
    def _title(self, name):
        hub = self.hub(name)
        captured = {}
        fake = types.ModuleType("traj_analysis")
        fake.TrajectoryResultDialog = lambda *a, **kw: captured.update(kw) or MagicMock()
        with patch.dict(sys.modules, {f"{G.__package__}.traj_analysis": fake}):
            hub.show_trajectory()
        return captured["title"]

    def test_phonon_displacements_are_not_an_optimization(self):
        # si_phonon_fd is IBRION = 5 (its vasprun.xml), 13 steps: 1 + 2 x 6 displacements.
        self.assertEqual(self._title("si_phonon_fd"), "Finite-difference displacements")

    def test_relax_and_md_titles(self):
        self.assertEqual(self._title("si_relax"), "Optimization")
        self.assertEqual(self._title("si_md"), "Molecular Dynamics")


class TestPoscarSpeciesGroups(unittest.TestCase):
    CELL = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]

    def _species(self, text):
        lines = text.splitlines()
        return lines[5].split(), [int(n) for n in lines[6].split()], lines[8:]

    def test_two_types_of_one_element_stay_apart(self):
        # DFT+U with Fe1 and Fe2 as two POTCAR entries: POSCAR "Fe O Fe / 2 1 2".
        atoms = ["Fe", "Fe", "O", "Fe", "Fe"]
        coords = [[0.5 * i, 0.0, 0.0] for i in range(5)]
        text = X.to_poscar(atoms, coords, self.CELL, atom_types=[1, 1, 2, 3, 3])
        species, counts, rows = self._species(text)
        self.assertEqual(species, ["Fe", "O", "Fe"])
        self.assertEqual(counts, [2, 1, 2])
        # Atom order unchanged: x/5 = 0, 0.1, 0.2, 0.3, 0.4.
        self.assertEqual([round(float(r.split()[0]), 6) for r in rows], [0, 0.1, 0.2, 0.3, 0.4])

    def test_without_types_groups_by_element(self):
        atoms = ["Fe", "O", "Fe"]
        coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
        species, counts, _ = self._species(X.to_poscar(atoms, coords, self.CELL))
        self.assertEqual((species, counts), (["Fe", "O"], [2, 1]))

    def test_parser_keeps_the_type_column(self):
        path = os.path.join(SAMPLES, "si_scf", "vasprun.xml")
        with open(path, encoding="utf-8") as f:
            text = f.read()
        rows = "    <rc><c>Si</c><c>   1</c></rc>\n    <rc><c>Si</c><c>   1</c></rc>"
        self.assertIn(rows, text)
        parser = P.VASPParser()
        parser.load_from_memory(
            text.replace(rows, rows[: rows.rindex("1")] + "2</c></rc>"), path
        )
        self.assertEqual(parser.data["atom_types"], [1, 2])
        self.assertEqual(sample_parser("si_scf").data["atom_types"], [1, 1])


class TestTrajectoryExportKeepsTypes(_TrajCase):
    def test_save_frame_passes_the_types(self):
        types_ = [1] * len(self.steps[0]["atoms"])
        dlg = T.TrajectoryResultDialog(
            MagicMock(), self.steps, context=MagicMock(), atom_types=types_
        )
        with patch.object(T.structure_export, "ask_and_save") as save:
            dlg.save_frame()
        self.assertEqual(save.call_args[0][2]["atom_types"], types_)


if __name__ == "__main__":
    unittest.main()
