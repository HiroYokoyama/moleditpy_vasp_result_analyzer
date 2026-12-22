"""
tests/test_regression_scan.py

The findings of the 2026-12-22 scan of the whole plugin, most on real VASP
output: the ID in each docstring is the one in the issue.
"""

import contextlib
import io
import os
import re
import shutil
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded
from test_init import M, StubContext

P = load_standalone_parser("vasp_scan_parser")
GAP = gui_harness.load_isolated("bandgap")
PP = gui_harness.load_isolated("postproc")
X = gui_harness.load_isolated("extra_windows")
PW = X.postproc_windows  # the copy the windows were built on
G = gui_harness.load_isolated("gui")
FA = gui_harness.load_isolated("force_analysis")
T = gui_harness.load_isolated("traj_analysis")
PANEL = gui_harness.load_isolated("md_structure_panel")
E = gui_harness.load_isolated("energy_analysis")
U = gui_harness.load_isolated("utils")
EXTRAS = gui_harness.load_isolated("extras")
CLI = gui_harness.load_isolated("cli")


def sample(case, name="vasprun.xml"):
    return os.path.join(SAMPLES, case, name)


def parse_text(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


def read(path):
    with open(path, encoding="latin-1") as f:
        return f.read()


def parsed(case):
    return parse_text(read(sample(case)), sample(case))


def stub_figure():
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return fig


def agg_figure():
    """A real matplotlib Figure, drawn without any window."""
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
    except ImportError as e:
        raise unittest.SkipTest("matplotlib is not installed") from e
    figure = Figure()
    FigureCanvasAgg(figure)
    return figure


class _TempCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name


class TestPdosWithKpointsOpt(unittest.TestCase):
    """V1: the PDOS window read the KPOINTS_OPT block, a band path's DOS."""

    def test_the_scf_mesh_is_read(self):
        text = read(sample("si_kpoints_opt"))
        fields = "<field>energy</field><field>s</field>"
        rows = "<r> 0.0 0.0 </r>" * 3000  # as many as either block has, or more
        partial = (
            f"<partial><array>{fields}<set><set><set>{rows}</set></set>"
            f"<set><set>{rows}</set></set></set></array></partial></dos>"
        )
        parser = parse_text(text.replace("</dos>", partial))
        blocks = parser.reference_calculation().findall("dos")
        self.assertEqual([b.get("comment") for b in blocks], ["kpoints_opt", None])
        self.assertIn("pdos", [kind for kind, _title in PP.available(parser)])
        total = PP.read_pdos(parser)["total"]["none"]
        first = {
            b.get("comment"): [
                float(r.text.split()[1]) for r in b.findall("total/array/set/set/r")
            ]
            for b in blocks
        }
        self.assertNotEqual(first["kpoints_opt"], first[None])
        self.assertEqual(total, first[None])

    def test_noncollinear_mx_is_no_spin_channel(self):
        parser = types.SimpleNamespace(
            data={"parameters": {"ISPIN": 2}, "noncollinear": True}
        )
        self.assertEqual(PP._channel_names(parser, 4), ["none"])


class TestDispersionInTheEnergies(unittest.TestCase):
    """V2: Energy(sigma->0) left out the van der Waals term of an IVDW run."""

    def test_matches_outcar(self):
        for case in ("h2o_d3_relax", "h2o_relax", "fe_scf"):
            with self.subTest(case=case):
                printed = re.findall(
                    r"energy\(sigma->0\)\s*=\s*(\S+)", read(sample(case, "OUTCAR"))
                )
                value = E.sigma0_energy_ry(parsed(case).data) * E.RY_TO_EV
                self.assertAlmostEqual(value, float(printed[-1]), places=6)

    def test_one_toten_row(self):
        data = parsed("h2o_d3_relax").data
        rows = {label: ev for label, _ry, ev in E.energy_rows(data)}
        toten = "Free energy F (TOTEN) [e_fr_energy]"
        self.assertAlmostEqual(float(rows[toten]), data["final_energy_ev"], places=5)
        self.assertNotEqual(rows[f"{toten}, SCF only"], rows[toten])

    def test_without_dispersion_unchanged(self):
        labels = [row[0] for row in E.energy_rows(parsed("h2o_relax").data)]
        self.assertFalse([label for label in labels if "SCF only" in label])


class TestFatBandsZero(unittest.TestCase):
    """V3: a non-SCF run's fat bands were zeroed at its own E-fermi as "E_F"."""

    def dialog(self, case):
        hub = types.SimpleNamespace(
            parser=parsed(case), file_path=sample(case), postproc_windows=[]
        )
        with patch.object(PW, "Figure", return_value=stub_figure()), gui_harness.qt_available():
            return PW.FatBandsDialog(hub)

    def test_insulator_at_the_vbm_like_the_bands_window(self):
        dlg = self.dialog("si_bands")
        self.assertAlmostEqual(dlg.fermi, 5.8415, places=4)
        self.assertEqual(dlg.chk_shift.text(), "Zero at E_VBM")

    def test_metal_says_which_level(self):
        dlg = self.dialog("au_soc_bands")
        self.assertIn("non-SCF", dlg.zero_label)
        self.assertIn("not the Fermi level", dlg.lbl_info.text())

    def test_scf_run_keeps_e_f(self):
        dlg = self.dialog("fe_dos")
        if dlg.hub.parser.data["fermi_energy_ev"] is not None:
            self.assertEqual(dlg.zero_label, "E_F")
            self.assertEqual(dlg.fermi, dlg.hub.parser.data["fermi_energy_ev"])


class TestVolumetricWindow(_TempCase):
    """V4 and V15: an unreadable file, and no file at all."""

    def setUp(self):
        super().setUp()
        patcher = patch.object(PW, "Figure", return_value=stub_figure())
        patcher.start()
        self.addCleanup(patcher.stop)

    def window(self, files):
        hub = MagicMock()
        hub.file_path = os.path.join(self.dir, "vasprun.xml")
        hub.parser.data = {}
        return X.VolumetricDialog(hub, files=files)

    def test_unreadable_file_shows_nothing(self):
        good = os.path.join(expanded("al111_slab_locpot"), "CHGCAR")
        bad = os.path.join(self.dir, "LOCPOT")
        with open(bad, "w", encoding="utf-8") as f:
            f.write("still being written\n")
        w = self.window([good, bad])
        self.assertIsNotNone(w.vol)
        w.combo_file.setCurrentIndex(1)
        with self.assertLogs(level="ERROR"), patch.object(PW, "notify"):
            w.load_selected()
        self.assertIsNone(w.vol)
        self.assertEqual(w.combo_block.count(), 0)
        self.assertEqual(w.table, ([], []))
        self.assertIn("LOCPOT could not be read", w.lbl_info.text())
        w.combo_file.setCurrentIndex(0)
        w.load_selected()
        self.assertIn("electrons", w.lbl_info.text())

    def test_export_without_a_file(self):
        with patch.object(X.volumetric, "files_beside", return_value=[]):
            w = self.window(None)
        with patch.object(X.QFileDialog, "getSaveFileName") as ask:
            w.export_cube()
        ask.assert_not_called()


class TestXyzEnergyBelongsToTheStructure(unittest.TestCase):
    """V6: the last step's energy was written on positions VASP never computed."""

    def comment(self, case):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(CLI.main(["xyz", sample(case)]), 0)
        return out.getvalue().splitlines()[1]

    def test_md_has_no_energy(self):
        comment = self.comment("si_md")
        self.assertNotIn("E =", comment)
        self.assertIn("no energy", comment)

    def test_computed_structures_keep_theirs(self):
        for case in ("si_scf", "h2o_relax", "si_vcrelax", "si_phonon_fd"):
            with self.subTest(case=case):
                self.assertIn("E = ", self.comment(case))

    def test_force_norm_is_not_called_a_total_force(self):
        """V21: the norm over every atom, the fixed ones too, read as a residual force."""
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            CLI.main(["parse", sample("si_seldyn_cart")])
        self.assertIn("(all atoms)", out.getvalue())
        self.assertNotIn("Total force", out.getvalue())
        self.assertNotIn(" Ry", out.getvalue())

    def test_positions_folded_into_the_cell(self):
        self.assertTrue(CLI._same_positions([[0.0, 0.25, 0.999999999]], [[1.0, 0.25, 0.0]]))
        self.assertFalse(CLI._same_positions([[0.0, 0.25, 0.5]], [[0.0, 0.26, 0.5]]))


class TestGapDetails(unittest.TestCase):
    """V7: the VBM row named the lowest of the touching bands. V14: spin ties."""

    def test_vbm_band_of_silicon(self):
        gap = GAP.band_gap(parsed("si_scf").data)
        self.assertEqual(gap["method"], "Fermi energy")
        self.assertEqual(gap["vbm"]["band"] + 1, 4)

    def spin_run(self, up, down):
        return GAP.band_gap(
            {
                "fermi_energy_ev": 1.0,
                "bands": {
                    "kpoints": [[0.0, 0.0, 0.0]],
                    "eigenvalues": {"up": [up], "down": [down]},
                },
            }
        )

    def test_degenerate_channels(self):
        gap = self.spin_run([0.0, 2.0001], [0.0001, 2.0002])
        self.assertFalse(gap["spin_flip"])
        self.assertTrue(gap["direct"])

    def test_real_spin_flip_is_kept(self):
        self.assertTrue(self.spin_run([0.9, 3.0], [0.0, 1.5])["spin_flip"])


class TestCopiesOfOneRun(_TempCase):
    """V8 and V9: custodian's vasprun.xml.relax1 beside a newer run."""

    def setUp(self):
        super().setUp()
        for name in ("vasprun.xml", "OUTCAR", "OSZICAR"):
            shutil.copy(sample("si_vcrelax", name), os.path.join(self.dir, name + ".relax1"))
            shutil.copy(sample("si_scf", name), os.path.join(self.dir, name))

    def test_its_own_outcar(self):
        path = os.path.join(self.dir, "vasprun.xml.relax1")
        data = parse_text(read(path), path).data
        self.assertTrue(data["outcar_read"])
        self.assertTrue(data["oszicar_read"])
        self.assertIs(data["converged"], True)

    def test_the_plain_name_is_unchanged(self):
        path = os.path.join(self.dir, "vasprun.xml")
        data = parse_text(read(path), path).data
        self.assertTrue(data["outcar_read"])
        self.assertEqual(data["calculation"], "scf")

    def test_listed_by_the_directory_picker(self):
        self.assertEqual(
            U.list_vasp_output_files(self.dir), ["vasprun.xml", "vasprun.xml.relax1"]
        )


class TestOutcarOfABareName(_TempCase):
    """V10: "vasprun.xml" without a folder had no OUTCAR beside it."""

    def test_current_directory(self):
        shutil.copy(sample("si_elastic", "OUTCAR"), self.dir)
        here = os.getcwd()
        self.addCleanup(os.chdir, here)
        os.chdir(self.dir)
        self.assertTrue(os.path.isfile(EXTRAS.outcar_beside("vasprun.xml")))
        os.chdir(here)
        self.assertEqual(EXTRAS.outcar_beside(""), "")


class TestClosingOnDocumentReset(unittest.TestCase):
    """V11 and V16: what the modes and NEB windows leave in the 3D view."""

    def modes(self, suppress):
        dialog = PW.ModesDialog.__new__(PW.ModesDialog)
        dialog.timer, dialog.clear_arrows = MagicMock(), MagicMock()
        dialog.can_3d = dialog._fitted = True
        dialog.hub = MagicMock(_suppress_restore=suppress)
        dialog.closeEvent(MagicMock())
        return dialog.hub

    def test_modes(self):
        hub = self.modes(True)
        hub.redraw_structure.assert_not_called()
        hub.load_structure_3d.assert_not_called()
        self.modes(False).redraw_structure.assert_called_once_with(fit_camera=True)

    def neb(self, suppress=False, drawn=True, show=True):
        hub = MagicMock(file_path="", _suppress_restore=suppress)
        hub.load_structure_3d.return_value = drawn
        with patch.object(PW, "Figure", return_value=stub_figure()):
            w = X.NEBDialog(hub, directory=os.path.join(SAMPLES, "nh3_neb"))
        if show:
            w.show_image()
        w.closeEvent(MagicMock())
        return hub

    def test_neb_puts_the_structure_back(self):
        hub = self.neb()
        hub.redraw_structure.assert_called_once_with()
        hub.warn_not_drawn.assert_not_called()
        self.neb(show=False).redraw_structure.assert_not_called()
        self.neb(suppress=True).redraw_structure.assert_not_called()

    def test_neb_image_not_drawn_is_reported(self):
        self.neb(drawn=False).warn_not_drawn.assert_called_once_with()


class _HubCase(_TempCase):
    def hub(self, case="si_relax"):
        with patch.object(G, "__file__", os.path.join(self.dir, "gui.py")):
            hub = G.VASPResultAnalyzerDialog(
                MagicMock(), parsed(case), sample(case), MagicMock()
            )
        hub.settings_file = os.path.join(self.dir, "settings.json")
        hub.redraw_structure = MagicMock()
        return hub


class TestHubKeepsWindowsInStep(_HubCase):
    """V23, V24 and V25: attach cell, a cancelled load, and the old file's structure."""

    def test_attach_cell_keeps_the_step(self):
        hub = self.hub()
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.slider.value.return_value = 2
        hub._toggle_attach_cell(False)
        self.assertFalse(hub.traj_dlg.attach_cell)
        hub.traj_dlg.on_step_changed.assert_called_once_with(2)
        hub.forces_dlg = MagicMock(current_step_idx=1)
        hub._toggle_attach_cell(True)
        hub.forces_dlg.on_trajectory_change.assert_called_once_with(1)
        hub.redraw_structure.assert_not_called()

    def test_attach_cell_without_windows(self):
        hub = self.hub()
        hub._toggle_attach_cell(False)
        hub.redraw_structure.assert_called_once_with()

    def load(self, hub, result):
        with patch.object(G, "load_vasp_parser", return_value=result), patch.object(
            G, "notify"
        ), patch.object(hub, "load_structure_3d", return_value=True) as drawn:
            hub.load_file(sample("si_scf"))
        return drawn

    def test_cancelled_load_keeps_the_windows(self):
        hub = self.hub()
        hub.bands_dlg = window = MagicMock()
        self.load(hub, None)
        window.close.assert_not_called()
        self.assertIs(hub.bands_dlg, window)

    def test_old_structure_is_not_drawn_again(self):
        hub = self.hub()
        seen = []
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.close.side_effect = lambda: seen.append(hub._suppress_restore)
        self.load(hub, parsed("si_scf")).assert_called_once_with(fit_camera=True)
        self.assertEqual(seen, [True])
        self.assertFalse(hub._suppress_restore)

    def test_refused_close_keeps_the_file(self):
        hub = self.hub()
        hub.traj_dlg = MagicMock()
        hub.traj_dlg.close.return_value = False
        old = hub.parser
        self.load(hub, MagicMock()).assert_not_called()
        self.assertIs(hub.parser, old)
        hub.redraw_structure.assert_called_once_with()

    def test_opener_silences_the_previous_window(self):
        ctx = StubContext()
        M.initialize(ctx)
        previous = MagicMock()
        ctx.get_main_window = MagicMock()
        ctx.get_window = MagicMock(return_value=previous)
        ctx.register_window = MagicMock()
        pkg = M.__package__
        modules = {
            f"{pkg}.loading": types.SimpleNamespace(
                load_vasp_parser=MagicMock(), LoadBusy=RuntimeError
            ),
            f"{pkg}.gui": types.SimpleNamespace(VASPResultAnalyzerDialog=MagicMock()),
            f"{pkg}.utils": types.SimpleNamespace(sync_main_window_file=MagicMock()),
        }
        with patch.dict(sys.modules, modules):
            M._open_vasp_file(sample("si_scf"), ctx)
        self.assertIs(previous._suppress_restore, True)
        previous.close.assert_called_once_with()


class _ForcesCase(_TempCase):
    def setUp(self):
        super().setUp()
        patcher = patch.object(FA, "__file__", os.path.join(self.dir, "force.py"))
        patcher.start()
        self.addCleanup(patcher.stop)

    def forces(self, case, hub=None):
        hub = hub or MagicMock()
        hub.attach_cell = True
        parser = parsed(case)
        return FA.ForceViewerDialog(hub, parser.data["gradients"], parser=parser)

    def reload(self, fv, case):
        with patch.object(FA, "load_vasp_parser", return_value=parsed(case)), patch.object(
            FA, "QMessageBox"
        ) as box:
            fv.reload_data()
        box.critical.assert_not_called()


class TestForcesReload(_ForcesCase):
    """V12: Reload from File left the other windows on the old data."""

    def test_others_closed_and_final_step_followed(self):
        hub = MagicMock()
        fv = self.forces("si_md", hub)
        n = len(fv.traj_steps)
        fv.traj_steps = fv.traj_steps[:3]
        fv.current_step_idx = 3
        self.reload(fv, "si_md")
        hub.close_for_new_data.assert_called_once_with(keep=fv)
        self.assertEqual(fv.current_step_idx, n)

    def test_refused_close_keeps_the_data(self):
        hub = MagicMock()
        hub.close_for_new_data.return_value = False
        fv = self.forces("si_md", hub)
        before = fv.parser.data["scan_steps"]
        self.reload(fv, "si_relax")
        self.assertIs(fv.parser.data["scan_steps"], before)

    def test_hub_keeps_the_window_that_asked(self):
        hub = _HubCase.hub(self)
        forces, traj, modes = MagicMock(), MagicMock(), MagicMock()
        hub.forces_dlg, hub.traj_dlg, hub.postproc_windows = forces, traj, [modes]
        self.assertTrue(hub.close_for_new_data(keep=forces))
        forces.close.assert_not_called()
        self.assertIs(hub.forces_dlg, forces)
        traj.close.assert_called_once_with()
        modes.close.assert_called_once_with()


class TestThresholdGraph(_ForcesCase):
    """V13 and V26: closed graph windows kept alive, and the threshold's tick."""

    def test_closed_graph_is_forgotten(self):
        fv = self.forces("si_relax")
        made = []

        def graph(*_a, **_k):
            made.append(MagicMock())
            return made[-1]

        with patch.object(FA, "ConvergenceGraphDialog", side_effect=graph):
            fv.show_convergence_graph()
            made[0].setAttribute.assert_called_once()
            made[0].finished.connect.call_args[0][0](0)  # the user closes it
            self.assertIsNone(fv.graph_dlg)
            self.reload(fv, "si_relax")
        self.assertEqual(len(made), 1)  # not opened again

    def test_threshold_is_labelled(self):
        fv = self.forces("h2o_relax")
        graph = FA.ConvergenceGraphDialog.__new__(FA.ConvergenceGraphDialog)
        graph.figure = figure = agg_figure()
        for step in fv.traj_steps:  # EDIFFG = -0.02: between two decades
            (step.get("convergence") or {}).get("max gradient", {})["tolerance"] = 0.02
        graph.plot_data(fv.traj_steps, 0, "Max Force (eV/Å)")
        axis = figure.axes[0].yaxis
        figure.draw_without_rendering()
        self.assertEqual(axis.get_scale(), "symlog")
        self.assertEqual([t.get_text() for t in axis.get_ticklabels(minor=True)], ["0.02"])


class TestForcesTable(_ForcesCase):
    """V17 and V18: what the table shows, and the step it opens on."""

    def labels(self, fv):
        table = fv.force_table
        return [table.item(r, 0).text() for r in range(table.rowCount())]

    def test_fixed_cell_vectors_are_marked(self):
        free = parsed("si_seldyn_cart").data["free_axes"]
        labels = self.labels(self.forces("si_seldyn_cart"))
        for axes, label in zip(free, labels):
            fixed = [n for n, f in zip("abc", axes) if not f]
            if len(fixed) == 3:
                self.assertIn("(fixed)", label)
            elif fixed:
                self.assertIn(f"({', '.join(fixed)} fixed)", label)
            else:
                self.assertNotIn("fixed", label)
        self.assertTrue([label for label in labels if "a" in label and "fixed)" in label])

    def test_header_says_which_forces(self):
        said = []

        class Label(FA.QLabel):
            def __init__(self, text="", *a):
                said.append(text)
                super().__init__(text, *a)

        with patch.object(FA, "QLabel", Label):
            self.forces("si_seldyn_cart")
            self.assertTrue([t for t in said if "free directions" in t])
            del said[:]
            self.forces("si_relax")
            self.assertFalse([t for t in said if "free directions" in t])

    def test_opens_on_the_final_entry(self):
        for case, label in (("si_md", "Last MD step"), ("si_scf", "Current (Final)")):
            with self.subTest(case=case):
                fv = self.forces(case)
                self.assertEqual(fv.traj_slider.value(), len(fv.traj_steps))
                self.assertEqual(fv.traj_label.text(), label)


class TestTrajectoryWindow(unittest.TestCase):
    """V19 and V22: Hartree in an eV window, and a computation per key pressed."""

    def test_absolute_energy_in_ev(self):
        data = parsed("si_relax").data
        with patch.object(T, "Figure", return_value=stub_figure()):
            dlg = T.TrajectoryResultDialog(MagicMock(), data["scan_steps"], context=None)
        dlg.show_relative = True
        dlg.update_display_values()
        dlg.on_step_changed(len(dlg.steps) - 1)
        text = dlg.lbl_info.text()
        self.assertNotIn("Eh", text)
        shown = float(re.search(r"Abs: (\S+) eV", text).group(1))
        self.assertAlmostEqual(shown, data["final_energy_ev"], places=6)

    def test_keyboard_tracking_off(self):
        steps = parsed("si_md").data["scan_steps"]
        with patch.object(PANEL, "Figure", return_value=stub_figure()), patch.object(
            PANEL.QDoubleSpinBox, "setKeyboardTracking", create=True
        ) as tracking:
            PANEL.StructurePanel(steps)
        self.assertEqual([c.args for c in tracking.call_args_list], 3 * [(False,)])


if __name__ == "__main__":
    unittest.main()
