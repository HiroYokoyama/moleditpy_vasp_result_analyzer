"""
tests/test_windows_audit.py

Fixes from the windows audit: VASP wording and energy names in Properties,
the Forces window on finite-difference, vc-relax and reloaded runs, zero
energy changes on the SCF Trace's log axis, and GIF frame delays. Expected
numbers come from the samples' OSZICAR and OUTCAR, not from the code.
"""

import logging
import os
import re
import sys
import tempfile
import unittest
from unittest import mock
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_windows_audit_parser")
PROPS = gui_harness.load_isolated("property_analysis")
ENERGY = gui_harness.load_isolated("energy_analysis")
GIF = gui_harness.load_isolated("gif_export")
FORCES = gui_harness.load_isolated("force_analysis")
SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


def _load_scf():
    """scf_analysis, with a stand-in pyplot only while loading when matplotlib is absent."""
    try:
        return gui_harness.load_isolated("scf_analysis")
    except ModuleNotFoundError:
        saved = sys.modules.get("matplotlib.pyplot")
        sys.modules["matplotlib.pyplot"] = MagicMock()
        try:
            return gui_harness.load_isolated("scf_analysis")
        finally:
            if saved is None:
                sys.modules.pop("matplotlib.pyplot", None)
            else:
                sys.modules["matplotlib.pyplot"] = saved


SCF = _load_scf()


def sample_path(name):
    return os.path.join(SAMPLES, name, "vasprun.xml")


def sample_text(name):
    with open(sample_path(name), encoding="utf-8") as f:
        return f.read()


def parsed(name, text=None):
    parser = P.VASPParser()
    parser.load_from_memory(text if text is not None else sample_text(name), sample_path(name))
    return parser


class TestPropertiesWording(unittest.TestCase):
    def test_unconverged_scf_named_in_vasp_terms(self):
        # INCAR of si_scf_unconverged: NELM = 3, EDIFF = 1E-8; one ionic step.
        rows = dict(PROPS.property_rows(parsed("si_scf_unconverged").data))
        text = rows["SCF not converged"]
        self.assertIn("ionic step 1:", text)
        self.assertIn("NELM = 3", text)
        self.assertIn("EDIFF = 1e-08 eV", text)
        joined = " ".join(str(v) for row in rows.items() for v in row)
        for qe_word in ("conv_thr", "electron_maxstep", "scf_must_converge"):
            self.assertNotIn(qe_word, joined)

    def test_free_energy_and_sigma0_energy(self):
        # OSZICAR of fe_scf: F= -.82209639E+01 E0= -.82204103E+01 (ISMEAR = 1).
        rows = dict(PROPS.property_rows(parsed("fe_scf").data))
        self.assertNotIn("Total energy", rows)
        self.assertTrue(rows["Free energy F (TOTEN)"].startswith("-8.220964 eV"))
        self.assertTrue(rows["Energy (σ→0)"].startswith("-8.220410 eV"))
        self.assertIn("Force norm √ΣF² (all atoms)", rows)
        self.assertNotIn("Total force", rows)

    def test_energy_terms_named_with_their_xml_keys(self):
        # OUTCAR of fe_scf, last free-energy block: TEWEN = -592.55617941,
        # EBANDS = 28.75328036, free energy TOTEN = -8.22096388 eV.
        rows = {r[0]: r for r in ENERGY.energy_rows(parsed("fe_scf").data)}
        self.assertAlmostEqual(float(rows["Ewald energy (TEWEN) [ewald]"][2]), -592.556179, 5)
        self.assertAlmostEqual(float(rows["Eigenvalues (EBANDS) [bandstr]"][2]), 28.753280, 5)
        free = [k for k in rows if "e_fr_energy" in k]
        self.assertEqual(free, ["Free energy F (TOTEN) [e_fr_energy]"])
        self.assertAlmostEqual(float(rows[free[0]][2]), -8.220964, 5)
        self.assertNotIn("Total energy", rows)
        self.assertEqual(ENERGY.term_label("some_new_term"), "some_new_term")


class TestGifDelay(unittest.TestCase):
    def test_delays_in_whole_centiseconds_no_faster_than_50_fps(self):
        # 1000 ms / fps, to the nearest 10 ms, never below 20 ms.
        expected = {1: 1000, 10: 100, 15: 70, 30: 30, 50: 20, 51: 20, 60: 20}
        for fps, delay in expected.items():
            self.assertEqual(GIF.frame_delay_ms(fps), delay, fps)
        self.assertEqual(GIF.MAX_GIF_FPS, 50)

    @unittest.skipUnless(GIF.HAS_PIL, "Pillow is not installed")
    def test_written_gif_stores_the_delay(self):
        from PIL import Image  # pylint: disable=import-outside-toplevel

        frames = [Image.new("RGB", (4, 4), c) for c in ("red", "blue", "green")]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "anim.gif")
            GIF.encode_frames_to_gif(frames, path, 60, False, False)
            with Image.open(path) as gif:
                delays = []
                for i in range(gif.n_frames):
                    gif.seek(i)
                    delays.append(gif.info["duration"])
        self.assertEqual(delays, [20, 20, 20])


class TestScfZeroChange(unittest.TestCase):
    def test_zeros_raised_to_the_floor(self):
        values, raised = SCF.floor_zero_changes([1e-3, 0.0, 2e-8, 0.0])
        self.assertEqual(raised, [1, 3])
        self.assertEqual(values, [1e-3, SCF.ZERO_CHANGE_FLOOR, 2e-8, SCF.ZERO_CHANGE_FLOOR])

    def test_real_trace_has_no_zero_on_the_log_axis(self):
        # si_phonon_fd: vasprun prints e_fr_energy to 8 decimals, and the last
        # electronic step of a converged SCF often repeats the one before it.
        traces = parsed("si_phonon_fd").data["scf_traces"]
        dlg = SCF.SCFTraceDialog.__new__(SCF.SCFTraceDialog)
        dlg.scf_traces = traces
        dlg.combo_steps = MagicMock()
        dlg.combo_steps.currentData.return_value = -1
        dlg.combo_quantity = MagicMock()
        dlg.combo_quantity.currentData.return_value = "accuracy"
        dlg.combo_quantity.currentText.return_value = "Energy change |ΔE| (eV)"
        dlg.ax, dlg.figure, dlg.canvas = MagicMock(), MagicMock(), MagicMock()
        dlg.update_plot()
        series = dlg.ax.plot.call_args_list[0][0][1]
        self.assertTrue(all(v > 0 for v in series))
        zeros = sum(
            1
            for t in traces
            for d in t["iterations"]
            if d["accuracy"] is not None and d["accuracy"] == 0.0
        )
        self.assertGreater(zeros, 0)
        marker = dlg.ax.plot.call_args_list[1]
        self.assertEqual(len(marker[0][0]), zeros)
        self.assertEqual(marker[1]["label"], SCF.ZERO_CHANGE_NOTE)
        dlg.ax.set_yscale.assert_called_with("log")

    def test_drawing_error_is_logged_not_raised(self):
        dlg = SCF.SCFTraceDialog.__new__(SCF.SCFTraceDialog)
        dlg.scf_traces = [{"step": "SCF 1", "iterations": [{"iter": 1, "energy": -1.0}]}]
        dlg.combo_steps = MagicMock()
        dlg.combo_steps.currentData.return_value = 0
        dlg.combo_quantity = MagicMock()
        dlg.combo_quantity.currentData.return_value = "energy"
        dlg.ax, dlg.figure, dlg.canvas = MagicMock(), MagicMock(), MagicMock()
        dlg.ax.plot.side_effect = ValueError("bad data")
        with self.assertLogs(level=logging.ERROR) as logs:
            dlg.update_plot()
        self.assertIn("SCF: drawing the trace", logs.output[0])


class _Hub:
    """The analyzer window as the Forces window sees it."""

    def __init__(self):
        self.context = None
        self.mw = None
        self.refreshed = []

    def update_file_info_labels(self):
        self.refreshed.append("labels")

    def update_button_states(self):
        self.refreshed.append("buttons")


class _ForcesCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        saved = FORCES.__file__
        FORCES.__file__ = os.path.join(self.tmp, "force_analysis.py")
        self.addCleanup(lambda: setattr(FORCES, "__file__", saved))

    def open(self, parser, hub=None):
        hub = hub or _Hub()
        return FORCES.ForceViewerDialog(hub, parser.data["gradients"], parser=parser)


class TestForcesFiniteDifference(_ForcesCase):
    def test_opens_on_the_undisplaced_structure(self):
        # si_phonon_fd (IBRION = 6): OSZICAR step 1, the undisplaced cell,
        # F= -.10814393E+02; step 13 is a displaced copy (-.10812851E+02).
        parser = parsed("si_phonon_fd")
        dlg = self.open(parser)
        self.assertEqual(dlg.traj_slider.value(), 0)
        self.assertIn("undisplaced", dlg.traj_label.text())
        self.assertEqual(dlg.traj_info.text(), "Energy: -10.814393 eV")
        self.assertIs(dlg._final_step(), parser.data["scan_steps"][0])
        dlg.on_trajectory_change(5)
        self.assertIn("displaced copy", dlg.traj_label.text())

    def test_slot_error_is_logged_not_raised(self):
        dlg = self.open(parsed("si_phonon_fd"))
        failing = mock.patch.object(dlg, "populate_force_table", side_effect=RuntimeError("x"))
        with failing, self.assertLogs(level=logging.ERROR) as logs:
            dlg.on_trajectory_change(1)
        self.assertIn("showing step 1 failed", logs.output[0])


class TestForcesCellRelax(_ForcesCase):
    def test_force_verdict_marked_forces_only(self):
        # si_vcrelax (ISIF = 3): forces are zero by symmetry at every step,
        # while OUTCAR's pressure is still -54.92 kB after step 1.
        dlg = self.open(parsed("si_vcrelax"))
        dlg.on_trajectory_change(0)
        self.assertIn("(YES, forces only)", dlg.traj_conv.text())

    def test_cell_gradient_shown(self):
        dlg = self.open(parsed("si_vcrelax"))
        dlg._update_conv_label({"cell gradient": {"value": 54.92, "converged": "INFO"}})
        self.assertIn("<b>Cell Grad (kbar):</b> 54.9", dlg.traj_conv.text())

    def test_unknown_convergence_is_said(self):
        parser = parsed("si_vcrelax")
        parser.data["converged"] = None
        dlg = self.open(parser)
        label, info = dlg._final_wording()
        self.assertEqual(label, "Last step (convergence unknown)")
        self.assertNotIn("optimized", info)

    def test_relax_keeps_a_plain_yes(self):
        dlg = self.open(parsed("si_relax"))
        self.assertIn("(YES)</span>", dlg.traj_conv.text())
        self.assertNotIn("forces only", dlg.traj_conv.text())


class TestForcesReload(_ForcesCase):
    def test_reload_replaces_the_whole_parser_state(self):
        full = sample_text("si_relax")
        n_calc = full.count("</calculation>")
        first_end = full.index("</calculation>") + len("</calculation>")
        shared = parsed("si_relax", full[:first_end])  # a run still being written
        data = shared.data
        fresh = parsed("si_relax", full)
        hub = _Hub()
        dlg = self.open(shared, hub)
        with mock.patch.object(FORCES, "load_vasp_parser", lambda path, parent: fresh):
            dlg.reload_data()
        self.assertIs(shared.data, data)
        self.assertEqual(len(shared._calculations), n_calc)
        self.assertTrue(shared.complete)
        self.assertEqual(len(data["scan_steps"]), n_calc)
        ref = shared.reference_calculation()
        e_fr = [i for i in ref.find("energy").findall("i") if i.get("name") == "e_fr_energy"]
        self.assertAlmostEqual(float(e_fr[0].text), data["final_energy_ev"], 6)
        self.assertEqual(hub.refreshed, ["labels", "buttons"])
        self.assertEqual(len(dlg.traj_steps), n_calc)

    def test_reload_failure_logged(self):
        dlg = self.open(parsed("si_relax"))

        def boom(path, parent):
            raise OSError("disk gone")

        loader = mock.patch.object(FORCES, "load_vasp_parser", boom)
        box = mock.patch.object(FORCES, "QMessageBox").start()
        self.addCleanup(mock.patch.stopall)
        with loader, self.assertLogs(level=logging.ERROR) as logs:
            dlg.reload_data()
        self.assertTrue(re.search(r"reloading .*vasprun.xml failed", logs.output[0]))
        box.critical.assert_called_once()


class TestForcesClose(_ForcesCase):
    def test_render_failure_does_not_skip_saving(self):
        hub = _Hub()
        hub.mw = MagicMock()
        hub.mw.plotter.render.side_effect = RuntimeError("plotter gone")
        dlg = self.open(parsed("si_relax"), hub)
        dlg.closeEvent(MagicMock())
        self.assertTrue(os.path.exists(os.path.join(self.tmp, "settings.json")))


if __name__ == "__main__":
    unittest.main()
