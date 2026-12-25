"""
tests/test_postproc_audit.py

Fixes from the post-processing audit, checked against the OUTCAR beside each
sample: the ionic dielectric function of IBRION 7/8, unlabelled LOPTICS
blocks, unreadable numbers, the one-pass fat-band grouping, a dynamical
matrix that does not match selective dynamics, and the windows' error
handling and path jumps.
"""

import importlib.util
import math
import os
import re
import sys
import tempfile
import types
import unittest
import xml.etree.ElementTree as ET
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import _PKG_DIR, load_standalone_parser

P = load_standalone_parser("vasp_postproc_audit_parser")
_spec = importlib.util.spec_from_file_location(
    f"{P.__package__}.postproc", os.path.join(_PKG_DIR, "postproc.py")
)
PP = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = PP
_spec.loader.exec_module(PP)

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "sic_phonon_gamma"))

# OUTCAR of sic_phonon_gamma: the TO mode, epsilon (electronic) and the ionic part.
TO_CM1 = 786.545737
EPS_INF = 7.550717
EPS_ION = 3.423573


def sample_path(case):
    return os.path.join(SAMPLES, case, "vasprun.xml")


def sample_text(case):
    with open(sample_path(case), encoding="latin-1") as f:
        return f.read()


def parsed(case, text=None):
    parser = P.VASPParser()
    parser.load_from_memory(
        text if text is not None else sample_text(case), sample_path(case)
    )
    return parser


def nth_row(text, start_marker, n, after=0):
    """Index of the n-th (0-based) ``<r>`` after *start_marker*."""
    i = text.index(start_marker, after)
    for _ in range(n + 1):
        i = text.index("<r>", i + 1)
    return i


def peak(xs, ys):
    i = max(range(len(ys)), key=ys.__getitem__)
    return xs[i]


def old_fat_weights(proj, by):
    """fat_weights as it was before the one-pass rewrite (the reference)."""
    l_names = "spdf"
    labels = {}
    for n, (atom, element, _wfc, l_value) in proj["states"].items():
        l_name = l_names[l_value] if l_value < 4 else str(l_value)
        labels[n] = {
            "element": element,
            "atom": f"{element}{atom}",
            "element_l": f"{element} {l_name}",
            "atom_l": f"{element}{atom} {l_name}",
        }[by]
    out = {}
    for label in dict.fromkeys(labels.values()):
        out[label] = [
            [
                sum(w for s, w in band.items() if labels.get(s) == label)
                for band in per_k
            ]
            for per_k in proj["weights"]
        ]
    return out


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestIonicDielectricFunction(unittest.TestCase):
    def setUp(self):
        self.variants = PP.read_optics(parsed("sic_phonon_gamma"))

    def test_named_ionic_and_total(self):
        self.assertEqual(list(self.variants), [PP.IONIC_NAME, PP.TOTAL_NAME])
        ionic = self.variants[PP.IONIC_NAME]
        self.assertEqual(set(ionic), {"epsr", "epsi"})  # no EELS without ε∞
        for part in ionic.values():
            self.assertEqual(part["x_label"], PP.X_FREQUENCY)

    def test_static_value_is_the_ionic_tensor(self):
        # vasprun.xml prints four decimals.
        ionic = self.variants[PP.IONIC_NAME]
        self.assertAlmostEqual(ionic["epsr"]["components"]["x"][0], EPS_ION, delta=5e-4)
        total = self.variants[PP.TOTAL_NAME]
        self.assertAlmostEqual(
            total["epsr"]["components"]["x"][0], EPS_INF + EPS_ION, delta=5e-4
        )

    def test_to_peak_in_cm1_matches_outcar(self):
        ionic = self.variants[PP.IONIC_NAME]
        xs = ionic["epsi"]["energies"]
        step = xs[1] - xs[0]
        self.assertLess(step, 1.0)
        for axis in "xyz":
            found = peak(xs, ionic["epsi"]["components"][axis])
            self.assertLessEqual(abs(found - TO_CM1), step)

    def test_total_eels_and_lyddane_sachs_teller(self):
        total = self.variants[PP.TOTAL_NAME]
        xs = total["epsr"]["energies"]
        # LST: w_LO = w_TO sqrt(eps_0 / eps_inf) lies past the end of VASP's grid
        # here, so the last point is between TO and LO, where Re eps < 0; its value
        # is that of one Lorentz oscillator with OUTCAR's numbers.
        w_lo = TO_CM1 * math.sqrt((EPS_INF + EPS_ION) / EPS_INF)
        self.assertLess(xs[-1], w_lo)
        w = xs[-1]
        model = EPS_INF + EPS_ION * TO_CM1**2 / (TO_CM1**2 - w * w)
        self.assertLess(model, 0.0)
        self.assertAlmostEqual(total["epsr"]["components"]["x"][-1], model, delta=0.01)
        i = len(xs) - 1
        e1 = total["epsr"]["components"]["x"][i]
        e2 = total["epsi"]["components"]["x"][i]
        self.assertAlmostEqual(
            total["eels"]["components"]["x"][i], e2 / (e1 * e1 + e2 * e2)
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestUnlabelledBlocks(unittest.TestCase):
    def test_vasp5_blocks_keep_both(self):
        text = (
            sample_text("si_optics")
            .replace(
                '<dielectricfunction comment="density-density">', "<dielectricfunction>"
            )
            .replace(
                '<dielectricfunction comment="current-current">', "<dielectricfunction>"
            )
        )
        variants = PP.read_optics(parsed("si_optics", text))
        self.assertEqual(list(variants), ["Unlabelled block 1", "Unlabelled block 2"])
        # OUTCAR, REAL at 0 eV: density-density 16.838705, current-current 16.781514.
        first = variants["Unlabelled block 1"]["epsr"]["components"]["x"][0]
        second = variants["Unlabelled block 2"]["epsr"]["components"]["x"][0]
        self.assertAlmostEqual(first, 16.838705, places=4)
        self.assertAlmostEqual(second, 16.781514, places=4)

    def test_repeated_comment_is_not_overwritten(self):
        text = sample_text("si_optics").replace(
            '<dielectricfunction comment="current-current">',
            '<dielectricfunction comment="density-density">',
        )
        variants = PP.read_optics(parsed("si_optics", text))
        self.assertEqual(list(variants), ["density-density", "density-density (2)"])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestUnreadableOptics(unittest.TestCase):
    def test_optics_row_keeps_re_and_im_aligned(self):
        clean = PP.read_optics(parsed("si_optics"))["density-density"]
        text = sample_text("si_optics")
        i = nth_row(text, "<imag>", 500)
        end = text.index("</r>", i)
        tokens = text[i + 3 : end].split()
        tokens[1] = "**********"
        text = text[: i + 3] + " " + " ".join(tokens) + " " + text[end:]
        with self.assertLogs(level="WARNING"):
            dd = PP.read_optics(parsed("si_optics", text))["density-density"]
        self.assertEqual(len(dd["epsr"]["energies"]), len(dd["epsi"]["energies"]))
        self.assertEqual(dd["epsi"]["energies"][500], clean["epsi"]["energies"][500])
        self.assertTrue(math.isnan(dd["epsi"]["components"]["x"][500]))
        self.assertEqual(
            dd["epsi"]["components"]["y"][500], clean["epsi"]["components"]["y"][500]
        )
        self.assertTrue(math.isnan(dd["eels"]["components"]["x"][500]))
        for j in (499, 501):
            self.assertEqual(
                dd["eels"]["components"]["x"][j], clean["eels"]["components"]["x"][j]
            )

    def test_optics_row_with_merged_fields(self):
        clean = PP.read_optics(parsed("si_optics"))["density-density"]
        text = sample_text("si_optics")
        i = nth_row(text, "<imag>", 500)
        end = text.index("</r>", i)
        tokens = text[i + 3 : end].split()
        merged = [tokens[0], tokens[1] + "-100.0", *tokens[3:]]
        text = text[: i + 3] + " " + " ".join(merged) + " " + text[end:]
        with self.assertLogs(level="WARNING"):
            dd = PP.read_optics(parsed("si_optics", text))["density-density"]
        self.assertEqual(len(dd["epsi"]["energies"]), 2000)
        self.assertTrue(math.isnan(dd["epsi"]["components"]["y"][500]))
        self.assertEqual(dd["eels"]["energies"][500], clean["eels"]["energies"][500])
        self.assertEqual(
            dd["eels"]["components"]["x"][501], clean["eels"]["components"]["x"][501]
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestUnreadableNumbers(unittest.TestCase):
    def test_total_dos_row(self):
        clean = PP.read_pdos(parsed("si_dos"))
        text = sample_text("si_dos")
        j = nth_row(text, "<total>", 0)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            pdos = PP.read_pdos(parsed("si_dos", text))
        self.assertTrue(math.isnan(pdos["energies"][0]))
        self.assertTrue(math.isnan(pdos["total"]["none"][0]))
        self.assertEqual(pdos["energies"][1:], clean["energies"][1:])
        self.assertEqual(pdos["total"]["none"][1:], clean["total"]["none"][1:])

    def test_partial_dos_row(self):
        clean = PP.read_pdos(parsed("si_dos"))
        text = sample_text("si_dos")
        j = nth_row(text, "<partial>", 3)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            pdos = PP.read_pdos(parsed("si_dos", text))
        first = pdos["projections"][0]
        self.assertTrue(math.isnan(first["none"][3]))
        self.assertEqual(first["none"][4:], clean["projections"][0]["none"][4:])

    def test_projection_row(self):
        clean = PP.read_projections(parsed("si_dos"))
        text = sample_text("si_dos")
        start = text.index("<projected>")
        j = nth_row(text, '<set comment="band 1">', 0, after=start)
        text = text[:j] + "<r> ********** " + text[j + 3 :]
        with self.assertLogs(level="WARNING"):
            proj = PP.read_projections(parsed("si_dos", text))
        self.assertEqual(proj["energies"], clean["energies"])
        self.assertTrue(all(math.isnan(w) for w in [proj["weights"][0][0][1]]))
        self.assertEqual(proj["weights"][0][1], clean["weights"][0][1])


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFatWeightsOnePass(unittest.TestCase):
    def test_identical_to_the_per_label_sums(self):
        for case in ("si_bands", "fe_dos", "au_soc_bands"):
            proj = PP.read_projections(parsed(case))
            for by in ("element", "atom", "element_l", "atom_l"):
                with self.subTest(case=case, by=by):
                    self.assertEqual(
                        PP.fat_weights(proj, by), old_fat_weights(proj, by)
                    )

    def test_many_labels(self):
        # 40 atoms x 3 l: the old per-label scan took labels x states per band.
        states = {}
        for atom in range(1, 41):
            for wfc, l_value in enumerate((0, 1, 2), start=1):
                states[len(states) + 1] = (atom, "Si", wfc, l_value)
        weights = [
            [{s: ((s * 7 + b * 3 + k) % 11) / 10 for s in states} for b in range(4)]
            for k in range(3)
        ]
        proj = {"states": states, "weights": weights}
        self.assertEqual(
            PP.fat_weights(proj, "atom_l"), old_fat_weights(proj, "atom_l")
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestModesMismatch(unittest.TestCase):
    def test_full_matrix_with_selective_dynamics(self):
        reference = PP.read_modes(parsed("sic_phonon_gamma"))
        parser = parsed("sic_phonon_gamma")
        parser.data["free_axes"] = [[True, True, True], [False, False, False]]
        data = PP.read_modes(parser)
        self.assertEqual(data["warning"], "")
        self.assertEqual(
            [m["vector"] for m in data["modes"]],
            [m["vector"] for m in reference["modes"]],
        )

    def test_mismatch_warns_and_attaches_nothing(self):
        parser = parsed("sic_phonon_gamma")
        parser.data["atoms"] = list(parser.data["atoms"]) + ["C"]
        parser.data["coords"] = list(parser.data["coords"]) + [[1.0, 1.0, 1.0]]
        with self.assertLogs(level="WARNING"):
            data = PP.read_modes(parser)
        self.assertIn("6 rows", data["warning"])
        self.assertIn("9 free coordinates", data["warning"])
        top = data["modes"][-1]
        self.assertAlmostEqual(top["cm1"], TO_CM1, places=2)  # frequencies stay
        self.assertNotIn("ir", top)
        self.assertTrue(all(c == 0 for atom in top["vector"] for c in atom))


W = gui_harness.load_isolated("postproc_windows")


def hub_for(case, text=None):
    return types.SimpleNamespace(
        parser=parsed(case, text), file_path=sample_path(case), postproc_windows=[]
    )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestEpsilonWindow(unittest.TestCase):
    def test_ionic_function_window_axis(self):
        dialog = W.EpsilonDialog(hub_for("sic_phonon_gamma"))
        headers, columns = dialog.table
        self.assertEqual(headers[0], PP.X_FREQUENCY)
        self.assertAlmostEqual(peak(columns[0], columns[2]), TO_CM1, delta=1.0)
        note = W.optics_note(PP.IONIC_NAME, dialog.variants[PP.IONIC_NAME])
        self.assertIn("2π THz", note)

    def test_loptics_window_axis(self):
        dialog = W.EpsilonDialog(hub_for("si_optics"))
        self.assertEqual(dialog.table[0][0], PP.X_ENERGY)


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestProjectedDOSZero(unittest.TestCase):
    """A non-SCF run's E-fermi is not the Fermi level: the zero of the other windows."""

    def _dialog(self, case):
        with gui_harness.qt_available():
            return W.PDOSDialog(hub_for(case))

    def test_insulator_is_zeroed_at_its_valence_band_maximum(self):
        dialog = self._dialog("si_bands")
        self.assertEqual(dialog.zero_label, "E_VBM")
        self.assertAlmostEqual(dialog.fermi, 5.8415, places=4)

    def test_metal_names_the_level_for_what_it_is(self):
        dialog = self._dialog("au_soc_bands")
        self.assertEqual(dialog.zero_label, W.NSCF_FERMI_NAME)
        self.assertIn("not the Fermi level", dialog.zero_note)

    def test_scf_run_keeps_its_fermi_energy(self):
        fermi = 5.0
        self.assertEqual(
            W.plot_zero({"fermi_energy_ev": fermi}, fermi), (fermi, "E_F", "")
        )


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFatBandsPath(unittest.TestCase):
    def test_path_jumps(self):
        # G -> X in 5 steps, then a jump to K -> G.
        line1 = [[0.1 * i, 0.0, 0.0] for i in range(6)]
        line2 = [[0.0, 0.5 - 0.1 * i, 0.5] for i in range(6)]
        kpoints = line1 + line2
        jumps = W.path_jumps(kpoints, 5e-5, True, None)
        self.assertEqual(jumps, {5})
        xs = W.path_distances(kpoints, jumps)
        self.assertAlmostEqual(xs[5], xs[6])  # no length across the jump
        self.assertAlmostEqual(xs[-1], 0.5 + 0.5)
        self.assertEqual(W.path_jumps(kpoints, 5e-5, True, set()), set())
        self.assertEqual(W.path_jumps(kpoints, 5e-5, True, {5}), {5})

    def test_jump_with_few_points_per_segment(self):
        # L-G-X-U|K-G of the sample at 4 points per segment: the jump is no longer
        # than the other steps, but the line-mode KPOINTS says where it is.
        path = os.path.join(SAMPLES, "si_fatbands_jump", "vasprun.xml")
        with open(path, encoding="latin-1") as f:
            root = ET.fromstring(f.read().partition("?>")[2])

        def thin(parent, tag):
            for i, element in enumerate(parent.findall(tag)):
                if i % 10 not in (0, 3, 6, 9):
                    parent.remove(element)

        for varray in root.find("kpoints").findall("varray"):
            thin(varray, "v")
        calc = root.findall("calculation")[-1]
        for where in ("eigenvalues", "projected/eigenvalues", "projected"):
            thin(calc.find(where + "/array/set").find("set"), "set")
        with open(os.path.join(os.path.dirname(path), "KPOINTS"), encoding="utf-8") as f:
            kpoints = f.read().replace("\n10\n", "\n4\n")
        with tempfile.TemporaryDirectory() as folder, gui_harness.qt_available():
            with open(os.path.join(folder, "KPOINTS"), "w", encoding="utf-8") as f:
                f.write(kpoints)
            hub = hub_for("si_fatbands_jump")
            hub.file_path = os.path.join(folder, "vasprun.xml")
            hub.parser = P.VASPParser()
            hub.parser.load_from_memory(
                ET.tostring(root, encoding="unicode"), hub.file_path
            )
            dialog = W.FatBandsDialog(hub)
        self.assertEqual(dialog.jumps, {11})
        self.assertAlmostEqual(dialog.table[1][0][-1], 2.319, places=3)

    def test_fat_bands_path_has_no_jump_for_si(self):
        with gui_harness.qt_available():
            dialog = W.FatBandsDialog(hub_for("si_bands"))
        self.assertEqual(dialog.jumps, set())
        self.assertEqual(dialog.table[1][0], W.path_distances(dialog.proj["kpoints"]))


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestWindowErrors(unittest.TestCase):
    def test_open_window_survives_any_reader_error(self):
        hub = hub_for("si_scf")
        boom = MagicMock(side_effect=TypeError("bad"))
        with (
            patch.dict(W.WINDOWS, {"pdos": boom}),
            patch.object(W, "QMessageBox") as box,
        ):
            with self.assertLogs(level="ERROR"):
                self.assertFalse(W.open_postproc_window(hub, "pdos"))
        box.warning.assert_called_once()

    def test_failed_build_discards_the_window(self):
        deleted = []

        class Broken(W.PlotDialog):
            def build(self, data):
                raise ZeroDivisionError("no")

            def deleteLater(self):  # noqa: N802
                deleted.append(self)

        with self.assertRaises(ZeroDivisionError):
            Broken(hub_for("si_scf"), "Broken", None)
        self.assertEqual(len(deleted), 1)

    def test_slot_failure_is_logged_and_reported(self):
        dialog = W.EpsilonDialog(hub_for("si_optics"))
        dialog.variants = None  # makes the redraw fail
        with (
            patch.object(W, "notify") as notify,
            self.assertLogs(level="ERROR") as logs,
        ):
            dialog.update_plot()
        notify.assert_called_once()
        self.assertTrue(
            re.search("Dielectric function window: redrawing", logs.output[0])
        )

    def test_export_with_nothing_drawn_says_so(self):
        dialog = W.EpsilonDialog(hub_for("si_optics"))
        dialog.table = ([], [])
        with patch.object(W, "QMessageBox") as box:
            dialog.export_csv()
        box.information.assert_called_once()


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestFermiWindowRegressions(unittest.TestCase):
    """Two spin Fermi energies and E_F = 0.0 eV axis labels in PDOS and Fat bands."""

    def test_pdos_two_fermi_energies_marks_both_channels(self):
        hub = hub_for("fe_scf")
        hub.parser.data["fermi_energy_ev"] = None
        hub.parser.data["fermi_energies_ev"] = [6.0, 5.5]
        with gui_harness.qt_available():
            dialog = W.PDOSDialog(hub)
        vlines = [
            l.get_xdata()[0]
            for l in dialog.ax.get_lines()
            if l.get_linestyle() == ":" and len(set(l.get_xdata())) == 1
        ]
        self.assertEqual(len(vlines), 2)
        self.assertAlmostEqual(max(vlines), 0.0, places=6)
        self.assertAlmostEqual(min(vlines), -0.5, places=6)
        self.assertEqual(dialog.ax.get_xlabel(), "E - E_F (eV)")

    def test_pdos_zero_fermi_keeps_shifted_axis_label(self):
        hub = hub_for("fe_scf")
        hub.parser.data["fermi_energy_ev"] = 0.0
        hub.parser.data["fermi_energies_ev"] = None
        with gui_harness.qt_available():
            dialog = W.PDOSDialog(hub)
        self.assertEqual(dialog.ax.get_xlabel(), "E - E_F (eV)")

    def test_fat_bands_two_fermi_shifts_selected_spin_channel(self):
        hub = hub_for("fe_scf")
        hub.parser.data["fermi_energy_ev"] = None
        hub.parser.data["fermi_energies_ev"] = [6.0, 5.5]
        with gui_harness.qt_available():
            dialog = W.FatBandsDialog(hub)
            self.assertEqual(dialog.ax.get_ylabel(), "E - E_F (eV)")
            dialog.combo_spin.setCurrentIndex(1)
            dialog.update_plot()
        # Spin down uses its own Fermi energy (5.5 eV) so its line stays at 0.0.
        hlines = [
            l.get_ydata()[0]
            for l in dialog.ax.get_lines()
            if l.get_linestyle() == ":" and len(set(l.get_ydata())) == 1
        ]
        self.assertEqual(hlines, [0.0])


def loaded(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    parser = P.VASPParser()
    with open(path, encoding="latin-1") as f:
        parser.load_from_memory(f.read(), path)
    return parser


class TestKpointsOptRun(unittest.TestCase):
    """fe_kpoints_opt writes the DOS and projections of its path before the mesh's."""

    def test_the_mesh_is_shown(self):
        parser = loaded("fe_kpoints_opt")
        self.assertEqual(parser.data["fermi_energy_ev"], 5.82293389)
        projections = PP.read_projections(parser)
        self.assertEqual(len(projections["energies"]), 2 * 29)
        self.assertEqual(len(parser.data["bands_kpoints_opt"]["kpoints"]), 24)
        # OUTCAR's total charge of the atom, which the path's weights cannot give.
        self.assertAlmostEqual(projections["charges"][0][2], 7.269, places=2)
        pdos = PP.read_pdos(parser)
        with open(os.path.join(SAMPLES, "fe_kpoints_opt", "DOSCAR"), encoding="utf-8") as f:
            rows = [line.split() for line in f.read().splitlines()[6:6 + len(pdos["energies"])]]
        for got, row in zip(pdos["total"]["up"], rows):
            self.assertAlmostEqual(got, float(row[1]), delta=1e-3)


class TestPartlyFixedAtoms(unittest.TestCase):
    """si_seldyn_phonon: atom 1 may move along x only, in a cell that is not orthogonal."""

    def test_the_displacement_was_cartesian(self):
        steps = loaded("si_seldyn_phonon").data["scan_steps"]
        moved = [b - a for a, b in zip(steps[0]["coords"][0], steps[1]["coords"][0])]
        for got, want in zip(moved, (0.015, 0.0, 0.0)):
            self.assertAlmostEqual(abs(got), want, places=6)

    def test_modes(self):
        modes = PP.read_modes(loaded("si_seldyn_phonon"))
        self.assertEqual(modes["warning"], "")
        self.assertEqual(len(modes["modes"]), 4)
        self.assertAlmostEqual(modes["modes"][0]["cm1"], -0.003631, places=5)
        self.assertAlmostEqual(modes["modes"][-1]["cm1"], 515.138, places=3)
        for mode in modes["modes"]:
            self.assertEqual(mode["vector"][0][1:], [0j, 0j])

    def test_the_fixed_components_of_the_force(self):
        parser = loaded("si_seldyn_phonon")
        # The displaced atom's force along x stays; y and z are fixed.
        record = parser.data["scan_steps"][3]["gradients"][0]
        force = parser.data["scan_steps"][3]["forces_ev_a"][0]
        self.assertEqual(record["fixed_axes"], ["y", "z"])
        self.assertEqual(record["vector"], [-force[0], 0.0, 0.0])


if __name__ == "__main__":
    unittest.main()
