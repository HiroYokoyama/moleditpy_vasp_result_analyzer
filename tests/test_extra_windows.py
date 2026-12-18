"""
tests/test_extra_windows.py

The windows for volumetric files, elastic constants and NEB runs, and how the
Post-processing window and the hub offer them.
"""

import csv
import os
import shutil
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

import pytest

pytest.importorskip("numpy")

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
from _parser_loader import load_standalone_parser
from _samples import SAMPLES, expanded

P = load_standalone_parser("vasp_extra_windows")
X = gui_harness.load_isolated("extra_windows")
PW = X.postproc_windows  # the copy the windows were built on


def hub_for(folder, name="vasprun.xml"):
    """A stand-in hub on the vasprun.xml (when there is one) of *folder*."""
    hub = MagicMock()
    path = os.path.join(folder, name)
    hub.file_path = path
    parser = P.VASPParser()
    if os.path.isfile(path) and name == "vasprun.xml":
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
    hub.parser = parser
    return hub


def no_figure(module):
    fig = MagicMock()
    fig.add_subplot.return_value.plot.return_value = [MagicMock()]
    return patch.object(module, "Figure", return_value=fig)


class TestVolumetricWindow(unittest.TestCase):
    def setUp(self):
        patcher = no_figure(PW)
        patcher.start()
        self.addCleanup(patcher.stop)

    def window(self, case):
        return X.VolumetricDialog(hub_for(expanded(case)))

    def test_charge(self):
        w = self.window("si_aeccar")
        self.assertEqual(
            [w.combo_file.itemText(i) for i in range(w.combo_file.count())],
            ["AECCAR0", "AECCAR2", "CHGCAR"],
        )
        w.combo_file.setCurrentIndex(2)
        w.load_selected()
        self.assertIn("Integral: 8.0000 electrons", w.lbl_info.text())
        self.assertTrue(w.btn_aeccar0.isEnabled())
        _headers, columns = w.table
        self.assertEqual(len(columns[0]), 32)

    def test_work_function(self):
        w = self.window("al111_slab_locpot")
        w.combo_file.setCurrentIndex(1)  # LOCPOT
        w.load_selected()
        text = w.lbl_info.text()
        self.assertIn("work function 4.040 eV (E-fermi 1.1336 eV)", text)
        self.assertNotIn("WARNING", text)
        self.assertFalse(w.btn_aeccar0.isEnabled())

    def test_unconverged_dipole_run_is_flagged(self):
        w = self.window("al111_slab_locpot_dipole")
        w.combo_file.setCurrentIndex(1)
        w.load_selected()
        text = w.lbl_info.text()
        self.assertIn("not flat in the vacuum", text)
        self.assertIn("SCF of this run did not converge", text)
        self.assertIn("dipole step", text)

    def test_locpot_of_another_run_has_no_fermi_level(self):
        folder = expanded("al111_slab_locpot")
        w = X.VolumetricDialog(
            hub_for(expanded("si_aeccar")), files=[os.path.join(folder, "LOCPOT")]
        )
        self.assertIn("no E-fermi of this run", w.lbl_info.text())

    def test_bulk_potential_has_no_vacuum(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "LOCPOT")
            with open(path, "w", encoding="utf-8") as f:
                f.write(
                    "Si\n1\n3 0 0\n0 3 0\n0 0 3\nSi\n1\nDirect\n0 0 0\n\n  1 1 4\n1 2 3 4\n"
                )
            w = X.VolumetricDialog(hub_for(tmp), files=[path])
        self.assertIn("No vacuum of 6 Å", w.lbl_info.text())

    def test_difference_and_bader_reference(self):
        w = self.window("h2o_dimer_ab")
        parts = [
            os.path.join(expanded(c), "CHGCAR") for c in ("h2o_dimer_a", "h2o_dimer_b")
        ]
        with patch.object(X.QFileDialog, "getOpenFileNames", return_value=(parts, "")):
            w.make_difference()
        self.assertEqual(w.combo_file.count(), 2)
        self.assertIn("h2o_dimer_a", w.combo_file.currentText())
        self.assertIn("Integral: 0.0000 electrons", w.lbl_info.text())
        a = self.window("si_aeccar")
        a.make_bader_reference()
        self.assertEqual(a.combo_file.currentText(), "AECCAR0 + AECCAR2")

    def test_difference_needs_a_charge_and_a_choice(self):
        w = self.window("si_elf")
        w.combo_file.setCurrentIndex(1)  # ELFCAR
        w.load_selected()
        with patch.object(X.QMessageBox, "information") as info:
            w.make_difference()
        info.assert_called_once()
        w.combo_file.setCurrentIndex(0)
        w.load_selected()
        with patch.object(X.QFileDialog, "getOpenFileNames", return_value=([], "")):
            w.make_difference()
        self.assertEqual(w.combo_file.count(), 2)

    def test_exports(self):
        w = self.window("si_aeccar")
        w.combo_file.setCurrentIndex(2)
        w.load_selected()
        with tempfile.TemporaryDirectory() as tmp:
            for method, name in (
                (w.export_cube, "x.cube"),
                (w.export_vasp, "CHGCAR_sum"),
            ):
                out = os.path.join(tmp, name)
                with (
                    patch.object(
                        X.QFileDialog, "getSaveFileName", return_value=(out, "")
                    ),
                    patch.object(X, "notify"),
                ):
                    method()
                self.assertTrue(os.path.getsize(out) > 1000, name)
            with patch.object(X.QFileDialog, "getSaveFileName", return_value=("", "")):
                w.export_cube()
            bad = os.path.join(tmp, "missing", "x.cube")
            with (
                patch.object(X.QFileDialog, "getSaveFileName", return_value=(bad, "")),
                patch.object(X.QMessageBox, "critical") as critical,
            ):
                w.export_cube()
            critical.assert_called_once()

    def test_no_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            w = X.VolumetricDialog(hub_for(tmp))
        self.assertIn("No volumetric file", w.lbl_info.text())

    def test_unreadable_file_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "CHGCAR")
            with open(path, "w", encoding="utf-8") as f:
                f.write("broken\n")
            hub = hub_for(tmp)
            with patch.object(PW, "notify") as note:
                X.VolumetricDialog(hub, files=[path])
            note.assert_called_once()


class TestElasticWindow(unittest.TestCase):
    def test_tables_and_csv(self):
        hub = hub_for(os.path.join(SAMPLES, "si_elastic"))
        w = X.ElasticDialog(hub)
        self.assertEqual(w.combo.count(), 3)
        self.assertEqual(w.matrix_table.item(0, 1).text(), "153.37")
        self.assertEqual(w.matrix_table.item(3, 4).text(), "74.86")
        rows = dict(X.moduli_rows(w.moduli))
        self.assertEqual(
            rows["Bulk modulus K (Voigt / Reuss / Hill)"],
            "89.08 GPa / 89.08 GPa / 89.08 GPa",
        )
        self.assertTrue(rows["Mechanically stable (Born)"].startswith("yes"))
        w.combo.setCurrentIndex(2)
        w.update_tables()
        with tempfile.TemporaryDirectory() as tmp:
            out = os.path.join(tmp, "e.csv")
            with (
                patch.object(X.QFileDialog, "getSaveFileName", return_value=(out, "")),
                patch.object(X, "notify"),
            ):
                w.export_csv()
            with open(out, encoding="utf-8") as f:
                rows = list(csv.reader(f))
        self.assertEqual(rows[0][0], "Total (clamped ions + ionic relaxation), GPa")
        self.assertEqual(len([r for r in rows if r and r[0] == "xx"]), 3)

    def test_without_total(self):
        with self.assertRaises(ValueError):
            X.ElasticDialog(hub_for(os.path.join(SAMPLES, "sic_phonon_gamma")))

    def test_unstable_text(self):
        m = X.elastic.moduli(
            [[1.0 if i == j else 0.0 for j in range(6)] for i in range(5)]
            + [[0, 0, 0, 0, 0, -1.0]]
        )
        rows = dict(X.moduli_rows(m))
        self.assertTrue(rows["Mechanically stable (Born)"].startswith("NO"))


class TestNEBWindow(unittest.TestCase):
    def setUp(self):
        patcher = no_figure(PW)
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_from_the_run_folder(self):
        hub = MagicMock()
        hub.file_path = ""
        w = X.NEBDialog(hub, directory=os.path.join(SAMPLES, "nh3_neb"))
        self.assertEqual(
            w.lbl_info.text(),
            "Forward barrier 0.2124 eV (image 03), reverse 0.2124 eV, reaction energy 0.0000 eV",
        )
        self.assertEqual(w.image_table.rowCount(), 7)
        w.spin.setValue(3)
        w.show_image()
        args = hub.load_structure_3d.call_args.kwargs["structure"]
        self.assertEqual(args[0], ["N", "H", "H", "H"])

    def test_from_an_image_file(self):
        hub = MagicMock()
        hub.file_path = os.path.join(SAMPLES, "nh3_neb", "02", "OUTCAR")
        w = X.NEBDialog(hub)
        self.assertEqual(len(w.neb["images"]), 7)

    def test_not_a_neb(self):
        hub = MagicMock()
        hub.file_path = os.path.join(SAMPLES, "si_scf", "vasprun.xml")
        with self.assertRaises(ValueError):
            X.NEBDialog(hub)

    def test_text_of_missing_and_unconverged(self):
        images = [
            {"folder": "00", "energy_ev": -1.0, "converged": True},
            {"folder": "01", "energy_ev": None, "converged": False},
            {"folder": "02", "energy_ev": -1.0, "converged": True},
        ]
        result = {
            "images": images,
            "forward_ev": 0.1,
            "reverse_ev": 0.1,
            "reaction_ev": 0.0,
            "from_curve": True,
            "top_coordinate": 0.5,
            "top_image": "00",
        }
        text = X.barrier_text(result)
        self.assertIn("curve's maximum at 0.500 Å", text)
        self.assertIn("No energy for image(s) 01", text)
        self.assertIn("Not converged: image(s) 01", text)
        self.assertEqual(
            X.barrier_text({"forward_ev": None}), "No energies to give a barrier."
        )

    def test_image_without_structure(self):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copytree(os.path.join(SAMPLES, "nh3_neb"), os.path.join(tmp, "neb"))
            for name in ("POSCAR", "CONTCAR"):
                os.remove(os.path.join(tmp, "neb", "03", name))
            hub = MagicMock()
            hub.file_path = ""
            w = X.NEBDialog(hub, directory=os.path.join(tmp, "neb"))
            w.spin.setValue(3)
            with patch.object(X, "notify") as note:
                w.show_image()
            note.assert_called_once()


class TestOffered(unittest.TestCase):
    def test_postproc_list_holds_the_extras(self):
        self.assertIs(PW.WINDOWS["neb"], X.NEBDialog)
        hub = hub_for(os.path.join(SAMPLES, "si_elastic"))
        w = PW.PostProcessingDialog(hub)
        titles = [w.list.item(i).text() for i in range(w.list.count())]
        self.assertIn("Elastic constants (IBRION 6, ISIF 3)", titles)

    def test_available_on_the_hub(self):
        hub = MagicMock()
        hub.file_path = ""
        self.assertEqual(X.available(hub), [])
        self.assertEqual(X.outcar_beside(hub), "")


class TestHubOpensNebFolders(unittest.TestCase):
    def test_directory_of_a_neb_run_opens_the_neb_window(self):
        G = gui_harness.load_isolated("gui")
        hub = MagicMock()
        G.VASPResultAnalyzerDialog._open_directory_path(
            hub, os.path.join(SAMPLES, "nh3_neb")
        )
        hub.show_neb.assert_called_once_with(os.path.join(SAMPLES, "nh3_neb"))
        hub.load_file.assert_not_called()

    def test_show_neb_opens_the_window_for_that_folder(self):
        G = gui_harness.load_isolated("gui")
        hub = MagicMock()
        fake = MagicMock()
        package = G.__name__.rsplit(".", 1)[0]
        with patch.dict(sys.modules, {package + ".postproc_windows": fake}):
            G.VASPResultAnalyzerDialog.show_neb(hub, "/runs/neb")
        fake.open_postproc_window.assert_called_once_with(
            hub, "neb", directory="/runs/neb"
        )
