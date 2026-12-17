"""
tests/test_gui_audit_open.py

The host's file opener and drop handler: a file that fails to parse is
reported to the user, and a failed, cancelled or refused open is reported to
the host as not opened (False from 5.2 on, an exception before).
"""

import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from test_init import M, StubContext

# Relative imports in the loaded __init__ resolve against its own package.
_PKG = M.__package__


def _loading(result=None, error=None):
    """A stand-in loading module whose load_vasp_parser returns or raises."""
    module = types.ModuleType(f"{_PKG}.loading")
    module.load_vasp_parser = MagicMock(return_value=result, side_effect=error)
    module.LoadBusy = _LoadBusy
    return module


class _LoadBusy(RuntimeError):
    """Stands in for loading.LoadBusy."""


def _gui(window):
    module = types.ModuleType(f"{_PKG}.gui")
    module.VASPResultAnalyzerDialog = MagicMock(return_value=window)
    return module


class _OpenCase(unittest.TestCase):
    version = "5.3.0"

    def setUp(self):
        self.ctx = StubContext(version=self.version)
        self.ctx.get_main_window = MagicMock()
        self.ctx.get_window = MagicMock(return_value=None)
        self.ctx.register_window = MagicMock()
        M.initialize(self.ctx)
        self.opener = self.ctx.openers[".xml"][0]
        self.drop = self.ctx.drop_handlers[0][0]
        self.path = synthetic.path("si_scf.xml")

    def modules(self, loading, window=None):
        utils = types.ModuleType(f"{_PKG}.utils")
        utils.sync_main_window_file = MagicMock()
        return patch.dict(
            sys.modules,
            {
                f"{_PKG}.loading": loading,
                f"{_PKG}.utils": utils,
                f"{_PKG}.gui": _gui(window or MagicMock()),
            },
        )


class TestOpener(_OpenCase):
    def test_parser_exception_is_shown_and_not_opened(self):
        # A vasprun.xml cut inside a <v> row raised IndexError out of the opener.
        loading = _loading(error=IndexError("list index out of range"))
        with self.modules(loading), patch.object(M, "QMessageBox") as box, self.assertLogs(
            level="ERROR"
        ):
            self.assertIs(self.opener(self.path), False)
        box.critical.assert_called_once()
        self.assertIn("list index out of range", box.critical.call_args[0][2])

    def test_memory_error_is_shown(self):
        loading = _loading(error=MemoryError())
        with self.modules(loading), patch.object(M, "QMessageBox") as box, self.assertLogs(
            level="ERROR"
        ):
            self.assertIs(self.opener(self.path), False)
        box.critical.assert_called_once()

    def test_open_during_another_load_is_refused_politely(self):
        busy = _LoadBusy("Another vasprun.xml is still loading")
        with self.modules(_loading(error=busy)), patch.object(M, "QMessageBox") as box:
            with self.assertLogs(level="WARNING"):
                self.assertIs(self.opener(self.path), False)
        box.critical.assert_not_called()
        self.assertIn("still loading", box.information.call_args[0][2])

    def test_cancelled_load_is_not_opened(self):
        with self.modules(_loading(result=None)), patch.object(M, "QMessageBox") as box:
            self.assertIs(self.opener(self.path), False)
        box.critical.assert_not_called()

    def test_refused_close_is_not_opened(self):
        old = MagicMock()
        old.close.return_value = False
        self.ctx.get_window.return_value = old
        with self.modules(_loading(result=MagicMock())):
            self.assertIs(self.opener(self.path), False)
        self.ctx.register_window.assert_not_called()

    def test_success_is_true(self):
        window = MagicMock()
        window.load_structure_3d.return_value = True
        with self.modules(_loading(result=MagicMock()), window):
            self.assertIs(self.opener(self.path), True)
        self.ctx.register_window.assert_called_once_with("analyzer", window)
        window.warn_not_drawn.assert_not_called()

    def test_structure_not_drawn_is_warned(self):
        window = MagicMock()
        window.load_structure_3d.return_value = False
        with self.modules(_loading(result=MagicMock()), window):
            self.assertIs(self.opener(self.path), True)
        window.warn_not_drawn.assert_called_once()

    def test_directory_named_xml_is_declined(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = os.path.join(tmp, "run.xml")
            os.mkdir(folder)
            with patch.object(M, "QMessageBox") as box:
                self.assertIs(self.opener(folder), False)
        box.critical.assert_not_called()

    def test_drop_of_unparsable_file_is_reported_and_not_handled(self):
        loading = _loading(error=IndexError("list index out of range"))
        with self.modules(loading), patch.object(M, "QMessageBox") as box, self.assertLogs(
            level="ERROR"
        ):
            self.assertIs(self.drop(self.path), False)
        box.critical.assert_called_once()

    def test_drop_success(self):
        window = MagicMock()
        window.load_structure_3d.return_value = True
        with self.modules(_loading(result=MagicMock()), window):
            self.assertIs(self.drop(self.path), True)


class TestOpenerOnAnOldHost(_OpenCase):
    """MoleditPy before 5.2 takes any return value as handled; only raising passes."""

    version = "5.1.0"

    def test_failed_open_raises(self):
        loading = _loading(error=IndexError("list index out of range"))
        with self.modules(loading), patch.object(M, "QMessageBox"), self.assertLogs(
            level="ERROR"
        ), self.assertRaises(ValueError):
            self.opener(self.path)

    def test_cancelled_open_raises(self):
        with self.modules(_loading(result=None)), self.assertRaises(ValueError):
            self.opener(self.path)


class TestSiblingNames(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        names = ["vasprun.xml", "vasprun.xml.relax1", "OUTCAR", "OUTCAR.relax1",
                 "OUTCAR.relax2", "DOSCAR.lobster", "CONTCAR.vasp", "POSCAR"]
        for name in names:
            with open(os.path.join(self.dir, name), "w", encoding="utf-8") as f:
                f.write(synthetic.text("si_scf.xml") if name.startswith("vasprun") else "")

    def target(self, name):
        found = M.vasprun_for(os.path.join(self.dir, name))
        return os.path.basename(found) if found else None

    def test_mapping(self):
        self.assertEqual(self.target("OUTCAR"), "vasprun.xml")
        # custodian's first relaxation has its own vasprun.xml.relax1
        self.assertEqual(self.target("OUTCAR.relax1"), "vasprun.xml.relax1")
        # no vasprun.xml.relax2: not the final run's vasprun.xml either
        self.assertIsNone(self.target("OUTCAR.relax2"))
        # other programs' files in a VASP folder are left to their own handlers
        self.assertIsNone(self.target("DOSCAR.lobster"))
        self.assertIsNone(self.target("CONTCAR.vasp"))
        self.assertEqual(self.target("POSCAR"), "POSCAR")

    def test_drop_opens_the_matching_copy(self):
        ctx = StubContext()
        M.initialize(ctx)
        drop = ctx.drop_handlers[0][0]
        with patch.object(M, "_open_vasp_file", return_value=True) as opened:
            self.assertTrue(drop(os.path.join(self.dir, "OUTCAR.relax1")))
            self.assertFalse(drop(os.path.join(self.dir, "DOSCAR.lobster")))
            self.assertTrue(drop(os.path.join(self.dir, "vasprun.xml.relax1")))
        self.assertEqual(
            [os.path.basename(c.args[0]) for c in opened.call_args_list],
            ["vasprun.xml.relax1", "vasprun.xml.relax1"],
        )


if __name__ == "__main__":
    unittest.main()
