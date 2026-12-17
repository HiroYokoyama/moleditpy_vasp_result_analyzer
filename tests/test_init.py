"""
tests/test_init.py

Plugin metadata, what initialize() registers, and how the openers tell a
vasprun.xml from other .xml files. PySide6 is stubbed: the Qt windows
themselves are tested elsewhere.
"""

import importlib.util
import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

_SRC_DIR = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))
import gui_harness  # noqa: E402
import synthetic  # noqa: E402

_QT_KEYS = ("PySide6", "PySide6.QtWidgets")
_MISSING = object()


def _qt_stubs():
    """Minimal PySide6 stand-ins for importing __init__.py."""
    pyside6 = types.ModuleType("PySide6")
    pyside6.__path__ = []
    widgets = types.ModuleType("PySide6.QtWidgets")
    widgets.QMessageBox = MagicMock()
    widgets.QApplication = MagicMock()
    pyside6.QtWidgets = widgets
    return {"PySide6": pyside6, "PySide6.QtWidgets": widgets}


def _load_init_module():
    """Load the package's __init__.py without its Qt windows or a leftover stub.

    It runs as the ``__init__`` of a throwaway package whose ``__path__`` is
    the real source directory, so its relative imports resolve without
    executing the real package, and the PySide6 stubs are taken out again.
    """
    pkg_dir = os.path.join(_SRC_DIR, "vasp_result_analyzer")
    pkg_name = "_vasp_init_under_test"
    pkg = types.ModuleType(pkg_name)
    pkg.__path__ = [pkg_dir]
    saved = {k: sys.modules.get(k, _MISSING) for k in _QT_KEYS}
    sys.modules.update(_qt_stubs())
    sys.modules[pkg_name] = pkg
    try:
        spec = importlib.util.spec_from_file_location(
            f"{pkg_name}.__init__", os.path.join(pkg_dir, "__init__.py")
        )
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
    finally:
        for k, v in saved.items():
            if v is _MISSING:
                sys.modules.pop(k, None)
            else:
                sys.modules[k] = v
    return mod


M = _load_init_module()


class StubContext:
    """The PluginContext calls initialize() makes."""

    def __init__(self, version="5.3.0"):
        self.moleditpy_version = version
        self.openers = {}
        self.drop_handlers = []
        self.reset_handlers = []
        self.menu_actions = {}

    def register_file_opener(self, ext, callback, priority=0):
        self.openers[ext] = (callback, priority)

    def register_drop_handler(self, callback, priority=0):
        self.drop_handlers.append((callback, priority))

    def register_document_reset_handler(self, callback):
        self.reset_handlers.append(callback)

    def add_menu_action(self, path, callback):
        self.menu_actions[path] = callback


def _write(text, suffix=".out"):
    handle = tempfile.NamedTemporaryFile(
        "w", suffix=suffix, delete=False, encoding="utf-8"
    )
    handle.write(text)
    handle.close()
    return handle.name


class TestMetadata(unittest.TestCase):
    def test_metadata(self):
        self.assertEqual(M.PLUGIN_NAME, "VASP Result Analyzer")
        self.assertRegex(M.PLUGIN_VERSION, r"^\d+\.\d+\.\d+$")
        self.assertEqual(M.PLUGIN_AUTHOR, "HiroYokoyama")
        self.assertEqual(M.PLUGIN_LICENSE, "LGPL-3.0-or-later")

    def test_description_is_not_marked_under_development(self):
        # Released as 0.3.0 once real VASP outputs had checked every window.
        self.assertNotIn("Under dev", M.PLUGIN_DESCRIPTION)


class TestDetection(unittest.TestCase):
    def test_every_synthetic_file_is_recognised(self):
        for name in synthetic.FILES:
            self.assertTrue(M.is_vasp_output(synthetic.path(name)), name)

    def test_other_xml_is_not_ours(self):
        for text in (
            '<?xml version="1.0"?>\n<project><name>x</name></project>\n',
            '<?xml version="1.0"?>\n<modeling>\n <generator>\n'
            '  <i name="program" type="string">other </i>\n',
            " Entering Gaussian System, Link 0=g16\n",
            "",
        ):
            path = _write(text, ".xml")
            self.addCleanup(os.remove, path)
            self.assertFalse(M.is_vasp_output(path))

    def test_sibling_files_stand_for_the_vasprun_beside_them(self):
        directory = synthetic.directory()
        outcar = os.path.join(directory, "OUTCAR")
        self.assertIsNone(M.vasprun_for(outcar))  # no vasprun.xml there
        with tempfile.TemporaryDirectory() as tmp:
            vasprun = os.path.join(tmp, "vasprun.xml")
            with open(vasprun, "w", encoding="utf-8") as f:
                f.write(synthetic.text("si_scf.xml"))
            self.assertEqual(M.vasprun_for(os.path.join(tmp, "OUTCAR")), vasprun)
            self.assertEqual(M.vasprun_for(os.path.join(tmp, "OSZICAR")), vasprun)
        self.assertEqual(M.vasprun_for("run/vasprun.xml"), "run/vasprun.xml")


class TestInitialize(unittest.TestCase):
    def setUp(self):
        self.ctx = StubContext()
        M.initialize(self.ctx)

    def test_openers_and_priority(self):
        self.assertEqual(set(self.ctx.openers), {".xml"})
        for _callback, priority in self.ctx.openers.values():
            self.assertEqual(priority, 110)
        self.assertEqual(len(self.ctx.drop_handlers), 1)
        self.assertEqual(len(self.ctx.reset_handlers), 1)
        self.assertIn(
            "Extensions/VASP Result Analyzer", self.ctx.menu_actions
        )

    def test_opener_declines_someone_elses_file(self):
        path = _write('<?xml version="1.0"?>\n<project/>\n', ".xml")
        self.addCleanup(os.remove, path)
        callback = self.ctx.openers[".xml"][0]
        with patch.object(M, "_open_vasp_file") as opened:
            self.assertIs(callback(path), False)
        opened.assert_not_called()

    def test_opener_raises_on_a_host_that_cannot_decline(self):
        ctx = StubContext(version="5.1.0")
        M.initialize(ctx)
        path = _write("not ours\n", ".xml")
        self.addCleanup(os.remove, path)
        with self.assertRaises(ValueError):
            ctx.openers[".xml"][0](path)

    def test_opener_opens_a_vasprun(self):
        path = synthetic.path("si_scf.xml")
        with patch.object(M, "_open_vasp_file") as opened:
            self.assertIsNot(self.ctx.openers[".xml"][0](path), False)
        opened.assert_called_once_with(path, self.ctx)

    def test_drop_handler(self):
        handler = self.ctx.drop_handlers[0][0]
        other = _write(" Entering Gaussian System\n")
        self.addCleanup(os.remove, other)
        with patch.object(M, "_open_vasp_file") as opened:
            self.assertFalse(handler(other))
            self.assertFalse(handler(os.path.join(synthetic.directory(), "INCAR")))
            self.assertTrue(handler(synthetic.path("si_scf.xml")))
        self.assertEqual(opened.call_count, 1)

    def test_drop_handler_survives_an_unreadable_file(self):
        handler = self.ctx.drop_handlers[0][0]
        self.assertFalse(handler(os.path.join(synthetic.directory(), "missing.xml")))

    def test_run_without_initialize_does_nothing(self):
        saved = M._context
        M._context = None
        try:
            self.assertIsNone(M.run(None))
        finally:
            M._context = saved


class TestCanDecline(unittest.TestCase):
    def test_versions(self):
        self.assertTrue(
            M._can_decline(types.SimpleNamespace(moleditpy_version="5.2.0"))
        )
        self.assertTrue(M._can_decline(types.SimpleNamespace(moleditpy_version="6.0")))
        self.assertFalse(
            M._can_decline(types.SimpleNamespace(moleditpy_version="5.1.9"))
        )
        self.assertFalse(M._can_decline(types.SimpleNamespace()))
        self.assertFalse(M._can_decline(types.SimpleNamespace(moleditpy_version="dev")))



class TestDocumentReset(unittest.TestCase):
    """File->New closes the analyzer."""

    def test_reset_closes_the_analyzer(self):
        window = MagicMock()
        ctx = MagicMock()
        ctx.get_window.return_value = window
        M._on_document_reset(ctx)
        window.close.assert_called_once()


class TestNoQtStubLeft(unittest.TestCase):
    def test_loading_init_leaves_sys_modules_as_it_was(self):
        before = {k: sys.modules.get(k) for k in _QT_KEYS}
        _load_init_module()
        self.assertEqual({k: sys.modules.get(k) for k in _QT_KEYS}, before)

    def test_gui_harness_restores_pyside6(self):
        keys = ("PySide6", "PySide6.QtWidgets", "PySide6.QtCore", "PySide6.QtGui")
        saved = {k: sys.modules.pop(k) for k in keys if k in sys.modules}
        try:
            gui_harness.load_isolated("detect")
            self.assertEqual([k for k in keys if k in sys.modules], [])
        finally:
            sys.modules.update(saved)

    def test_init_runs_as_its_own_package(self):
        self.assertEqual(M.__package__, M.__spec__.parent)


if __name__ == "__main__":
    unittest.main()
