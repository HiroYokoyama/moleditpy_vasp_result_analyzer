"""The plugin's windows driven under real PySide6, on every sample run.

Local only: CI runs tests/ with PySide6 stubbed out, and pytest.ini's
testpaths keeps this folder out of that run. Run it with

    python run_tests.py tests_qt -v

run_tests.py turns off pytest's plugin autoload: pytest-qt would otherwise
load its own Qt binding first (PyQt6 if QT_API says so), and matplotlib draws
with whichever binding is loaded, which a PySide6 window then rejects.

It needs PySide6, matplotlib, Pillow and numpy (RDKit for the molecule),
and runs offscreen. Only MoleditPy's main window and 3D plotter are
stand-ins: the dialogs, the worker-thread load, the progress dialog and its
Cancel button are the real ones.
"""

import os
import sys
import tempfile
import threading
from unittest.mock import MagicMock

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# matplotlib must draw with the binding the dialogs use.
os.environ["QT_API"] = "pyside6"
_OTHER = [m for m in ("PyQt6", "PyQt5", "PySide2") if m + ".QtCore" in sys.modules]
if _OTHER:
    pytest.fail(
        f"{_OTHER[0]} was loaded before these tests (by pytest-qt?); "
        "run them with: python run_tests.py tests_qt",
        pytrace=False,
    )
pytest.importorskip("PySide6.QtWidgets")
np = pytest.importorskip("numpy")
pytest.importorskip("matplotlib")
pytest.importorskip("PIL")

import shiboken6
from PySide6.QtCore import QEvent, Qt, QTimer
from PySide6.QtGui import QColor, QPalette
from PySide6.QtTest import QTest
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFileDialog,
    QMainWindow,
    QMessageBox,
    QProgressDialog,
    QPushButton,
)

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

import vasp_result_analyzer as V
from vasp_result_analyzer import loading
from vasp_result_analyzer import postproc_windows as PW

SAMPLES = os.path.join(ROOT, "tests", "sample_outputs")
CASES = sorted(
    d
    for d in os.listdir(SAMPLES)
    if os.path.isfile(os.path.join(SAMPLES, d, "vasprun.xml"))
)
SUB_WINDOWS = (
    "show_scf_trace",
    "show_trajectory",
    "show_forces",
    "show_bands",
    "show_properties",
    "show_dos",
    "show_postproc",
)
POSTPROC = (
    ("si_bands", "pdos"),
    ("si_bands", "fatbands"),
    ("fe_dos", "pdos"),
    ("si_fatbands_jump", "fatbands"),
    ("sic_phonon_gamma", "modes"),
    ("sic_phonon_gamma", "optics"),
    ("sio2_quartz_dfpt", "modes"),
    ("sio2_quartz_dfpt", "optics"),
    ("si_optics", "optics"),
    ("si_chi_inverse", "optics"),
    ("au_soc_bands", "pdos"),
    ("au_soc_bands", "fatbands"),
)


def sample(case):
    return os.path.join(SAMPLES, case, "vasprun.xml")


def flush():
    """Deliver pending events and deleteLater()s."""
    for _ in range(3):
        QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        QApplication.processEvents()


class MainWindow(QMainWindow):
    """A real QMainWindow; MoleditPy's own attributes are stand-ins."""

    def __init__(self):
        super().__init__()
        self.plotter = MagicMock()
        self.plotter.screenshot.side_effect = lambda **kw: np.zeros(
            (40, 60, 3), dtype=np.uint8
        )

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        value = MagicMock(name=name)
        object.__setattr__(self, name, value)
        return value


@pytest.fixture(scope="module")
def host():
    """The application, a main window and a PluginContext stand-in."""
    app = QApplication.instance() or QApplication([])
    boxes = []
    saved = {}

    def box(kind):
        def show(*args, **_kwargs):
            boxes.append((kind, str(args[2] if len(args) > 2 else args)))
            return QMessageBox.StandardButton.Ok

        return staticmethod(show)

    for kind in ("information", "warning", "critical", "question"):
        saved[kind] = getattr(QMessageBox, kind)
        setattr(QMessageBox, kind, box(kind))

    mw = MainWindow()
    mw.show()
    registry = {}
    context = MagicMock()
    context.get_main_window.return_value = mw
    context.get_window.side_effect = registry.get
    context.register_window.side_effect = registry.__setitem__
    context.plotter = mw.plotter
    yield app, mw, context, registry, boxes
    for win in list(registry.values()):
        if win is not None and shiboken6.isValid(win):
            win.close()
    mw.close()
    flush()
    for kind, original in saved.items():
        setattr(QMessageBox, kind, original)


def open_case(host, case):
    _app, _mw, context, registry, boxes = host
    boxes.clear()
    assert V._open_vasp_file(sample(case), context), boxes
    hub = registry["analyzer"]
    assert hub.isVisible()
    return hub


def no_loader_left():
    return not any(t.name == "vasprun-load" for t in threading.enumerate()) and (
        not loading.loading_in_progress()
    )


@pytest.mark.parametrize("case", CASES)
def test_every_window_opens_and_is_freed(host, case):
    boxes = host[4]
    hub = open_case(host, case)
    assert not [b for b in boxes if b[0] == "critical"]
    assert no_loader_left()
    for name in SUB_WINDOWS:
        boxes.clear()
        getattr(hub, name)()
        flush()
        assert not [b for b in boxes if b[0] == "critical"], (name, boxes)
    opened = [w for w in hub.findChildren(QDialog) if w.isVisible()]
    for w in opened:
        w.close()
    flush()
    alive = [type(w).__name__ for w in opened if shiboken6.isValid(w)]
    assert not alive, f"closed windows still alive: {alive}"


@pytest.mark.parametrize(("case", "kind"), POSTPROC)
def test_postproc_window_opens_and_is_freed(host, case, kind):
    boxes = host[4]
    hub = open_case(host, case)
    boxes.clear()
    assert PW.open_postproc_window(hub, kind), boxes
    flush()
    assert not boxes
    window = hub.postproc_windows[-1]
    window.close()
    flush()
    assert not shiboken6.isValid(window)


def test_esc_closes_the_modes_window(host):
    hub = open_case(host, "sic_phonon_gamma")
    assert PW.open_postproc_window(hub, "modes")
    modes = hub.postproc_windows[-1]
    modes.activateWindow()
    QTest.keyClick(modes, Qt.Key.Key_Escape)
    flush()
    assert not shiboken6.isValid(modes) or not modes.isVisible()


def test_save_gif_samples_a_long_md_run(host, monkeypatch):
    mw = host[1]
    boxes = host[4]
    hub = open_case(host, "si_md_long")
    hub.show_trajectory()
    flush()
    traj = hub.traj_dlg
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "md.gif")
        monkeypatch.setattr(QDialog, "exec", lambda self: QDialog.DialogCode.Accepted)
        monkeypatch.setattr(
            QFileDialog, "getSaveFileName", staticmethod(lambda *a, **k: (out, ""))
        )
        mw.plotter.screenshot.reset_mock()
        boxes.clear()
        traj.save_gif()
        flush()
        assert os.path.getsize(out) > 0, boxes
    # 510 ionic steps: every second step, 256 frames.
    assert mw.plotter.screenshot.call_count == 256


@pytest.fixture(scope="module")
def big_vasprun():
    """si_md_long repeated: about 30 MB and 8160 steps, slow enough to cancel."""
    with open(sample("si_md_long"), encoding="latin-1") as f:
        text = f.read()
    head, rest = text.split("<calculation>", 1)
    body, tail = ("<calculation>" + rest).rsplit("</calculation>", 1)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "vasprun.xml")
        with open(path, "w", encoding="latin-1") as f:
            f.write(head + (body + "</calculation>\n") * 16 + tail)
        yield path


def press_cancel_when_shown(press):
    """Press the progress dialog's Cancel once it is on screen."""

    def poll():
        for w in QApplication.topLevelWidgets():
            if isinstance(w, QProgressDialog) and w.isVisible():
                press(w)
                return
        QTimer.singleShot(20, poll)

    QTimer.singleShot(0, poll)


@pytest.mark.parametrize("how", ["button", "escape"])
def test_cancel_stops_the_load(host, big_vasprun, how):
    _app, _mw, context, registry, _boxes = host
    before = registry.get("analyzer")
    if how == "button":
        press_cancel_when_shown(
            lambda w: QTest.mouseClick(
                w.findChild(QPushButton), Qt.MouseButton.LeftButton
            )
        )
    else:

        def press_escape(w):
            # Offscreen has no window manager to activate a new modal dialog,
            # as a desktop does; Esc only reaches the active window.
            w.activateWindow()
            QApplication.processEvents()
            QTest.keyClick(w, Qt.Key.Key_Escape)

        press_cancel_when_shown(press_escape)
    assert V._open_vasp_file(big_vasprun, context) is False
    assert registry.get("analyzer") is before
    assert no_loader_left()


def test_a_second_open_during_a_load_is_refused(host, big_vasprun):
    _app, _mw, context, _registry, boxes = host
    boxes.clear()
    nested = {}

    def open_again():
        nested["result"] = V._open_vasp_file(sample("si_scf"), context)

    QTimer.singleShot(150, open_again)
    assert V._open_vasp_file(big_vasprun, context)
    assert nested["result"] is False
    assert any("still loading" in text.lower() for _kind, text in boxes), boxes
    assert len(host[3]["analyzer"].parser.data["scan_steps"]) == 8160
    assert no_loader_left()


def test_file_new_closes_the_analyzer(host):
    hub = open_case(host, "si_scf")
    hub.show_properties()
    flush()
    V._on_document_reset(host[2])
    flush()
    assert not shiboken6.isValid(hub) or not hub.isVisible()


def drawn(host):
    """How often the 3D view was drawn, and the x of the last structure's atoms."""
    calls = host[2].draw_molecule_3d.call_args_list
    mol = calls[-1][0][0] if calls else None
    if mol is None:
        return len(calls), None
    conf = mol.GetConformer()
    return len(calls), [
        round(conf.GetAtomPosition(i).x, 6) for i in range(mol.GetNumAtoms())
    ]


def xs(structure_coords):
    return [round(row[0], 6) for row in structure_coords]


@pytest.mark.parametrize("window", ["modes", "neb", "show_trajectory", "show_forces"])
def test_file_new_does_not_draw_the_old_structure(host, window):
    hub = open_case(host, "sic_phonon_gamma" if window == "modes" else "si_relax")
    if window == "neb":
        assert PW.open_postproc_window(hub, "neb", directory=os.path.join(SAMPLES, "nh3_neb"))
        hub.postproc_windows[-1].show_image()
    elif window == "modes":
        assert PW.open_postproc_window(hub, "modes")
    else:
        getattr(hub, window)()
    flush()
    before = drawn(host)[0]
    V._on_document_reset(host[2])
    flush()
    assert drawn(host)[0] == before
    assert host[3].get("analyzer") is None


def test_closing_the_neb_window_puts_the_structure_back(host):
    hub = open_case(host, "si_relax")
    assert PW.open_postproc_window(hub, "neb", directory=os.path.join(SAMPLES, "nh3_neb"))
    window = hub.postproc_windows[-1]
    window.show_image()
    assert len(drawn(host)[1]) == 4
    window.close()
    flush()
    assert drawn(host)[1] == xs(hub.parser.data["coords"])


def test_the_threshold_graph_stays_closed_on_reload(host):
    hub = open_case(host, "si_relax")
    hub.show_scf_trace()
    hub.show_forces()
    flush()
    forces = hub.forces_dlg
    forces.show_convergence_graph()
    graph = forces.graph_dlg
    flush()
    forces.reload_data()
    flush()
    assert shiboken6.isValid(forces) and forces.isVisible()
    assert hub.scf_dlg is None
    assert not shiboken6.isValid(graph) and forces.graph_dlg.isVisible()
    forces.graph_dlg.close()
    flush()
    assert forces.graph_dlg is None
    forces.reload_data()
    flush()
    assert forces.graph_dlg is None
    assert forces.traj_slider.value() == len(hub.parser.data["scan_steps"])


@pytest.mark.parametrize("window", ["show_trajectory", "show_forces"])
def test_attach_cell_keeps_the_step_shown(host, window):
    hub = open_case(host, "si_md")
    getattr(hub, window)()
    flush()
    dlg = hub.traj_dlg or hub.forces_dlg
    slider = dlg.slider if hub.traj_dlg else dlg.traj_slider
    slider.setValue(5)
    flush()
    step = drawn(host)[1]
    assert step != xs(hub.parser.data["coords"])
    old = hub.attach_cell
    try:
        for state in (not old, old):
            count = drawn(host)[0]
            hub._toggle_attach_cell(state)
            flush()
            assert drawn(host)[0] > count and drawn(host)[1] == step
            assert slider.value() == 5
    finally:
        hub._toggle_attach_cell(old)
    dlg.close()
    flush()
    hub._toggle_attach_cell(old)
    assert drawn(host)[1] == xs(hub.parser.data["coords"])


def test_an_unreadable_grid_shows_nothing(host, tmp_path):
    import gzip
    import shutil

    folder = tmp_path / "run"
    shutil.copytree(os.path.join(SAMPLES, "si_scf"), folder)
    with gzip.open(os.path.join(SAMPLES, "si_elf", "CHGCAR.gz")) as f:
        (folder / "CHGCAR").write_bytes(f.read())
    (folder / "LOCPOT").write_text("cut short\n")
    boxes = host[4]
    assert V._open_vasp_file(str(folder / "vasprun.xml"), host[2])
    hub = host[3]["analyzer"]
    boxes.clear()
    assert PW.open_postproc_window(hub, "volumetric")
    window = hub.postproc_windows[-1]
    assert window.vol is not None and window.figure.axes and not boxes
    window.combo_file.setCurrentIndex(window.combo_file.findText("LOCPOT"))
    flush()
    assert window.vol is None and window.combo_block.count() == 0
    assert "could not be read" in window.lbl_info.text()
    assert not any(ax.lines for ax in window.figure.axes)
    window.combo_file.setCurrentIndex(window.combo_file.findText("CHGCAR"))
    flush()
    assert window.vol is not None and any(ax.lines for ax in window.figure.axes)
    window.close()
    flush()


def test_the_md_window_has_the_light_theme_of_the_others(host):
    app = host[0]
    old = app.palette()
    app.setPalette(QPalette(QColor("#202020")))
    try:
        hub = open_case(host, "si_md")
        hub.show_trajectory()
        hub.show_scf_trace()
        flush()
        colours = [
            w.grab().toImage().pixelColor(3, 3).lightness()
            for w in (hub, hub.scf_dlg, hub.traj_dlg)
        ]
        assert min(colours) > 200, colours
    finally:
        app.setPalette(old)


def test_a_load_that_fails_keeps_the_windows(host, monkeypatch):
    from vasp_result_analyzer import gui

    hub = open_case(host, "si_md")
    hub.show_trajectory()
    flush()
    before = drawn(host)[0]
    monkeypatch.setattr(gui, "load_vasp_parser", lambda *_a: None)
    hub.load_file(sample("si_scf"))
    flush()
    assert hub.traj_dlg.isVisible() and hub.file_path == sample("si_md")

    def broken(*_args):
        raise ValueError("broken")

    monkeypatch.setattr(gui, "load_vasp_parser", broken)
    hub.load_file(sample("si_scf"))
    flush()
    assert hub.traj_dlg.isVisible() and hub.file_path == sample("si_md")
    assert drawn(host)[0] == before


@pytest.mark.parametrize("window", ["show_trajectory", "show_forces", "neb"])
def test_a_reload_draws_the_structure_once(host, window):
    hub = open_case(host, "si_relax")
    if window == "neb":
        assert PW.open_postproc_window(hub, "neb", directory=os.path.join(SAMPLES, "nh3_neb"))
        hub.postproc_windows[-1].show_image()
    else:
        getattr(hub, window)()
    flush()
    before = drawn(host)[0]
    hub.reload_file()
    flush()
    assert drawn(host) == (before + 1, xs(hub.parser.data["coords"]))
    assert hub.traj_dlg is None and hub.forces_dlg is None and not hub.postproc_windows


@pytest.fixture
def cell_option(host):
    """Toggle Attach Unit Cell and put it back at the end."""
    hubs = []

    def toggle(hub):
        hubs.append((hub, hub.attach_cell))
        hub._toggle_attach_cell(not hub.attach_cell)
        flush()

    yield toggle
    for hub, old in reversed(hubs):
        hub._toggle_attach_cell(old)
    flush()


def test_attach_cell_keeps_the_arrows_of_the_mode(host, cell_option, monkeypatch):
    hub = open_case(host, "sic_phonon_gamma")
    assert PW.open_postproc_window(hub, "modes")
    modes = hub.postproc_windows[-1]
    flush()
    plotter = MagicMock()
    monkeypatch.setattr(modes, "_plotter", lambda: plotter)
    count = drawn(host)[0]
    cell_option(hub)
    # The molecule is drawn once, and the arrows after it.
    assert drawn(host)[0] == count + 1
    assert plotter.add_mesh.call_count == len(modes.arrow_names) > 0
    modes.close()
    flush()


def test_attach_cell_does_not_interrupt_a_playing_mode(host, cell_option):
    hub = open_case(host, "sic_phonon_gamma")
    assert PW.open_postproc_window(hub, "modes")
    modes = hub.postproc_windows[-1]
    modes.btn_play.setChecked(True)
    modes.phase = modes.FRAMES // 6
    modes._frame()
    moved = drawn(host)[1]
    assert moved != xs(hub.parser.data["coords"])
    modes.timer.setInterval(60_000)  # no frame of its own during the toggle
    cell_option(hub)
    assert modes.timer.isActive() and drawn(host)[1] == moved
    count = drawn(host)[0]
    modes._frame()
    mol = host[2].draw_molecule_3d.call_args[0][0]
    assert drawn(host)[0] == count + 1
    assert bool(mol.HasProp("moleditpy_cell")) == hub.attach_cell
    modes.close()
    flush()


def test_attach_cell_keeps_the_neb_image(host, cell_option):
    hub = open_case(host, "si_relax")
    assert PW.open_postproc_window(hub, "neb", directory=os.path.join(SAMPLES, "nh3_neb"))
    window = hub.postproc_windows[-1]
    window.spin.setValue(3)
    window.show_image()
    shown = drawn(host)[1]
    window.spin.setValue(5)  # chosen, not shown
    cell_option(hub)
    assert drawn(host)[1] == shown and len(shown) == 4
    window.close()
    flush()


def test_a_force_field_run_shows_its_real_steps(host):
    hub = open_case(host, "si_mlff_run_outblock5")
    hub.show_trajectory()
    dlg = hub.traj_dlg
    dlg.slider.setValue(19)
    flush()
    assert "MD step 100" in dlg.lbl_info.text()
    assert dlg.md_panel.rows[-1]["step"] == 100
    assert dlg.structure_panel is not None
    assert drawn(host)[1] == xs(dlg.steps[19]["coords"])
    dlg.close()
    flush()


def test_the_energy_axis_names_an_enthalpy(host):
    hub = open_case(host, "si_pstress_relax")
    hub.show_trajectory()
    assert "Enthalpy F + PV" in hub.traj_dlg.canvas.axes.get_ylabel()
    hub.traj_dlg.close()
    flush()
