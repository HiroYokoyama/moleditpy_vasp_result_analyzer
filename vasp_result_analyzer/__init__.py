"""Plugin entry points and metadata for the VASP Result Analyzer plugin."""

PLUGIN_NAME = "VASP Result Analyzer"
PLUGIN_VERSION = "0.1.0"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "[Under development] Analyzer for VASP results (vasprun.xml): structure "
    "and cell, optimization and MD steps, forces, stress, cell changes, SCF "
    "trace, bands, DOS, energy terms."
)
PLUGIN_TAGS = ["Analysis", "DFT", "File"]
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_DEPENDENCIES = ["rdkit", "PySide6-Essentials", "matplotlib", "Pillow"]
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_LICENSE = "LGPL-3.0-or-later"

import logging
import os
import re

from PySide6.QtWidgets import QApplication, QMessageBox

_context = None  # Stored from initialize() so run() can use the registry API

#: Every file extension the openers and the drop handler take.
OUTPUT_EXTENSIONS = (".xml",)

#: VASP's other output files: dropping one opens the vasprun.xml beside it.
SIBLING_NAMES = ("OUTCAR", "OSZICAR", "CONTCAR", "XDATCAR", "EIGENVAL", "DOSCAR", "PROCAR")

_VASPRUN_HEADER = re.compile(
    r"<modeling>.*?<generator>.*?<i\s+name=\"program\"[^>]*>\s*vasp", re.S | re.I
)

#: How far into a file the generator block is looked for.
HEADER_CHARS = 8192

_UTF16_BOMS = (b"\xff\xfe", b"\xfe\xff")


def vasprun_for(path):
    """The vasprun.xml to open for *path*: itself, or the one beside an OUTCAR etc."""
    name = os.path.basename(path)
    if name.upper().split(".")[0] in SIBLING_NAMES:
        beside = os.path.join(os.path.dirname(path), "vasprun.xml")
        return beside if os.path.isfile(beside) else None
    return path


def _open_vasp_file(path, context):
    """Parse and display a vasprun.xml in the analyzer window."""
    QApplication.processEvents()
    mw = context.get_main_window()

    from .loading import load_vasp_parser

    try:
        parser = load_vasp_parser(path, mw)
    except (OSError, ValueError) as e:
        QMessageBox.critical(mw, "Error Reading File", f"Could not read file:\n{e}")
        return
    if parser is None:  # cancelled by the user
        return

    existing = context.get_window("analyzer")
    if existing is not None:
        try:
            if existing.close() is False:
                return
        except (RuntimeError, AttributeError) as e:
            logging.warning("Could not close the previous analyzer window: %s", e)

    from .utils import sync_main_window_file

    sync_main_window_file(mw, path, context)

    from .gui import VASPResultAnalyzerDialog

    win = VASPResultAnalyzerDialog(mw, parser, path, context)
    context.register_window("analyzer", win)

    win.show()
    win.raise_()
    win.activateWindow()

    QApplication.processEvents()
    win.load_structure_3d(fit_camera=True)
    QApplication.processEvents()


def _open_vasp_analyzer_empty(context):
    """Open the analyzer window with no file loaded, or raise the open one."""
    QApplication.processEvents()
    mw = context.get_main_window()

    existing = context.get_window("analyzer")
    if existing is not None:
        try:
            existing.show()
            existing.raise_()
            existing.activateWindow()
            return
        except (RuntimeError, AttributeError) as e:
            logging.warning("Could not re-raise the existing analyzer window: %s", e)

    from .gui import VASPResultAnalyzerDialog
    from .parser import VASPParser

    win = VASPResultAnalyzerDialog(mw, VASPParser(), "", context)
    context.register_window("analyzer", win)

    win.show()
    win.raise_()
    win.activateWindow()
    QApplication.processEvents()


def _on_document_reset(context):
    """Close the analyzer window on File->New, so it no longer shows the old file."""
    win = context.get_window("analyzer")
    if win is not None:
        try:
            win._suppress_restore = True
            win.close()
        except (RuntimeError, AttributeError) as e:
            logging.warning(
                "Could not close the analyzer window on document reset: %s", e
            )


def is_vasp_output(path):
    """Whether the start of *path* identifies it as a vasprun.xml VASP wrote.

    Decoded by its byte-order mark as loading.read_vasp_text does.
    """
    with open(path, "rb") as f:
        raw = f.read(2 * HEADER_CHARS)
    if raw.startswith(_UTF16_BOMS):
        header = raw.decode("utf-16", errors="ignore")
    else:
        header = raw.decode("utf-8-sig", errors="ignore")
    return _VASPRUN_HEADER.search(header) is not None


def _can_decline(context):
    """Whether the host lets an opener decline with False (MoleditPy 5.2.0).

    An older host takes False as handled, so there the file is passed on by raising.
    """
    version = getattr(context, "moleditpy_version", "")
    try:
        return tuple(int(part) for part in version.split(".")[:2]) >= (5, 2)
    except (AttributeError, ValueError):
        return False


def initialize(context):
    """Initialize the VASP Result Analyzer plugin.

    .xml is shared with other files, so the opener looks at the file and
    declines anything that is not a vasprun.xml: the host then offers it to
    the next opener. Dropping OUTCAR, OSZICAR and VASP's other extensionless
    outputs opens the vasprun.xml beside them.
    """
    global _context
    _context = context

    def open_vasp_file(path):
        if not is_vasp_output(path):
            if _can_decline(context):
                return False
            raise ValueError(f"{path} is not a vasprun.xml")
        _open_vasp_file(path, context)

    def handle_drop(path):
        target = vasprun_for(path)
        if target and target.lower().endswith(OUTPUT_EXTENSIONS):
            try:
                if is_vasp_output(target):
                    _open_vasp_file(target, context)
                    return True
            except (OSError, ValueError) as e:
                logging.warning(
                    "Could not read dropped file %s to check for a "
                    "vasprun.xml header: %s",
                    target,
                    e,
                )
        return False

    for extension in OUTPUT_EXTENSIONS:
        context.register_file_opener(extension, open_vasp_file, priority=110)
    context.register_drop_handler(handle_drop, priority=110)
    context.register_document_reset_handler(lambda: _on_document_reset(context))

    context.add_menu_action(
        "Extensions/VASP Result Analyzer",
        lambda: _open_vasp_analyzer_empty(context),
    )


def run(mw):  # pylint: disable=unused-argument  # host calls run(mw); reopens via module context
    """Legacy run() entry: open the analyzer without a file."""
    context = _context
    if context is None:
        return

    _open_vasp_analyzer_empty(context)
