"""Plugin entry points and metadata for the VASP Result Analyzer plugin."""

PLUGIN_NAME = "VASP Result Analyzer"
PLUGIN_VERSION = "0.4.6"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Analyzer for VASP results (vasprun.xml): structure and cell, "
    "optimization and MD steps, forces, stress, cell changes, SCF trace, "
    "bands, DOS, energy terms, and post-processing (PDOS, fat bands, "
    "phonon modes, dielectric function)."
)
PLUGIN_TAGS = ["Analysis", "DFT", "File"]
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_DEPENDENCIES = ["rdkit", "PySide6-Essentials", "matplotlib", "Pillow"]
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_LICENSE = "LGPL-3.0-or-later"

import logging
import os

try:
    from PySide6.QtWidgets import QApplication, QMessageBox
except ImportError:  # the command line runs headless; the windows need the host's Qt
    QApplication = QMessageBox = None

from .detect import (
    OUTPUT_EXTENSIONS,
    is_vasp_output,
    is_vasprun_name,
    vasprun_for,
)

_context = None  # Stored from initialize() so run() can use the registry API


def _open_vasp_file(path, context):
    """Parse and display a vasprun.xml in the analyzer window; True if it was opened."""
    QApplication.processEvents()
    mw = context.get_main_window()

    from .loading import LoadBusy, load_vasp_parser

    try:
        parser = load_vasp_parser(path, mw)
    except LoadBusy as e:
        logging.warning("Opening %s refused: %s", path, e)
        QMessageBox.information(mw, "Still Loading", str(e))
        return False
    except OSError as e:
        logging.error("Reading %s failed: %s", path, e)
        QMessageBox.critical(mw, "Error Reading File", f"Could not read file:\n{e}")
        return False
    # Plugin boundary: the host only logs what escapes, so the user would see nothing
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.error("Parsing %s failed: %s", path, e, exc_info=True)
        QMessageBox.critical(mw, "Error Reading File", f"Could not parse file:\n{e}")
        return False
    if parser is None:  # cancelled by the user
        return False

    from .document import (
        clear_document,
        confirm_new_document,
        is_same_file,
        start_history,
    )

    existing = context.get_window("analyzer")
    # Reading the file shown again is no new document.
    new_document = not is_same_file(path, getattr(existing, "file_path", None))
    if new_document and not confirm_new_document(mw):
        return False
    if existing is not None:
        try:
            # The new file's structure is drawn next: not the old one once more.
            existing._suppress_restore = True
            if existing.close() is False:
                existing._suppress_restore = False
                return False
        except (RuntimeError, AttributeError) as e:
            logging.warning("Could not close the previous analyzer window: %s", e)

    try:
        from .utils import sync_main_window_file

        if new_document:
            clear_document(mw)
        sync_main_window_file(mw, path, context)

        from .gui import VASPResultAnalyzerDialog

        win = VASPResultAnalyzerDialog(mw, parser, path, context)
        context.register_window("analyzer", win)

        win.show()
        win.raise_()
        win.activateWindow()

        QApplication.processEvents()
        drawn = win.load_structure_3d(fit_camera=True)
        if new_document:
            start_history(mw)
        if not drawn:
            win.warn_not_drawn()
        QApplication.processEvents()
    # Plugin boundary, as above
    except Exception as e:  # pylint: disable=broad-exception-caught
        logging.error("Opening the analyzer window for %s failed: %s", path, e, exc_info=True)
        QMessageBox.critical(mw, "Error", f"Could not open the analyzer window:\n{e}")
        return False
    return True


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
    # Not while that window clears the document for the file it is opening.
    if win is not None and getattr(win, "opening", False) is not True:
        try:
            win._suppress_restore = True
            win.close()
        except (RuntimeError, AttributeError) as e:
            logging.warning(
                "Could not close the analyzer window on document reset: %s", e
            )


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

    def not_opened(path, reason):
        if _can_decline(context):
            return False
        raise ValueError(f"{path} was not opened: {reason}")

    def open_vasp_file(path):
        # Windows raises PermissionError, not IsADirectoryError, for one.
        if os.path.isdir(path):
            return not_opened(path, "it is a directory")
        try:
            ours = is_vasp_output(path)
        except OSError as e:
            logging.error("Reading %s failed: %s", path, e)
            QMessageBox.critical(
                context.get_main_window(),
                "Error Reading File",
                f"Could not read file:\n{e}",
            )
            return not_opened(path, str(e))
        if not ours:
            return not_opened(path, "it is not a vasprun.xml")
        if _open_vasp_file(path, context):
            return True
        return not_opened(path, "loading failed or was cancelled")

    def handle_drop(path):
        target = vasprun_for(path)
        if not target or not is_vasprun_name(target):
            return False
        try:
            ours = is_vasp_output(target)
        except OSError as e:
            logging.warning(
                "Could not read dropped file %s to check for a vasprun.xml header: %s",
                target,
                e,
            )
            return False
        return bool(ours) and _open_vasp_file(target, context) is not False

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
