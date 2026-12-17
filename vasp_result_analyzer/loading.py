"""Reading and parsing vasprun.xml behind a progress dialog.

A large output is read and parsed on the GUI thread, so without feedback the
application looks hung.
"""

import logging
import os

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QProgressDialog

from .detect import ENCODINGS, read_vasp_text  # noqa: F401  # re-exported
from .parser import ParseCancelled, VASPParser

#: Reading counts as this fraction of the whole load in the progress bar.
_READ_FRACTION = 0.25

#: Don't flash a dialog for a small file that loads instantly (ms).
_MIN_DURATION_MS = 300


class LoadProgress:
    """Modal progress dialog for one file load."""

    def __init__(self, parent, path):
        self._cancelled = False
        self._dlg = QProgressDialog(
            f"Reading {os.path.basename(path)}...", "Cancel", 0, 100, parent
        )
        self._dlg.setWindowTitle("Loading vasprun.xml")
        self._dlg.setWindowModality(Qt.WindowModality.WindowModal)
        self._dlg.setMinimumDuration(_MIN_DURATION_MS)
        self._dlg.setAutoClose(False)
        self._dlg.setAutoReset(False)
        # A signal, not wasCanceled(): polling a permissive test stub would
        # read as cancelled and abort every load.
        try:
            self._dlg.canceled.connect(self._on_cancel)
        except (AttributeError, TypeError) as exc:
            logging.debug("LoadProgress: cancel not wired: %s", exc)
        self._dlg.setValue(0)
        QApplication.processEvents()

    @property
    def cancelled(self):
        """Whether the user cancelled the progress dialog."""
        return self._cancelled

    def _on_cancel(self):
        """Record that the dialog's Cancel button was clicked."""
        self._cancelled = True

    def _pump(self, value, label):
        """Update the dialog's label and progress value and flush Qt events."""
        self._dlg.setLabelText(label)
        self._dlg.setValue(int(value))
        QApplication.processEvents()

    def read_done(self, path):
        """Advance the bar to the read/parse boundary once the file has been read."""
        self._pump(_READ_FRACTION * 100, f"Parsing {os.path.basename(path)}...")

    def on_parse_step(self, done, total, label):
        """Advance the bar for one parse_all step; raise if the user cancelled."""
        if self._cancelled:
            raise ParseCancelled(label)
        frac = _READ_FRACTION + (1.0 - _READ_FRACTION) * (done / max(total, 1))
        self._pump(frac * 100, label if done >= total else f"{label}...")

    def close(self):
        """Hide and dispose of the progress dialog."""
        try:
            self._dlg.hide()
            self._dlg.close()
            self._dlg.deleteLater()
        except (AttributeError, RuntimeError) as exc:
            logging.debug("LoadProgress: hide/close/delete failed: %s", exc)


def load_vasp_parser(path, parent):
    """Read and parse *path* behind a progress dialog.

    Returns a loaded :class:`VASPParser`, or ``None`` if the user cancelled.
    I/O errors propagate to the caller, which owns the error reporting.
    """
    progress = LoadProgress(parent, path)
    try:
        content = read_vasp_text(path)
        if progress.cancelled:
            return None
        progress.read_done(path)

        parser = VASPParser()
        try:
            parser.load_from_memory(content, path, progress=progress.on_parse_step)
        except ParseCancelled:
            return None
        return parser
    finally:
        progress.close()
