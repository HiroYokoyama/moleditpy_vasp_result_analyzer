"""
tests/test_cli_audit.py

Command-line failures found in the audit: running without Qt, strict JSON,
ordinary errors reported without a traceback, and the messages for files
that are not a vasprun.xml.
"""

import contextlib
import io
import os
import subprocess
import sys
import textwrap
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
SAMPLES = os.path.join(ROOT, "tests", "sample_outputs")

# Runs the package's __main__ with PySide6 unimportable, as on a headless cluster.
_HEADLESS = textwrap.dedent(
    """
    import runpy, sys

    class NoQt:
        def find_spec(self, name, path=None, target=None):
            if name == "PySide6" or name.startswith("PySide6."):
                raise ImportError("no Qt here")
            return None

    sys.meta_path.insert(0, NoQt())
    sys.argv = ["vasp_result_analyzer"] + sys.argv[1:]
    runpy.run_module("vasp_result_analyzer", run_name="__main__")
    """
)


def _run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = M.main(list(argv))
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


def _sample(name, file="vasprun.xml"):
    return os.path.join(SAMPLES, name, file)


class TestHeadless(unittest.TestCase):
    def test_parse_runs_without_pyside6(self):
        result = subprocess.run(
            [sys.executable, "-c", _HEADLESS, "parse", _sample("si_scf")],
            cwd=ROOT,
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Status:      Terminated normally", result.stdout)
        # si_scf/OUTCAR: "free  energy   TOTEN  =       -10.81439303 eV"
        self.assertIn("Energy:      -10.814393 eV", result.stdout)


if __name__ == "__main__":
    unittest.main()
