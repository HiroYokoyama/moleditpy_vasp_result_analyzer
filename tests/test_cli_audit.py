"""
tests/test_cli_audit.py

Command-line failures found in the audit: running without Qt, strict JSON,
ordinary errors reported without a traceback, and the messages for files
that are not a vasprun.xml.
"""

import contextlib
import io
import json
import os
import subprocess
import sys
import tempfile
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


class _TmpCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = tmp.name

    def write(self, name, text):
        path = os.path.join(self.tmp, name)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        return path


class TestStrictJson(_TmpCase):
    def test_overflow_field_is_null(self):
        with open(_sample("si_relax"), encoding="utf-8") as f:
            text = f.read()
        # A force VASP could not fit in its field, as an exploding run writes it.
        original = "<v>       0.68390232       0.00000000       0.00000000 </v>"
        self.assertEqual(text.count(original), 1)
        path = self.write(
            "vasprun.xml",
            text.replace(original, "<v>  ***************    0.00000000    0.00000000 </v>"),
        )
        code, out, err = _run("parse", "--json", path)
        self.assertEqual(code, 0, err)

        def refuse(constant):
            raise ValueError(constant)

        data = json.loads(out, parse_constant=refuse)
        first = data["scan_steps"][0]
        self.assertIsNone(first["forces_ev_a"][0][0])
        self.assertEqual(first["forces_ev_a"][0][1], 0.0)

    def test_jsonable(self):
        self.assertEqual(
            M.jsonable({"a": [float("nan"), 1.5, (float("inf"), "x")], "b": -float("inf")}),
            {"a": [None, 1.5, [None, "x"]], "b": None},
        )


if __name__ == "__main__":
    unittest.main()
