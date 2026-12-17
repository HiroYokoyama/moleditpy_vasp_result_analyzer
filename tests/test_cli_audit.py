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
import unittest.mock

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


class TestOrdinaryFailures(_TmpCase):
    def test_unwritable_output_path(self):
        missing_dir = os.path.join(self.tmp, "no", "such", "dir", "out.txt")
        code, _out, err = _run("parse", _sample("si_scf"), "-o", missing_dir)
        self.assertEqual(code, 1)
        self.assertIn("cannot write", err)
        self.assertNotIn("Traceback", err)
        code, _out, err = _run("xyz", _sample("si_scf"), "-o", self.tmp)  # a directory
        self.assertEqual(code, 1)
        self.assertIn("cannot write", err)

    def test_parser_exception_is_a_message(self):
        path = self.write("vasprun.xml", "x")
        with unittest.mock.patch.object(
            M, "parse_file", side_effect=IndexError("list index out of range")
        ):
            code, _out, err = _run("parse", path)
        self.assertEqual(code, 1)
        self.assertIn("could not parse", err)
        self.assertIn("list index out of range", err)

    def test_broken_pipe(self):
        class ClosedPipe(io.StringIO):
            def write(self, text):
                raise BrokenPipeError(32, "Broken pipe")

        err = io.StringIO()
        with contextlib.redirect_stdout(ClosedPipe()), contextlib.redirect_stderr(err):
            code = M.main(["parse", "--json", _sample("si_scf")])
        self.assertEqual(code, 141)
        self.assertEqual(err.getvalue(), "")

    def test_broken_pipe_in_a_real_pipeline(self):
        # "parse --json ... | true": the reader is gone before anything is written.
        writer = subprocess.Popen(
            [sys.executable, "-m", "vasp_result_analyzer", "parse", "--json",
             _sample("si_md")],
            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        )
        writer.stdout.close()
        _out, err = writer.communicate(timeout=120)
        self.assertNotIn(b"Traceback", err)
        self.assertNotEqual(writer.returncode, 0)

    def test_gzip_is_named(self):
        import gzip

        path = os.path.join(self.tmp, "vasprun.xml")
        with open(_sample("si_scf"), "rb") as src, gzip.open(path, "wb") as dst:
            dst.write(src.read())
        code, _out, err = _run("parse", path)
        self.assertEqual(code, 1)
        self.assertIn("gzip", err)


class TestSiblingFiles(unittest.TestCase):
    def test_outcar_reads_the_vasprun_beside_it(self):
        code, out, err = _run("parse", _sample("si_scf", "OUTCAR"))
        self.assertEqual(code, 0, err)
        self.assertIn(_sample("si_scf"), err)
        self.assertIn("File:        " + os.path.abspath(_sample("si_scf")), out)
        # si_scf/OUTCAR: "free  energy   TOTEN  =       -10.81439303 eV"
        self.assertIn("Energy:      -10.814393 eV", out)

    def test_outcar_without_a_vasprun(self):
        with tempfile.TemporaryDirectory() as tmp:
            outcar = os.path.join(tmp, "OUTCAR")
            with open(outcar, "w", encoding="utf-8") as f:
                f.write(" vasp.6.4.2\n")
            code, _out, err = _run("parse", outcar)
        self.assertEqual(code, 1)
        self.assertIn("is not a vasprun.xml", err)
        self.assertNotIn("does not look like", err)


class TestErrorStatus(unittest.TestCase):
    def test_vasp_message_is_printed_once(self):
        code, out, _err = _run("parse", _sample("si_error"))
        self.assertEqual(code, 0)
        status = next(line for line in out.splitlines() if line.startswith("Status:"))
        # si_error/OUTCAR: "The number of bands is not sufficient to hold all electrons."
        self.assertEqual(status.count("The number of bands is not sufficient"), 1)


if __name__ == "__main__":
    unittest.main()
