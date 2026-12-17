"""
tests/test_cli.py

Covers vasp_result_analyzer/cli.py:
``moleditpy -r vasp_result_analyzer parse`` and ``xyz``, on the synthetic
vasprun.xml files.
"""

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness
import synthetic

M = gui_harness.load_isolated("cli")


def _run(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = M.main(list(argv))
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


class TestParse(unittest.TestCase):
    def test_scf_summary(self):
        code, out, err = _run("parse", synthetic.path("si_scf.xml"))
        self.assertEqual(code, 0, err)
        self.assertIn("Program:     VASP 6.4.2", out)
        self.assertIn("Status:      Terminated normally", out)
        self.assertIn("Structure:   Si2, 2 atoms", out)

    def test_relax_summary_shows_steps(self):
        code, out, _err = _run("parse", synthetic.path("si_relax.xml"))
        self.assertEqual(code, 0)
        self.assertIn("Steps:       2 (converged)", out)

    def test_json_sections(self):
        code, out, _err = _run(
            "parse", synthetic.path("si_scf.xml"), "--json", "--section", "version"
        )
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out), {"version": "6.4.2"})

    def test_other_xml_exits_1(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "other.xml")
            with open(path, "w", encoding="utf-8") as f:
                f.write("<project/>\n")
            code, _out, err = _run("parse", path)
        self.assertEqual(code, 1)
        self.assertIn("does not look like VASP output", err)

    def test_missing_file_exits_1(self):
        code, _out, _err = _run("parse", os.path.join(synthetic.directory(), "nope.xml"))
        self.assertEqual(code, 1)


class TestXyz(unittest.TestCase):
    def test_final_frame(self):
        code, out, _err = _run("xyz", synthetic.path("si_relax.xml"))
        self.assertEqual(code, 0)
        self.assertEqual(out.splitlines()[0].strip(), "2")

    def test_every_step(self):
        code, out, _err = _run("xyz", synthetic.path("si_md.xml"), "--all")
        self.assertEqual(code, 0)
        self.assertEqual(sum(1 for line in out.splitlines() if line.strip() == "2"), 3)


if __name__ == "__main__":
    unittest.main()
