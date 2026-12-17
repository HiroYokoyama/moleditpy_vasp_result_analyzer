"""
tests/test_fixture_privacy.py

Sample outputs must not carry the machine, the user, a path or POTCAR data,
and the sanitizer that prepares them must remove what VASP and MPI print.
"""

import importlib.util
import os
import tempfile
import unittest

_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs")

_spec = importlib.util.spec_from_file_location(
    "sanitize_vasp_output", os.path.join(_ROOT, "tools", "sanitize_vasp_output.py")
)
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)


class TestSamplesAreClean(unittest.TestCase):
    def test_no_path_host_address_or_potcar(self):
        if not os.path.isdir(_SAMPLES):
            self.skipTest("no sample outputs yet")
        for folder, _dirs, names in os.walk(_SAMPLES):
            for name in sorted(names):
                self.assertNotEqual(name.upper(), "POTCAR", folder)
                with open(os.path.join(folder, name), encoding="utf-8") as f:
                    text = f.read()
                self.assertEqual(S.problems(text), [], name)


class TestSanitizer(unittest.TestCase):
    def test_mpi_host_lines(self):
        text = "Host:      node-17\n[node-17:4242] 3 more processes\n"
        out = S.sanitize(text)
        self.assertEqual(
            out, "Host:      localhost\n[localhost:4242] 3 more processes\n"
        )

    def test_named_host_user_and_paths(self):
        text = (
            " running in /home/someone/run/si_scf\n"
            " POTCAR from C:\\Users\\someone\\potpaw\n"
            " job on lab-machine as someone\n"
        )
        out = S.sanitize(text, hosts=["lab-machine", "someone"])
        self.assertNotIn("someone", out)
        self.assertNotIn("lab-machine", out)
        self.assertEqual(out.count("<path>"), 2)
        self.assertEqual(S.problems(out, ["lab-machine", "someone"]), [])

    def test_preamble_is_dropped_on_request(self):
        text = "MPI warning\nHost: x\n running    4 mpi-ranks, on    1 nodes\n"
        out = S.sanitize(text, strip_preamble=True)
        self.assertTrue(out.startswith(" running"))

    def test_xml_markup_survives(self):
        text = '<i name="SYSTEM" type="string">Si scf</i>\n'
        self.assertEqual(S.sanitize(text), text)

    def test_potcar_header_is_kept_and_its_body_refused(self):
        # OUTCAR echoes the header, its Description table included.
        header = (
            "   POTCAR:    PAW_PBE Si 05Jan2001\n   TITEL  = PAW_PBE Si 05Jan2001\n"
            "   Description\n     l       E           TYP  RCUT    TYP  RCUT\n"
            "     0    -10.8127223     23  1.900\n"
        )
        self.assertEqual(S.problems(header), [])
        body = header + "  Non local Part\n    0    6    1.90000000000000\n"
        self.assertTrue(S.problems(body))
        self.assertTrue(S.problems("   End of Dataset\n"))

    def test_main_refuses_to_write_what_it_cannot_clean(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(tmp, "OUTCAR")
            dst = os.path.join(tmp, "clean")
            with open(src, "w", encoding="utf-8") as f:
                f.write("server at 10.0.0.5\n")
            self.assertEqual(S.main([src, dst]), 1)
            self.assertFalse(os.path.exists(dst))
            with open(src, "w", encoding="utf-8") as f:
                f.write("mail someone@example.org\n")
            self.assertEqual(S.main([src, dst]), 1)
            with open(src, "w", encoding="utf-8") as f:
                f.write("Host:      node\n")
            self.assertEqual(S.main([src, dst]), 0)
            self.assertTrue(os.path.exists(dst))

    def test_main_refuses_a_potcar(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(tmp, "POTCAR")
            with open(src, "w", encoding="utf-8") as f:
                f.write("PAW_PBE Si 05Jan2001\n")
            self.assertEqual(S.main([src, os.path.join(tmp, "x")]), 1)


if __name__ == "__main__":
    unittest.main()
