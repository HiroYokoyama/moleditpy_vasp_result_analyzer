"""
tests/test_fixture_privacy.py

Sample outputs must not carry the machine, the user, a path or POTCAR data,
and the sanitizer that prepares them must remove what VASP and MPI print.
"""

import gzip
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
                path = os.path.join(folder, name)
                # Large volumetric files are kept gzipped; check what they hold.
                opener = gzip.open if name.endswith(".gz") else open
                with opener(path, "rt", encoding="utf-8") as f:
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

    def test_cluster_paths_and_host_names_are_refused(self):
        for text in (
            " running in /lustre/projects/someone/si_scf\n",
            " WAVECAR read from /gpfs/fs1/u/someone/run\n",
            " srun: job 4242 on node042.hpc.example-univ.ac.jp\n",
        ):
            with self.subTest(text=text):
                self.assertTrue(S.problems(text))

    def test_preamble_is_dropped_on_request(self):
        text = "MPI warning\nHost: x\n running    4 mpi-ranks, on    1 nodes\n"
        out = S.sanitize(text, strip_preamble=True)
        self.assertTrue(out.startswith(" running"))

    def test_xml_markup_survives(self):
        text = '<i name="SYSTEM" type="string">Si scf</i>\n'
        self.assertEqual(S.sanitize(text), text)

    def test_potcar_header_is_removed_and_refused(self):
        # The shape of OUTCAR's echo of a POTCAR header; the values are invented.
        text = (
            " POTCAR:    PAW_PBE Xx 01Jan2000\n"
            " POTCAR:    PAW_PBE Xx 01Jan2000\n"
            "   SHA256 =  0123abcd Xx/POTCAR\n"
            "   COPYR  = (c) Copyright 01Jan2000 Test Author\n"
            "   VRHFIN =Xx: s1\n"
            "   TITEL  = PAW_PBE Xx 01Jan2000\n"
            "   RCORE  =    1.000    outmost cutoff radius\n"
            "   Description\n"
            "     0    -1.0000000     23  1.000\n"
            "    PAW grid and wavefunctions read in\n"
            " \n"
            "   number of l-projection  operators is LMAX  =           2\n"
        )
        self.assertTrue(S.problems(text))
        out = S.sanitize(text)
        self.assertEqual(
            out,
            " POTCAR:    PAW_PBE Xx 01Jan2000\n"
            " POTCAR:    PAW_PBE Xx 01Jan2000\n"
            f"{S.HEADER_REMOVED}\n"
            " \n"
            "   number of l-projection  operators is LMAX  =           2\n",
        )
        self.assertEqual(S.problems(out), [])
        self.assertEqual(S.sanitize(out), out)  # a second run changes nothing

    def test_header_without_paw_line_ends_at_blank_line(self):
        text = " POTCAR:    US Xx\n   TITEL  = US Xx\n   RCORE  =    1.0\n\n next\n"
        self.assertEqual(
            S.strip_potcar_headers(text),
            f" POTCAR:    US Xx\n{S.HEADER_REMOVED}\n\n next\n",
        )

    def test_potcar_body_is_refused(self):
        self.assertTrue(S.problems("  Non local Part\n    0    6    1.90000000000000\n"))
        self.assertTrue(S.problems("   End of Dataset\n"))

    def test_samples_hold_no_potcar_header(self):
        if not os.path.isdir(_SAMPLES):
            self.skipTest("no sample outputs yet")
        for case in sorted(os.listdir(_SAMPLES)):
            path = os.path.join(_SAMPLES, case, "OUTCAR")
            if not os.path.isfile(path):
                continue
            with open(path, encoding="utf-8") as f:
                text = f.read()
            with self.subTest(case=case):
                self.assertNotIn("COPYR", text)
                self.assertNotIn("SHA256", text)
                self.assertIn(S.HEADER_REMOVED, text)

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
