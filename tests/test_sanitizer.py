"""
tests/test_sanitizer.py

tools/sanitize_vasp_output.py replaces a --host name only as a whole word,
refuses one that would alter VASP's own output, and removes or reports any
absolute path and fully qualified host name.
"""

import gzip
import importlib.util
import os
import sys
import tempfile
import unittest

_ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), ".."))
_SAMPLES = os.path.join(_ROOT, "tests", "sample_outputs")

_spec = importlib.util.spec_from_file_location(
    "sanitize_vasp_output_hosts",
    os.path.join(_ROOT, "tools", "sanitize_vasp_output.py"),
)
S = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(S)


def _read(case, name):
    with open(os.path.join(_SAMPLES, case, name), encoding="utf-8") as f:
        return f.read()


def _main(text, *hosts):
    """Run main() on *text*; return (exit code, written text or None)."""
    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "vasprun.xml")
        dst = os.path.join(tmp, "clean.xml")
        with open(src, "w", encoding="utf-8") as f:
            f.write(text)
        argv = [src, dst]
        for host in hosts:
            argv += ["--host", host]
        code = S.main(argv)
        if not os.path.exists(dst):
            return code, None
        with open(dst, encoding="utf-8") as f:
            return code, f.read()


class TestHostReplacement(unittest.TestCase):
    def test_whole_words_only(self):
        text = "job kz42 on kz42-node; kz42x xkz42 KZ42_run kz42.example\n"
        self.assertEqual(
            S.sanitize(text, hosts=["kz42"]),
            "job localhost on localhost-node; kz42x xkz42 localhost_run localhost.example\n",
        )

    def test_name_inside_another_word_is_reported(self):
        self.assertEqual(S.problems("dir xkz42\n", ["kz42"]), ["kz42 (in 'xkz42')"])

    def test_name_inside_a_word_vasp_writes_is_not_reported(self):
        # "efermi" is in every vasprun.xml; a host called "fermi" leaves it alone.
        self.assertEqual(S.problems('<i name="efermi"> 6.0 </i>\n', ["fermi"]), [])

    def test_vasp_words_and_element_symbols_are_refused(self):
        si = _read("si_scf", "vasprun.xml")
        fe = _read("fe_scf", "vasprun.xml")
        for text, host in ((si, "ion"), (si, "Si"), (si, "positions"), (fe, "fe")):
            with self.subTest(host=host):
                with self.assertRaises(S.HostCollision):
                    S.sanitize(text, hosts=[host])
                self.assertEqual(_main(text, host), (1, None))

    def test_name_that_does_not_occur_as_a_word_changes_nothing(self):
        # si_scf has "efermi" and "LFERMIGW" but no word "fe"; the old
        # substring replace turned efermi into elocalhostrmi.
        xml = _read("si_scf", "vasprun.xml")
        self.assertEqual(_main(xml, "fe"), (0, xml))

    def test_replacement_in_a_value_is_refused(self):
        xml = _read("si_scf", "vasprun.xml").replace("<c>Si</c>", "<c>kz42</c>", 1)
        with self.assertRaisesRegex(S.HostCollision, "changes the value"):
            S.sanitize(xml, hosts=["kz42"])
        self.assertEqual(_main(xml, "kz42"), (1, None))

    def test_replacement_in_free_text_keeps_the_parse(self):
        xml = _read("si_scf", "vasprun.xml")
        self.assertIn(">Si scf<", xml)
        named = xml.replace(">Si scf<", ">Si scf by kz42<", 1)
        code, out = _main(named, "kz42")
        self.assertEqual(code, 0)
        self.assertNotIn("kz42", out)
        self.assertIn(">Si scf by localhost<", out)
        self.assertEqual(out.replace(">Si scf by localhost<", ">Si scf<", 1), xml)

        sys.path.insert(0, os.path.dirname(__file__))
        try:
            from _parser_loader import load_standalone_parser
        finally:
            sys.path.pop(0)
        parser = load_standalone_parser("sanitizer_parse")
        results = []
        for text in (xml, out):
            p = parser.VASPParser()
            p.load_from_memory(text, os.path.join(_SAMPLES, "si_scf", "vasprun.xml"))
            results.append(p.data)
        before, after = results
        self.assertEqual(after["atoms"], ["Si", "Si"])
        for key in ("atoms", "coords", "fermi_energy_ev", "termination_status"):
            self.assertEqual(after.get(key), before.get(key), key)
        # OUTCAR: "E-fermi :   6.0587"
        self.assertAlmostEqual(after["fermi_energy_ev"], 6.0587, places=4)


class TestPathsAndHostNames(unittest.TestCase):
    def test_cluster_paths_are_replaced(self):
        for path in (
            "/lustre/projects/kz42/si_scf",
            "/gpfs/fs1/u/kz42/run",
            "/data/kz42/vasp/si",
            "/global/cfs/cdirs/m42/kz42",
            "/group/lab/kz42/WAVECAR",
            "/p/project/kz42",
        ):
            with self.subTest(path=path):
                line = f" running in {path}\n"
                self.assertIn(path, S.problems(line))
                out = S.sanitize(line)
                self.assertEqual(out, " running in <path>\n")
                self.assertEqual(S.problems(out), [])

    def test_vasp_text_with_slashes_is_kept(self):
        text = (
            " FORCES: max atom, RMS     0.000   (eV/A)\n"
            "   kinetic energy  EKIN   =  0.1 (temperature 300.00 K) kB/atom\n"
            " see https://www.vasp.at/wiki/index.php/IBRION\n"
            "</varray>\n <i>1/2</i>\n"
        )
        self.assertEqual(S.sanitize(text), text)
        self.assertEqual(S.problems(text), [])

    def test_fully_qualified_host_names_are_reported(self):
        line = " srun: job 4242 on node042.hpc.example-univ.ac.jp\n"
        self.assertEqual(S.problems(line), ["node042.hpc.example-univ.ac.jp"])
        self.assertEqual(S.problems(" login.cluster.org\n"), ["login.cluster.org"])
        out = S.sanitize(line, hosts=["node042.hpc.example-univ.ac.jp"])
        self.assertEqual(out, " srun: job 4242 on localhost\n")
        self.assertEqual(S.problems(out), [])

    def test_file_names_and_vasp_site_are_not_host_names(self):
        text = " wrote vasprun.xml.gz and OUTCAR.relax.out; www.vasp.at\n"
        self.assertEqual(S.problems(text), [])

    def test_committed_samples_are_left_unchanged(self):
        if not os.path.isdir(_SAMPLES):
            self.skipTest("no sample outputs yet")
        for folder, _dirs, names in os.walk(_SAMPLES):
            for name in sorted(names):
                opener = gzip.open if name.endswith(".gz") else open
                with opener(os.path.join(folder, name), "rt", encoding="utf-8") as f:
                    text = f.read()
                with self.subTest(
                    file=os.path.relpath(os.path.join(folder, name), _SAMPLES)
                ):
                    self.assertEqual(S.sanitize(text), text)


if __name__ == "__main__":
    unittest.main()
