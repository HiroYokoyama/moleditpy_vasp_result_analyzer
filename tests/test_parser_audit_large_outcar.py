"""
tests/test_parser_audit_large_outcar.py

An OUTCAR too large to read whole (long MD runs, relaxations of big cells)
still gives the run's start time, its error message and "reached required
accuracy", which sit at its start and end. The size limits are lowered here
so that the sample files, padded in the middle, exceed them.
"""

import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_large_outcar")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
FILLER = " filler line of a long OUTCAR, nothing the parser reads\n" * 6000


class LargeSidecar(unittest.TestCase):
    def copy(self, case, padded):
        folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, folder, True)
        for name in ("vasprun.xml", "OUTCAR", "OSZICAR"):
            source = os.path.join(SAMPLES, case, name)
            if not os.path.exists(source):
                continue
            with open(source, encoding="latin-1") as f:
                text = f.read()
            if name in padded:
                cut = text.index("\n", 2000) + 1
                text = text[:cut] + FILLER + text[cut:]
            with open(os.path.join(folder, name), "w", encoding="latin-1") as f:
                f.write(text)
        return os.path.join(folder, "vasprun.xml")

    def parse(self, path):
        parser = P.VASPParser()
        with open(path, encoding="latin-1") as f:
            parser.load_from_memory(f.read(), path)
        return parser.data

    def limits(self):
        return mock.patch.multiple(
            P, _BESIDE_MAX_BYTES=100_000, _HEAD_BYTES=4096, _TAIL_BYTES=60_000
        )


class TestLargeOutcar(LargeSidecar):
    def test_error_message_at_the_end(self):
        path = self.copy("si_error", {"OUTCAR"})
        self.assertGreater(
            os.path.getsize(os.path.join(os.path.dirname(path), "OUTCAR")), 300_000
        )
        with self.limits():
            data = self.parse(path)
        self.assertTrue(data["outcar_read"])
        self.assertTrue(
            data["termination_status"].startswith(
                "Error termination (The number of bands is not sufficient"
            )
        )

    def test_relax_convergence_from_the_end(self):
        with open(os.path.join(SAMPLES, "si_relax", "OUTCAR"), encoding="latin-1") as f:
            self.assertIn("reached required accuracy", f.read())
        path = self.copy("si_relax", {"OUTCAR"})
        with self.limits():
            data = self.parse(path)
        self.assertTrue(data["outcar_read"])
        self.assertTrue(data["converged"])

    def test_moments_from_the_last_tables(self):
        whole = self.parse(os.path.join(SAMPLES, "fe_scf", "vasprun.xml"))
        path = self.copy("fe_scf", {"OUTCAR"})
        with self.limits():
            data = self.parse(path)
        self.assertEqual(data["site_moments"], whole["site_moments"])
        self.assertTrue(data["site_moments"])


class TestLargeOszicar(LargeSidecar):
    def test_skipped_with_a_warning(self):
        path = self.copy("fe_scf", {"OSZICAR"})
        with self.limits(), self.assertLogs(level="WARNING") as logs:
            data = self.parse(path)
        self.assertFalse(data["oszicar_read"])
        self.assertIn("OSZICAR", "".join(logs.output))


if __name__ == "__main__":
    unittest.main()
