"""
tests/test_parser_audit_oszicar.py

The OSZICAR beside vasprun.xml: matched to it within the 8 significant
digits it prints F= with, even for |E| above 1e4 eV, and never misread or
crashed on when its last line is cut short (read while VASP writes it).
The expected magnetizations are OSZICAR's own: fe_scf "mag= 2.0513",
fe_noncolin_scf "mag= -0.0000 -0.0000 2.0217".
"""

import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_oszicar")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")


def read(case, name):
    with open(os.path.join(SAMPLES, case, name), encoding="latin-1") as f:
        return f.read()


class Beside(unittest.TestCase):
    def parse(self, xml, oszicar):
        folder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, folder, True)
        path = os.path.join(folder, "vasprun.xml")
        for name, text in (("vasprun.xml", xml), ("OSZICAR", oszicar)):
            with open(os.path.join(folder, name), "w", encoding="latin-1") as f:
                f.write(text)
        parser = P.VASPParser()
        parser.load_from_memory(xml, path)
        return parser.data


class TestLargeEnergy(Beside):
    SHIFT = -12000.0004

    def test_rounded_f_still_matches(self):
        xml = re.sub(
            r'(<i name="e_(?:fr_energy|wo_entrp|0_energy)">\s*)(-?[\d.]+)',
            lambda m: m.group(1) + "%.8f" % (float(m.group(2)) + self.SHIFT),
            read("fe_scf", "vasprun.xml"),
        )
        # -8.2209639 - 12000.0004 = -12008.2213639, printed with 8 digits.
        oszicar = read("fe_scf", "OSZICAR").replace(
            "F= -.82209639E+01", "F= -.12008221E+05"
        )
        data = self.parse(xml, oszicar)
        self.assertTrue(data["oszicar_read"])
        self.assertAlmostEqual(data["total_magnetization"], 2.0513)


class TestCutLastLine(Beside):
    def test_every_cut_of_a_collinear_line(self):
        xml = read("fe_scf", "vasprun.xml")
        oszicar = read("fe_scf", "OSZICAR")
        start = oszicar.rindex("   1 F=")
        for end in range(start, len(oszicar)):
            with self.subTest(end=end):
                data = self.parse(xml, oszicar[:end])
                self.assertIsNone(data["total_magnetization"])
        self.assertAlmostEqual(self.parse(xml, oszicar)["total_magnetization"], 2.0513)

    def test_noncollinear_cut_after_one_component(self):
        xml = read("fe_noncolin_scf", "vasprun.xml")
        oszicar = read("fe_noncolin_scf", "OSZICAR")
        cut = oszicar.index("-0.0000", oszicar.index("mag=")) + len("-0.0000")
        self.assertIsNone(self.parse(xml, oszicar[:cut])["total_magnetization"])
        self.assertIsNone(self.parse(xml, oszicar[:cut] + "\n")["total_magnetization"])
        whole = self.parse(xml, oszicar)
        self.assertAlmostEqual(whole["total_magnetization"], 2.0217)


if __name__ == "__main__":
    unittest.main()
