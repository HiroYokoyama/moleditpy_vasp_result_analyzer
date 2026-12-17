"""
tests/test_vasp_kpoints.py

The band window's path names from a VASP line-mode KPOINTS file
(klabels.read_input_path), loaded without the Qt package.
"""

import importlib.util
import os
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PACKAGE = os.path.join(os.path.dirname(HERE), "vasp_result_analyzer")


def _load_klabels():
    name = "_vasp_klabels_pkg"
    pkg = types.ModuleType(name)
    pkg.__path__ = [PACKAGE]
    sys.modules[name] = pkg
    for module in ("constants", "klabels"):
        spec = importlib.util.spec_from_file_location(
            f"{name}.{module}", os.path.join(PACKAGE, f"{module}.py")
        )
        loaded = importlib.util.module_from_spec(spec)
        sys.modules[f"{name}.{module}"] = loaded
        spec.loader.exec_module(loaded)
    return sys.modules[f"{name}.klabels"]


K = _load_klabels()
SI_BANDS = os.path.join(HERE, "sample_outputs", "si_bands")

JUMPING = """X-U|K-G
10
Line-mode
Reciprocal
0.5 0.0 0.5 ! X
0.625 0.25 0.625 ! U

0.375 0.375 0.75 ! K
0.0 0.0 0.0 ! Gamma
"""


class TestLineMode(unittest.TestCase):
    def test_kpoints_beside_the_vasprun_comes_first(self):
        path = os.path.join("run", "vasprun.xml")
        self.assertEqual(K.input_candidates(path)[0], os.path.join("run", "KPOINTS"))

    @unittest.skipUnless(os.path.isdir(SI_BANDS), "no sample outputs")
    def test_silicon_path(self):
        path = K.read_input_path(os.path.join(SI_BANDS, "KPOINTS"), 80)
        self.assertEqual(
            path["labels"],
            {0: "L", 19: "Γ", 20: "Γ", 39: "X", 40: "X", 59: "W", 60: "W", 79: "K"},
        )
        self.assertEqual(path["jumps"], set())

    def test_jump_and_comment_labels(self):
        with tempfile.TemporaryDirectory() as folder:
            name = os.path.join(folder, "KPOINTS")
            with open(name, "w", encoding="utf-8") as f:
                f.write(JUMPING)
            path = K.read_input_path(name, 20)
            self.assertEqual(path["labels"], {0: "X", 9: "U", 10: "K", 19: "Γ"})
            self.assertEqual(path["jumps"], {9})
            # A different number of k points is another run's file.
            self.assertIsNone(K.read_input_path(name, 21))

    def test_automatic_mesh_has_no_path(self):
        with tempfile.TemporaryDirectory() as folder:
            name = os.path.join(folder, "KPOINTS")
            with open(name, "w", encoding="utf-8") as f:
                f.write("mesh\n0\nGamma\n8 8 8\n0 0 0\n")
            self.assertIsNone(K.read_input_path(name, 29))


if __name__ == "__main__":
    unittest.main()
