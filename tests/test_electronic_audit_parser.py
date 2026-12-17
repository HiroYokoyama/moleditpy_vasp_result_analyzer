"""
tests/test_electronic_audit_parser.py

Electronic-structure results that were wrong with no error: the E-fermi of a
non-SCF run taken for the Fermi level, the weight-0 path of a hybrid run,
the spin-flip "direct" gap, the k-point weights shown doubled, the insulator
electron count, and corner lines of a line-mode KPOINTS. Expected values come
from VASP's own OUTCAR/EIGENVAL beside each sample, or are worked out by hand.
"""

import importlib
import os
import re
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_electronic_audit_parser")
bandgap = importlib.import_module(P.__package__ + ".bandgap")
klabels = importlib.import_module(P.__package__ + ".klabels")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "au_soc_bands"))


def parse_text(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser.data


def parsed(case):
    path = os.path.join(SAMPLES, case, "vasprun.xml")
    with open(path, encoding="latin-1") as f:
        return parse_text(f.read(), path)


def outcar_efermi(case):
    """The last ``E-fermi :`` value VASP printed in OUTCAR."""
    with open(os.path.join(SAMPLES, case, "OUTCAR"), encoding="latin-1") as f:
        values = re.findall(r"E-fermi :\s*(-?\d+\.\d+)", f.read())
    return float(values[-1])


def eigenval_band_max(case, band):
    """The highest eigenvalue of *band* (1-based) in EIGENVAL, read directly."""
    with open(os.path.join(SAMPLES, case, "EIGENVAL"), encoding="latin-1") as f:
        lines = f.read().splitlines()
    best = None
    for line in lines[7:]:
        fields = line.split()
        if len(fields) >= 3 and fields[0] == str(band):
            value = float(fields[1])
            best = value if best is None else max(best, value)
    return best


def hse_text():
    """An SCF run listing the grid with weights, then a path with weight 0."""
    grid = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
    path = [[0.0, 0.0, 0.0], [0.25, 0.0, 0.25], [0.5, 0.0, 0.5]]
    kpoints = grid + path
    weights = [0.25, 0.75, 0.0, 0.0, 0.0]
    levels = [
        [(-5.0 + i + 0.1 * k, 1.0 if i < 4 else 0.0) for i in range(6)]
        for k in range(len(kpoints))
    ]
    block = (
        " <kpoints>\n"
        + synthetic._varray("kpointlist", kpoints)
        + synthetic._varray("weights", [[w] for w in weights])
        + " </kpoints>\n"
    )
    return (
        synthetic._HEADER
        + block
        + synthetic._params(synthetic._si_params(LHFCALC=("logical", "T")))
        + synthetic._atominfo(["Si", "Si"])
        + synthetic._structure(synthetic.SI_CELL, synthetic._SI_FRAC, "initialpos")
        + synthetic._calculation(
            synthetic.SI_CELL,
            synthetic._SI_FRAC,
            [-10.851],
            [[0.0] * 3] * 2,
            eigen=[levels],
            efermi=-1.5,
        )
        + synthetic._structure(synthetic.SI_CELL, synthetic._SI_FRAC, "finalpos")
        + "</modeling>\n"
    )


class TestWeights(unittest.TestCase):
    """E6: VASP's weight is kept beside the one with the spin factor."""

    def test_vasp_weight_kept(self):
        data = parse_text(synthetic.text("si_scf.xml"))
        self.assertEqual([p["vasp_weight"] for p in data["kpoint_list"]], [0.25, 0.75])
        # The DOS still integrates to the electron count with the factor 2.
        self.assertAlmostEqual(sum(p["weight"] for p in data["kpoint_list"]), 2.0)


if __name__ == "__main__":
    unittest.main()
