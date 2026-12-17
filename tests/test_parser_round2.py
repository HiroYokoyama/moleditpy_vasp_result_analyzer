"""
tests/test_parser_round2.py

Second-round parser fixes: damaged k-point rows (V58), the improved dimer and
IRC runs (IBRION 44 and 40, V33), and VASP 6's KPOINTS_OPT eigenvalues (V24).
Expected counts are taken from the XML text with regular expressions, and the
k-point lengths are worked out by hand in the comments; no expected value is
copied from the parser.

The KPOINTS_OPT block is synthetic: no sample has one. Its layout follows the
reading of pymatgen's Vasprun (``<eigenvalues_kpoints_opt>`` inside
``<calculation>``, holding a ``<kpoints>`` and an ``<eigenvalues>`` of the main
blocks' layout, and a ``<dos comment="kpoints_opt">`` beside the main DOS).
"""

import math
import os
import re
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import synthetic
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_parser_round2")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
HAVE_SAMPLES = os.path.isdir(os.path.join(SAMPLES, "si_relax"))


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text, path=""):
    parser = P.VASPParser()
    parser.load_from_memory(text, path)
    return parser


def varray_span(text, name):
    """(start, end) of the rows of ``<varray name=name>``."""
    start = text.index(f'name="{name}"')
    return start, text.index("</varray>", start)


def rows_of(text, name):
    start, end = varray_span(text, name)
    return re.findall(r"<v>([^<]*)</v>", text[start:end])


def replace_row(text, name, n, new):
    """*text* with the text of row *n* (from 0) of a varray replaced by *new*."""
    start, end = varray_span(text, name)
    matches = list(re.finditer(r"<v>([^<]*)</v>", text[start:end]))
    m = matches[n]
    return text[: start + m.start(1)] + new + text[start + m.end(1) :]


def drop_row(text, name, n):
    start, end = varray_span(text, name)
    m = list(re.finditer(r"\s*<v>[^<]*</v>", text[start:end]))[n]
    return text[: start + m.start()] + text[start + m.end() :]


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestDamagedKpointRows(unittest.TestCase):
    """V58: a k-point row without three numbers no longer aborts the load."""

    def setUp(self):
        self.text = sample("si_scf")
        self.n_k = len(rows_of(self.text, "kpointlist"))
        self.good = parse(self.text).data

    def test_short_row_keeps_its_place(self):
        first = rows_of(self.text, "kpointlist")[0].split()
        damaged = replace_row(self.text, "kpointlist", 0, " ".join(first[:2]))
        with self.assertLogs(level="WARNING") as logs:
            data = parse(damaged).data
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertEqual(len(data["bands"]["kpoints"]), self.n_k)
        self.assertTrue(all(math.isnan(v) for v in data["bands"]["kpoints"][0]))
        # Every other k point, and every eigenvalue, is where it was.
        self.assertEqual(data["bands"]["kpoints"][1:], self.good["bands"]["kpoints"][1:])
        self.assertEqual(data["bands"]["eigenvalues"], self.good["bands"]["eigenvalues"])
        self.assertIn("k point(s) 1 without three coordinates", logs.output[0])
        self.assertEqual(len(data["band_warnings"]), 1)

    def test_any_number_dropped_from_any_row_loads(self):
        for name in ("kpointlist", "weights"):
            for n, row in enumerate(rows_of(self.text, name)):
                shorter = " ".join(row.split()[:-1])
                with self.subTest(varray=name, row=n), self.assertLogs(level="WARNING"):
                    data = parse(replace_row(self.text, name, n, shorter)).data
                    self.assertEqual(data["termination_status"], "Terminated normally")

    def test_unreadable_weight_drops_the_weights_not_the_bands(self):
        with self.assertLogs(level="WARNING") as logs:
            data = parse(replace_row(self.text, "weights", 3, " ")).data
        self.assertEqual(data["kpoint_list"], [])
        self.assertEqual(data["band_path_indices"], [])
        self.assertEqual(len(data["bands"]["kpoints"]), self.n_k)
        self.assertIn("weights are unreadable", logs.output[0])

    def test_lost_row_leaves_the_eigenvalues_out(self):
        # 15 coordinates for 16 eigenvalue sets: which set lost its k point is unknown.
        with self.assertLogs(level="WARNING") as logs:
            data = parse(drop_row(self.text, "kpointlist", 5)).data
        self.assertIsNone(data["bands"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        self.assertIn(f"the k-point list has {self.n_k - 1}", logs.output[-1])
        # The energy and structure do not depend on it.
        self.assertEqual(data["final_energy_ev"], self.good["final_energy_ev"])

    def test_empty_eigenvalue_row_keeps_the_band_index(self):
        text = synthetic.si_scf()
        nbands = int(re.search(r'name="NBANDS">(\d+)', text).group(1))
        first = text.index("<r>", text.index("<eigenvalues>"))
        third = first
        for _ in range(2):
            third = text.index("<r>", third + 1)
        damaged = text[: third + 3] + " " + text[text.index("</r>", third) :]
        data = parse(damaged).data
        levels = data["bands"]["eigenvalues"]["none"][0]
        self.assertEqual(len(levels), nbands)
        self.assertTrue(math.isnan(levels[2]))
        self.assertEqual(levels[3], parse(text).data["bands"]["eigenvalues"]["none"][0][3])


def with_ibrion(text, ibrion, nsw=None):
    text = re.sub(r'(<i type="int" name="IBRION">)\s*-?\d+', rf"\g<1>    {ibrion}", text)
    if nsw is not None:
        text = re.sub(r'(<i type="int" name="NSW">)\s*\d+', rf"\g<1>    {nsw}", text)
    return text


@unittest.skipUnless(HAVE_SAMPLES, "no sample outputs")
class TestSaddlePointKinds(unittest.TestCase):
    """V33: IBRION 44 (improved dimer) and 40 (IRC) are no SCF and no relaxation."""

    def test_dimer_is_a_ts_search_of_unknown_convergence(self):
        # si_relax_unconverged used all NSW = 20 steps; its OUTCAR has no
        # "reached required accuracy", which a relax would call not converged.
        data = parse(with_ibrion(sample("si_relax_unconverged"), 44)).data
        self.assertEqual(data["calculation"], "ts-search")
        self.assertIsNone(data["converged"])
        self.assertEqual(data["termination_status"], "Terminated normally")
        # EDIFFG = -0.01 governs the dimer method as it does a relaxation.
        self.assertEqual(
            data["scan_steps"][-1]["convergence"]["max gradient"]["tolerance"], 0.01
        )

    def test_dimer_with_outcar_reaching_the_accuracy(self):
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(SAMPLES, "si_relax", "OUTCAR"), tmp)
            path = os.path.join(tmp, "vasprun.xml")
            with open(path, "w", encoding="latin-1") as f:
                f.write(with_ibrion(sample("si_relax"), 44))
            data = parse(with_ibrion(sample("si_relax"), 44), path).data
        self.assertTrue(data["outcar_read"])
        self.assertIs(data["converged"], True)

    def test_dimer_with_outcar_not_reaching_it_stays_unknown(self):
        folder = os.path.join(SAMPLES, "si_relax_unconverged")
        text = with_ibrion(sample("si_relax_unconverged"), 44)
        with tempfile.TemporaryDirectory() as tmp:
            shutil.copy(os.path.join(folder, "OUTCAR"), tmp)
            data = parse(text, os.path.join(tmp, "vasprun.xml")).data
        self.assertTrue(data["outcar_read"])
        self.assertIsNone(data["converged"])

    def test_irc_is_a_path(self):
        data = parse(with_ibrion(sample("si_relax_unconverged"), 40)).data
        self.assertEqual(data["calculation"], "irc")
        self.assertIs(data["converged"], False)
        self.assertEqual(data["termination_status"], "Terminated normally")
        # No EDIFFG test: the largest force is shown for information only.
        largest = data["scan_steps"][-1]["convergence"]["max gradient"]
        self.assertEqual(largest["converged"], "INFO")
        self.assertNotIn("tolerance", largest)

    def test_without_ionic_steps_both_are_scf(self):
        for ibrion in (40, 44):
            with self.subTest(ibrion=ibrion):
                data = parse(with_ibrion(synthetic.si_scf(), ibrion, nsw=0)).data
                self.assertEqual(data["calculation"], "scf")


# fcc Si, a = 5.43: Γ, halfway, X = (0.5, 0, 0.5) in reciprocal units.
OPT_PATH = [[0.0, 0.0, 0.0], [0.25, 0.0, 0.25], [0.5, 0.0, 0.5]]
# Four valence bands, the top one at 6.0, 5.5, 5.0; the lowest conduction
# band at 7.0, 7.5, 6.6: a 0.6 eV indirect gap from Γ to X, below and above
# the SCF Fermi energy of 6.2 eV.
OPT_LEVELS = [
    [(-5.0, 1.0), (2.0, 1.0), (4.0, 1.0), (6.0, 1.0), (7.0, 0.0), (9.0, 0.0)],
    [(-4.5, 1.0), (2.5, 1.0), (4.0, 1.0), (5.5, 1.0), (7.5, 0.0), (9.0, 0.0)],
    [(-4.0, 1.0), (3.0, 1.0), (4.0, 1.0), (5.0, 1.0), (6.6, 0.0), (9.0, 0.0)],
]


def opt_block(points=OPT_PATH, spins=(OPT_LEVELS,), param="listgenerated"):
    generation = f'    <generation param="{param}">\n    </generation>\n' if param else ""
    text = "  <eigenvalues_kpoints_opt comment=\"kpoints_opt\">\n   <kpoints>\n" + generation
    text += synthetic._varray("kpointlist", points)
    text += synthetic._varray("weights", [[0.0]] * len(points))
    text += "   </kpoints>\n   <eigenvalues>\n    <array>\n     <set>\n"
    for s, per_k in enumerate(spins, start=1):
        text += f'      <set comment="spin {s}">\n'
        for k, levels in enumerate(per_k, start=1):
            text += f'       <set comment="kpoint {k}">\n'
            text += "".join(f"        <r> {e} {o} </r>\n" for e, o in levels)
            text += "       </set>\n"
        text += "      </set>\n"
    return text + "     </set>\n    </array>\n   </eigenvalues>\n  </eigenvalues_kpoints_opt>\n"


#: Its own E-fermi, bisected on the path: never the Fermi energy.
OPT_DOS = '  <dos comment="kpoints_opt">\n   <i name="efermi">99.0</i>\n  </dos>\n'


def with_opt(block, text=None, dos_first=False):
    """si_scf with *block* (and a KPOINTS_OPT DOS) added to its calculation."""
    text = text or synthetic.si_scf()
    if dos_first:
        at = text.index("  <dos>")
        return text[:at] + OPT_DOS + text[at:].replace(" </calculation>", block + " </calculation>", 1)
    return text.replace(" </calculation>", block + OPT_DOS + " </calculation>", 1)


class TestKpointsOpt(unittest.TestCase):
    """V24: the eigenvalues of a VASP 6 KPOINTS_OPT set are read beside the SCF grid's."""

    def test_path_read_and_grid_kept(self):
        plain = parse(synthetic.si_scf()).data
        data = parse(with_opt(opt_block())).data
        opt = data["bands_kpoints_opt"]
        self.assertEqual(len(opt["kpoints"]), 3)
        self.assertTrue(opt["is_path"])
        # Γ to X of fcc: |b1 + b3| / 2 in 2pi/a is 1, and alat = |a1| = a / sqrt 2.
        x = opt["kpoints"][-1]
        self.assertAlmostEqual(math.sqrt(sum(v * v for v in x)), 1 / math.sqrt(2), places=9)
        self.assertEqual(opt["eigenvalues"]["none"][2][4], 6.6)
        # The SCF grid still feeds the gap and the DOS, and the Fermi energy is the SCF's.
        self.assertEqual(data["bands"], plain["bands"])
        self.assertEqual(data["kpoint_list"], plain["kpoint_list"])
        self.assertEqual(data["fermi_energy_ev"], 6.2)
        self.assertIn(["KPOINTS_OPT k points", "3"], data["settings"])
        self.assertEqual(data["band_warnings"], [])

    def test_kpoints_opt_dos_before_the_main_one(self):
        data = parse(with_opt(opt_block(), dos_first=True)).data
        self.assertEqual(data["fermi_energy_ev"], 6.2)
        self.assertIsNotNone(data["bands_kpoints_opt"])

    def test_mesh_and_explicit_lists(self):
        mesh = parse(with_opt(opt_block(param="Gamma"))).data["bands_kpoints_opt"]
        self.assertFalse(mesh["is_path"])
        explicit = parse(with_opt(opt_block(param=None))).data["bands_kpoints_opt"]
        self.assertTrue(explicit["is_path"])

    def test_without_the_block(self):
        self.assertIsNone(parse(synthetic.si_scf()).data["bands_kpoints_opt"])

    def test_mismatched_blocks_are_ignored_with_a_warning(self):
        cases = {
            "spin sets": opt_block(spins=(OPT_LEVELS, OPT_LEVELS)),
            "do not match": opt_block(points=OPT_PATH[:2]),
            "no readable k-point list": opt_block(points=[[0.0, 0.0]] * 3),
        }
        for reason, block in cases.items():
            with self.subTest(reason=reason), self.assertLogs(level="WARNING") as logs:
                data = parse(with_opt(block)).data
                self.assertIsNone(data["bands_kpoints_opt"])
                self.assertIsNotNone(data["bands"])
                self.assertIn(reason, logs.output[-1])
                self.assertTrue(data["band_warnings"][-1].startswith("KPOINTS_OPT"))


if __name__ == "__main__":
    unittest.main()
