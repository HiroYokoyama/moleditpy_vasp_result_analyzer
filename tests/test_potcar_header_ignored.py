"""
tests/test_potcar_header_ignored.py

The sample OUTCARs have their POTCAR headers removed
(tools/sanitize_vasp_output.py). A real OUTCAR has them, so the parser must
read the same results with the header in place: put a header of the same
shape (invented values) back where each one was, and compare.
"""

import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_header_parser")

SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
MARKER = "   POTCAR_HEADER_REMOVED"

#: OUTCAR's echo of a POTCAR header, line for line as VASP 6.5.1 writes it,
#: with invented values and placeholder copyright lines.
HEADER = """\
   SHA256 =  0000000000000000000000000000000000000000000000000000000000000000 Xx/POTCAR
   COPYR  = (c) Copyright 01Jan2000 Test Author
   COPYR  = Placeholder for the second copyright line.
   COPYR  = Placeholder for the third copyright line.
   VRHFIN =Xx: s2p2
   LEXCH  = PE
   EATOM  =   100.0000 eV,    7.3500 Ry

   TITEL  = PAW_PBE Xx 01Jan2000
   LULTRA =        F    use ultrasoft PP ?
   IUNSCR =        1    unscreen: 0-lin 1-nonlin 2-no
   RPACOR =    1.500    partial core radius
   POMASS =   10.000; ZVAL   =    4.000    mass and valenz
   RCORE  =    1.900    outmost cutoff radius
   RWIGS  =    2.000; RWIGS  =    1.058    wigner-seitz radius (au A)
   ENMAX  =  200.000; ENMIN  =  150.000 eV
   ICORE  =        2    local potential
   LCOR   =        T    correct aug charges
   LPAW   =        T    paw PP
   EAUG   =  300.000
   DEXC   =    0.000
   RMAX   =    1.950    core radius for proj-oper
   RAUG   =    1.300    factor for augmentation sphere
   RDEP   =    1.990    radius for radial grids
   RDEPT  =    1.830    core radius for aug-charge

   Atomic configuration
    2 entries
     n  l   j            E        occ.
     1  0  0.50     -10.0000   2.0000
     2  1  0.50      -5.0000   2.0000
   Description
     l       E           TYP  RCUT    TYP  RCUT
     0    -10.0000000     23  1.900
     1     -5.0000000     23  1.900
  local pseudopotential read in
  partial core-charges read in
  partial kinetic energy density read in
  atomic valenz-charges read in
  non local Contribution for L=           0  read in
    real space projection operators read in
  non local Contribution for L=           1  read in
    real space projection operators read in
    PAW grid and wavefunctions read in"""

#: What the parser takes from OUTCAR (and OSZICAR) beside a vasprun.xml.
KEYS = (
    "termination_status",
    "error",
    "stopped_by_stopcar",
    "converged",
    "outcar_read",
    "oszicar_read",
    "site_moments",
    "total_magnetization",
    "final_energy_ev",
)

CASES = (
    "fe_scf",
    "fe_noncolin_scf",
    "si_error",
    "si_aborted",
    "si_relax",
    "si_relax_unconverged",
    "si_scf_unconverged",
    "h2o_relax",
    "sic_phonon_gamma",
)


def parse_in(folder):
    path = os.path.join(folder, "vasprun.xml")
    parser = P.VASPParser()
    with open(path, encoding="latin-1") as f:
        parser.load_from_memory(f.read(), path)
    return {key: parser.data.get(key) for key in KEYS}


@unittest.skipUnless(os.path.isdir(os.path.join(SAMPLES, "si_scf")), "no sample outputs")
class TestPotcarHeaderIsIgnored(unittest.TestCase):
    def test_same_results_with_the_header_back(self):
        for case in CASES:
            with self.subTest(case=case), tempfile.TemporaryDirectory() as tmp:
                src = os.path.join(SAMPLES, case)
                for name in ("vasprun.xml", "OSZICAR"):
                    if os.path.isfile(os.path.join(src, name)):
                        shutil.copy(os.path.join(src, name), tmp)
                with open(os.path.join(src, "OUTCAR"), encoding="utf-8") as f:
                    outcar = f.read()
                self.assertIn(MARKER, outcar)
                with open(os.path.join(tmp, "OUTCAR"), "w", encoding="utf-8") as f:
                    f.write(outcar.replace(MARKER, HEADER))
                with_header = parse_in(tmp)
                self.assertTrue(with_header["outcar_read"])
                self.assertEqual(with_header, parse_in(src))

    def test_header_alone_gives_no_error_or_stop(self):
        # An OUTCAR that holds a header and nothing else of note.
        with tempfile.TemporaryDirectory() as tmp:
            src = os.path.join(SAMPLES, "si_scf")
            shutil.copy(os.path.join(src, "vasprun.xml"), tmp)
            with open(os.path.join(src, "OUTCAR"), encoding="utf-8") as f:
                outcar = f.read()
            with open(os.path.join(tmp, "OUTCAR"), "w", encoding="utf-8") as f:
                f.write(outcar.replace(MARKER, HEADER))
            data = parse_in(tmp)
            self.assertIsNone(data["error"])
            self.assertFalse(data["stopped_by_stopcar"])
            self.assertEqual(data["termination_status"], "Terminated normally")


if __name__ == "__main__":
    unittest.main()
