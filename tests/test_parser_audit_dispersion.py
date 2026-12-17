"""
tests/test_parser_audit_dispersion.py

A van der Waals correction (IVDW) enters the ionic step's energy in
vasprun.xml but not the electronic steps' (h2o_d3_relax: OUTCAR prints
"Edisp (eV) -0.00990"). The SCF of a linear-response run must still be found,
and the correction must show among the energy terms.
"""

import os
import re
import sys
import unittest

sys.path.insert(0, os.path.dirname(__file__))
from _parser_loader import load_standalone_parser

P = load_standalone_parser("vasp_audit_dispersion")
SAMPLES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")
RY = 13.605693122990
#: OUTCAR's "Edisp (eV)" line of h2o_d3_relax.
EDISP_EV = -0.00990


def sample(case):
    with open(os.path.join(SAMPLES, case, "vasprun.xml"), encoding="latin-1") as f:
        return f.read()


def parse(text):
    parser = P.VASPParser()
    parser.load_from_memory(text, "")
    return parser.data


def with_dispersion(text):
    """*text* as VASP writes it with IVDW: the step's own energies shifted by EDISP_EV."""
    text = text.replace("<incar>", '<incar>\n  <i type="int" name="IVDW">    12</i>', 1)
    # The calculation's own <energy> is the first one indented by two blanks.
    start = text.index("\n  <energy>")
    head, tail = text[:start], text[start:]
    tail = re.sub(
        r'(<i name="e_(?:fr_energy|wo_entrp|0_energy)">\s*)(-?[\d.]+)',
        lambda m: m.group(1) + "%.8f" % (float(m.group(2)) + EDISP_EV),
        tail,
        count=3,
    )
    return head + tail


class TestLinearResponseWithDispersion(unittest.TestCase):
    def setUp(self):
        self.data = parse(with_dispersion(sample("sic_phonon_gamma")))

    def test_the_run_ended_normally(self):
        self.assertEqual(self.data["termination_status"], "Terminated normally")
        self.assertEqual(self.data["unconverged_scf"], [])

    def test_trace_is_the_ground_state_scf(self):
        (trace,) = self.data["scf_traces"]
        # OSZICAR of sic_phonon_gamma: the ground state took 15 DAV steps
        # and ended at E = -.15052617E+02 before the linear response.
        self.assertEqual(len(trace["iterations"]), 15)
        self.assertAlmostEqual(trace["converged_energy"], -15.052617, places=5)


class TestDispersionTerm(unittest.TestCase):
    def test_edisp_row_of_a_d3_relax(self):
        data = parse(sample("h2o_d3_relax"))
        terms = {t["label"]: t["value"] for t in data["energy_components"]}
        self.assertAlmostEqual(terms["Edisp"] * RY, EDISP_EV, places=5)
        # With it the terms reach OUTCAR's last TOTEN, -14.22940296 eV.
        self.assertAlmostEqual(
            (terms["e_fr_energy"] + terms["Edisp"]) * RY, -14.22940296, places=5
        )
        self.assertAlmostEqual(data["final_energy_ev"], -14.22940296, places=6)

    def test_no_row_without_a_correction(self):
        data = parse(sample("h2o_relax"))
        labels = [t["label"] for t in data["energy_components"]]
        self.assertNotIn("Edisp", labels)
        self.assertEqual(labels[-1], "e_0_energy")


if __name__ == "__main__":
    unittest.main()
