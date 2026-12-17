# Changelog

Dates are those of the releases. Bugs that gave wrong results are marked
**Wrong results**, with the versions they affected.

## Unreleased

- The sample OUTCARs no longer hold the POTCAR headers VASP repeats in
  them; a test checks the parser reads the same with a header in place.
- Licence note on the sample outputs (`tests/sample_outputs/NOTICE`).

## 0.2.0 — 2026-12-17

- Post-processing button: projected DOS and fat bands (LORBIT), the
  Gamma-point modes of IBRION 5-8 with IR intensities, an animation and a
  GIF, and the dielectric function (LOPTICS, LEPSILON), all read from
  vasprun.xml.
- Per-site charges and magnetic moments from OUTCAR in the Properties window.
- Energies in eV and forces in eV/Å, VASP's units, instead of the Ry and
  Ry/Bohr of the Quantum ESPRESSO analyzer.

## 0.0.1 — 2026-12-17

- First version, started from the Quantum ESPRESSO Result Analyzer 1.1.1:
  its windows (SCF trace, optimization / MD, forces, cell changes, bands, DOS,
  properties, supercell) read a new parser for VASP's `vasprun.xml`.
- A truncated `vasprun.xml` (a running or stopped job) keeps every complete
  ionic step.
- Dropping `OUTCAR`, `OSZICAR` and VASP's other output files opens the
  `vasprun.xml` beside them.
- The OUTCAR and OSZICAR beside a vasprun.xml give the error VASP stopped
  with, a STOPCAR stop, the relax convergence and the magnetization.
- Checked against 22 VASP 6.5.1 runs provided by kuwahatakazuaki.
- `tools/sanitize_vasp_output.py` prepares sample outputs for the repository
  and refuses POTCAR data.
- Band path names from a line-mode KPOINTS file.
- Light purple window theme.
