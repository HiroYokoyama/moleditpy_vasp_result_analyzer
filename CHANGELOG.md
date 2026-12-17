# Changelog

Dates are those of the releases. Bugs that gave wrong results are marked
**Wrong results**, with the versions they affected.

## 0.0.1 — unreleased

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
