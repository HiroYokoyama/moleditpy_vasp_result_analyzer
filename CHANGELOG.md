# Changelog

Dates are those of the releases. Bugs that gave wrong results are marked
**Wrong results**, with the versions they affected.

## 0.2.1 — 2026-12-17

### Wrong results

Each affected 0.0.1 to 0.2.0; recheck these runs.

- **Finite-difference phonons (IBRION 5, 6):** the total energy, the
  structure in the 3D view (and the mode arrows drawn on it), the exported
  structure, the energy terms, the bands, the DOS and the Fermi energy were
  those of the last displaced copy VASP computed, not of the structure.
  They now come from the undisplaced first ionic step; VASP writes no
  eigenvalues for it, so such a run shows none.
- **Linear response (IBRION 7, 8, LEPSILON):** the Energy Terms tab showed
  the last perturbation step's terms (3C-SiC: -312 eV instead of
  -15.05 eV).
- **SCF Trace:** the last electronic steps of every ionic step were left out
  when their energy equalled the final one (an MD run: 84 of 101 steps). The
  trace now matches OSZICAR step for step.
- **Force convergence:** the largest force was the largest Cartesian
  component; VASP tests the norm of each atom's force against a negative
  EDIFFG, so a relax could be shown converged when it was not. Partial
  selective-dynamics flags of a non-orthogonal cell no longer zero
  Cartesian components.
- **Status:** a relax that converged on its last allowed ionic step (NSW)
  was reported "geometry not converged"; an SCF that converged on step NELM
  was reported unconverged.
- **MD temperature with selective dynamics** divided the kinetic energy by
  3N - 3 instead of the number of free coordinates.
- **Non-self-consistent runs (ICHARG >= 10):** their energy and stress were
  shown as the structure's; the stress is now left out and the energy
  marked.

### Other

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
