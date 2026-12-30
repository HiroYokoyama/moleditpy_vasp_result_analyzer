# Changelog

Dates are those of the releases. Bugs that gave wrong results are marked
**Wrong results**, with the versions they affected.

## 0.4.6 — 2026-12-30

### Fixed

- **Opening another output file starts a new document in MoleditPy**, as its own File > Open does:
  - A molecule that was not saved was replaced without a question. MoleditPy now asks whether to save it; Cancel leaves everything as it was.
  - The 2D drawing, the 3D constraints and the undo history of the molecule before stayed behind the new structure. They are cleared now.
  - Windows of other plugins that show the molecule before can close with it, as on File > New.
  - Nothing of this happens when the same file is read again.

## 0.4.5 — 2026-12-25

### Wrong results

- **Band gap of a hybrid or KPOINTS_OPT band path** (0.4.4 and earlier): a
  semiconductor was called a metal when the valence band maximum of the path
  lay above the Fermi energy, which comes from the SCF mesh only (#19).
- **SCF convergence** (0.4.4 and earlier): a step that used all NELM electronic
  steps passed as converged when only the total energy change was below EDIFF.
  VASP also tests the band-energy change, which is now read from OUTCAR or
  OSZICAR; without them the status says that the convergence is unknown (#20).
- **Projected DOS of a non-SCF band run** (ICHARG >= 10; 0.4.4 and earlier):
  zeroed at that run's own E-fermi and labelled E - E_F. It now has the zero of
  the Bands and Fat bands windows, named on the axis (#21).
- **Effective mass beside a corner of the path** (0.4.4 and earlier): fitted
  across two directions. That side now has no value (#22).
- **Fat bands of a path with few points per segment** (0.4.4 and earlier): a
  jump of the path was drawn as a step and added to the path length (#23).

## 0.4.4 — 2026-12-25

- Trajectory window: the box shown for the point under the mouse was cut off at the right
  and top edges of the graph. It now opens on the side where it fits.
- The box stayed open after the mouse had left the graph.

## 0.4.3 — 2026-12-23

- The unit-cell box and the supercells use moleditpy-periodic-shared 1.6.0
  (1.4.0 before), as the input generators do. No result, box or supercell of
  this plugin changes.

## 0.4.2 — 2026-12-23

The findings of a scan of the whole plugin (issue #15).

### Wrong results

- **Projected DOS of a run with KPOINTS_OPT** (0.4.1 and earlier): the DOS of
  the KPOINTS_OPT points, often a band path, was shown instead of the SCF
  mesh's.
- **Energy (σ→0) with a van der Waals correction** (IVDW; 0.4.1 and earlier):
  the dispersion energy was missing. The Energy Terms tab marks the electronic
  steps' totals "SCF only" beside the ionic step's TOTEN.
- **Fat bands of a non-SCF band run** (ICHARG >= 10; 0.4.1 and earlier): zeroed
  at that run's own E-fermi and labelled E - E_F. They now have the zero of
  the Bands window, named on the axis.
- **Volumetric data** (0.4.1 and 0.4.0): after a file that could not be read,
  the previous grid was drawn and exported under its name.
- **Band gap of a run with degenerate spin channels** (0.4.1 and earlier): the
  last printed digit could make it "spin-flip".
- **`xyz` on the command line** (0.4.1 and earlier): the last step's energy was
  written on an MD run's final positions, which VASP never computed.
- **Runs with an ML force field** (ML_LMLFF; 0.4.1 and earlier): the steps made
  by the force field were left out, so an on-the-fly training run lost most of
  its steps and had a wrong time axis, and a pure force-field run had none.
  With ML_OUTBLOCK the steps keep their real numbers and times. Positions that
  vasprun.xml does not hold are read from the run's XDATCAR.
- **Fixed moment** (NUPDOWN; 0.4.1 and earlier): the Fermi energy of one spin
  was used for both, in the gap, bands, DOS and projected DOS. Both are read
  from the OUTCAR; without it the plugin says that only one is known.
- **MD with the Langevin thermostat or a moving cell** (0.4.1 and earlier): the
  temperature was divided by too few degrees of freedom (325 instead of 283 K
  in an 8-atom cell), and the cell's kinetic energy was missing.
- **Relaxation under a target pressure** (PSTRESS; 0.4.1 and earlier): the
  enthalpy F + PV was labelled free energy, and Energy (σ→0) had PV added.

### Fixed

- A cell relaxation that used all NSW steps, with no OUTCAR to tell, is
  "convergence unknown" and no longer "geometry not converged". So is a
  conjugate-gradient one with an energy criterion whose last change is larger.
- GW runs are named so, with a "Quasiparticle gap (GW)", and one exact
  diagonalization (ALGO = Exact, NELM = 1) is no longer an "SCF not converged".
- Forces of a finite-difference phonon run with partly fixed atoms: the fixed
  directions are x, y, z, along which VASP displaces.
- The VBM row names the top one of touching bands (band 4 of silicon, not 2).
- `vasprun.xml.relax1` is read with its own `OUTCAR.relax1` and
  `OSZICAR.relax1`, and listed by Select from Directory and the Open dialog.
- The OUTCAR beside a `vasprun.xml` given without a folder is found. The
  elastic constants offered for `vasprun.xml.relax1` are those of
  `OUTCAR.relax1`, not of the later run's `OUTCAR`.
- **File > New** with a modes window open no longer brings the old structure
  back; closing the NEB window puts the run's structure back.
- A cancelled or failed load keeps the open file's windows; loading a file no
  longer draws the old one once more.
- **Attach Unit Cell** keeps the step the Optimization / MD or Forces window shows,
  the arrows or animation of the modes window, and the image of the NEB window.
- **Forces**: opens on the final entry of MD and SCF runs; Reload from File
  closes the windows of the old data and follows the final step; the table says
  that it shows the forces on the free directions and marks fixed cell vectors;
  the threshold is labelled on the axis of the graph, and a closed graph stays
  closed.
- **Optimization / MD**: the absolute energy is in eV, the window has the light
  theme of the others, and the RDF / MSD tab computes once per value entered.
- "Export cube..." without a file does nothing instead of raising an error.
- Command line: energies in eV only, and "Force norm (all atoms)" instead of
  "Total force".
- Windows: a folder named like an `.xml` file is passed on without an error
  message, and piping the command line's output into a program that stops
  reading early gives no traceback.

## 0.4.1 — 2026-12-21

### Fixed

- **PDOS and Fat bands with two spin Fermi energies**: `PDOSDialog` now uses
  `fermi_energies_ev` when present and marks both spin Fermi levels in their
  channel colours; `FatBandsDialog` shifts by the selected spin channel's own
  Fermi energy.
- **Axis labels when E_F = 0.0 eV**: `PDOSDialog` and `FatBandsDialog` now
  show `E - E_F (eV)` whenever "Zero at E_F" is checked, even when the Fermi
  energy is 0.0 eV.

## 0.4.0 — 2026-12-18

### Added

- **RDF / MSD** tab in the Optimization / MD window of an MD run: g(r) of
  any pair of species with the running coordination number, and the mean
  squared displacement per species with a diffusion coefficient from its
  slope. Equilibration steps can be skipped; both export to CSV. Positions
  are unwrapped across the cell faces; g(r) agrees with ASE to 1e-10, also
  for triclinic cells. Computed when the tab is first shown; g(r) averages
  at most 100 steps spread evenly over a long run.
- **Effective masses** at the VBM and CBM under the band structure, from the
  curvature of the band along the path on each side of the edge, named by
  the KPOINTS labels. Values the path is too coarse for, or where the edge
  lies between path points, are shown in brackets. Where bands touch at
  the edge (a cubic semiconductor's VBM) the outer band is followed (the
  heavy hole) and the text says so.
- **Space group** row in Properties (spglib, optional, any version; left out
  without it and for a molecule in a box).
- **Volumetric data** (CHGCAR, AECCAR0/2, PARCHG, LOCPOT, ELFCAR beside the
  vasprun.xml), in Post-processing: the planar average along any cell
  vector, the integral (electrons) and range, and for LOCPOT the vacuum
  level on both sides of a slab and the work function with the run's
  E-fermi, warning when the vacuum has no plateau or the SCF did not
  converge. Charge differences (whole system minus its parts, same grid)
  and AECCAR0 + AECCAR2 for Bader's program; export as Gaussian cube or as
  a VASP file. Checked against pymatgen (CHGCAR, ELFCAR, LOCPOT planar
  average, work function within 2 meV).
- **Elastic constants** from OUTCAR (IBRION 6, ISIF 3): the total, clamped
  and ionic tensors in GPa and Voigt order (OUTCAR prints XX YY ZZ XY YZ ZX
  in kBar), the Voigt / Reuss / Hill bulk and shear moduli, Young's
  modulus, Poisson's ratio, the anisotropy index and Born stability;
  identical to pymatgen's ElasticTensor.
- **NEB**: the energy of each image along the reaction coordinate (joined
  by straight lines: nothing between the images is computed), the tangent
  force of each image, the forward and reverse barriers from the highest
  image, and each image in the 3D view. Opens from a NEB run's
  folder (Select from Directory, or dropping it) or from a file in an image
  folder; matches pymatgen's NEBAnalysis.

## 0.3.2 — 2026-12-18

### Other

- README: the sample outputs are described in general terms, and the
  spelling of "license" is fixed. No code changes.

## 0.3.1 — 2026-12-18

### Other

- README: installation from the Plugin Explorer, a disclaimer, and an
  up-to-date feature list. No code changes.

## 0.3.0 — 2026-12-17

No longer marked as under development: the parser and readers are checked
against 35 real VASP 6.5.1 runs, and every window has been opened on each of
them under PySide6.

### Other

- Citation file and DOI badge (Zenodo, 10.5281/zenodo.25331500).
- The plugin description lists the post-processing windows.

## 0.2.3 — 2026-12-17

### Other

- README badges: tests, version, downloads and sponsor. The release is
  archived on Zenodo.

## 0.2.2 — 2026-12-17

### Wrong results

Each affected 0.0.1 to 0.2.1; recheck these runs.

- **Non-self-consistent band runs (ICHARG >= 10):** the bands were zeroed at
  that run's own E-fermi, which along a band path is not the Fermi level
  (fcc Au: 0.84 eV off the SCF run's). An insulator is now zeroed at the
  VBM; a metal's reference is labelled as the non-SCF run's E-fermi, also in
  Properties and the command line.
- **Dielectric function of a DFPT run (LEPSILON, IBRION 7, 8):** the block
  VASP writes after `dielectric_ion` is the ionic ε(ω) on a 2π·THz axis; it
  was shown as the electronic ε(ω) against eV, with an EELS. It is now named
  as the ionic function on a cm⁻¹ axis, without EELS, beside a total
  ε∞ + ionic variant.
- **VASP 5 optics (LOPTICS):** the two unlabelled blocks overwrote each
  other under one name; both are kept.
- **Cell relaxations (ISIF >= 3):** convergence was decided from the forces
  alone, so a vc-relax whose stress was still far from zero read as
  converged. Without OUTCAR's verdict it is now "convergence unknown", and
  each step shows its largest stress component as Cell Grad.
- **Linear response with a dispersion correction:** the run was reported
  "SCF not converged" and Edisp was missing from the energy terms.
- **MD time axis:** every step was one POTIM late; step 1 is now t = 0.
- **Last ionic step with a non-finite energy or no structure:** the previous
  step was shown as the final one with "Terminated normally".
- **ISPIN = 2 band gap between spin channels** was called "direct"; it is
  now "spin-flip", with the smallest same-spin direct gap beside it.
- **Insulator DOS electron count** at the Fermi energy (H2O: 7.85 instead of
  8): an insulator is now counted mid-gap.
- **k-point weights** in Properties were twice VASP's for ISPIN = 1.
- **Hybrid-functional band structures** (zero-weight k points in one run)
  were not drawn as a path.
- **Fat bands** and short line-mode KPOINTS segments dropped path jumps.
- **IBRION 44 (improved dimer) and IBRION 40 (IRC)** were called SCF runs.
  They are now a saddle-point search and an IRC path. A dimer run is never
  called an optimized structure, and its convergence is unknown unless
  OUTCAR says the required accuracy was reached.
- **ALGO=CHI / GW dielectric blocks:** "screened Coulomb potential" is
  ε⁻¹ - 1 (in si_chi_inverse, 1/ε - 1 of the macroscopic block at every
  frequency) and was drawn as ε with an EELS; it is now labelled ε⁻¹ - 1,
  without EELS. The block VASP labels "INVERSE MACROSCOPIC DIELECTRIC
  TENSOR" is, despite the name, ε itself (15.35 at 0 eV for Si) and is
  shown as ε, with its EELS.
- **Selective dynamics on a skew cell:** VASP's flags fix fractional
  coordinates, in Direct and Cartesian POSCARs alike, and VASP tests EDIFFG
  on the force left once the fixed cell-vector parts are removed. Partly
  fixed atoms of a non-orthogonal cell were taken as free, so the largest
  force and the verdict without OUTCAR were wrong (si_seldyn_direct: 0.82
  eV/Å shown where VASP saw 0.009 and stopped). Each step now matches VASP.
- **A k-point row with fewer than three numbers** crashed the band reader,
  and an unreadable eigenvalue row moved every band above it down by one.
  Such rows keep their place as NaN, and band data whose counts do not
  match is left out with a note in Properties.

### Errors

- An ALGO=CHI run read as "ionic step 1 has no readable structure": its
  calculation holds no structure, energy or SCF steps, and is no ionic step.

- A vasprun.xml cut inside an element no longer crashes the parser; a
  malformed one is reported with its line and column instead of
  "Running"; an empty file reads "nothing written yet".
- An OUTCAR over 50 MB is read from its start and end instead of skipped.
- Opening or dropping a file that fails to parse shows the error and tells
  MoleditPy it was not opened.
- Save GIF in the Optimization / MD window works; GIF frame delays are at
  least 20 ms.
- File > New no longer brings the old structure back from the trajectory
  window; a supercell carries its own lattice as its cell record; a drawing
  failure is no longer reported as a successful load.
- Forces' Reload from File refreshes the whole parser and the main window.
- `parse --json` writes null for non-finite numbers; ordinary command-line
  failures print a message, not a traceback; the command line runs without
  PySide6 and accepts OUTCAR and other sibling files.
- POSCAR export keeps the run's species groups.
- An unreadable number in DOSCAR / PROCAR / optics blocks reads as NaN
  instead of shifting rows or crashing.
- vasprun.xml is read on a worker thread, so the window stays responsive
  and Cancel stops the load within a fraction of a second. A file opened
  during a load gets a "still loading" message.
- Esc in the modes window runs its close cleanup, so the animation stops.
- Closed analysis and post-processing windows are freed with their data.
- Save GIF samples runs of more than 500 steps (every Nth step, shown in
  the dialog), so a long MD run no longer holds every frame in memory.

### Other

- VASP terms (NELM, EDIFF, KPOINTS, NBANDS, free energy F) replace Quantum
  ESPRESSO wording left from the fork.
- `run_tests.py` keeps to tests/ when only options are given; the sanitizer
  replaces `--host` names as whole words and reports cluster paths; the
  release workflow passes its version input through the environment; the
  test harness no longer leaves a PySide6 stub in `sys.modules`.
- VASP 6 KPOINTS_OPT band structures are drawn in the Bands window; the
  gap, DOS and Fermi level still come from the SCF grid.
- CI installs RDKit, and the molecule handed to MoleditPy, the MD and Cell
  tabs and the copyable tables have tests. The release workflow names the
  asset it builds.
- Thirteen VASP 6.5.1 runs were added to tests/sample_outputs, and the
  audit items checked before only on synthetic data are tested on them:
  the improved dimer method and IRC, KPOINTS_OPT, the ALGO=CHI blocks, the
  spin-flip gap (triplet O2), the fat-band path jump, the GIF frames of a
  510-step MD, the HSE band path, selective dynamics, the MD temperature
  with fixed atoms, and the Born-charge orientation (alpha-quartz, against
  VASP's ionic dielectric tensor).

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
- License note on the sample outputs (`tests/sample_outputs/NOTICE`).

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
- Checked against 22 real VASP 6.5.1 runs (`tests/sample_outputs/`).
- `tools/sanitize_vasp_output.py` prepares sample outputs for the repository
  and refuses POTCAR data.
- Band path names from a line-mode KPOINTS file.
- Light purple window theme.
