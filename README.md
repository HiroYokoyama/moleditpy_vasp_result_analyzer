# MoleditPy VASP Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25331500.svg)](https://doi.org/10.5281/zenodo.25331500)
[![Tests](https://github.com/HiroYokoyama/moleditpy_vasp_result_analyzer/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_vasp_result_analyzer/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_vasp_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_vasp_result_analyzer/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_vasp_result_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_vasp_result_analyzer/releases)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that reads VASP's `vasprun.xml`: one window that loads the result and
puts the structure and its cell in MoleditPy's 3D view, and one window per
kind of result.

VASP is proprietary software. This plugin is an independent project and is not
affiliated with or endorsed by VASP Software GmbH. You need your own licensed copy of
VASP to produce the files it reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick a phonon mode or a relaxation or MD step, and MoleditPy's 3D view follows:
modes as arrows and animation, steps as geometries inside the unit cell.

![TO mode of 3C-SiC at Gamma moving in a 2 x 2 x 2 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/modes.gif)

| MD playback | Relaxation playback |
|---|---|
| ![Molecular dynamics of silicon, energy against step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/md.gif) | ![Water relaxation played back step by step](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/optimization.gif) |

**Main window**: the file, the run's status and the VASP version, one button per
result (enabled when the file holds it), and a supercell control.

![MoleditPy with the analyzer open on a silicon vc-relax run, shown as a 3 x 3 x 3 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/main.png)

| SCF trace | Bands |
|---|---|
| ![Total energy per SCF iteration for bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/scf.png) | ![Silicon band structure along L-Γ-X-W-K, named from KPOINTS, with the valence band maximum and conduction band minimum marked](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/bands.png) |

| DOS | Forces |
|---|---|
| ![Spin-polarized DOS of bcc iron from the eigenvalues in vasprun.xml](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/dos.png) | ![Forces on each atom of a water relax, in eV/Å](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/forces.png) |

| Optimization | Molecular dynamics |
|---|---|
| ![Energy against step for a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/optimization.png) | ![Energy against step for a silicon MD run](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/md.png) |

**Properties**: run settings, energies, energy terms and k points.

![Run settings of a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/properties.png)

**Post-processing**: what VASP wrote into the same `vasprun.xml`.

| Projected DOS | Fat bands |
|---|---|
| ![Projected DOS of bcc iron by element and orbital, spin up and down](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/pdos.png) | ![Silicon bands along L-Γ-X-W-K with the s, p and d weight of each state as the marker size](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/fatbands.png) |

| Dielectric function | Gamma-point modes |
|---|---|
| ![Dielectric function of silicon from LOPTICS](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/epsilon.png) | ![Gamma-point modes of 3C-SiC from DFPT: IR spectrum, mode table and the displacement arrows of the TO mode in a 2 x 2 x 2 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/modes_3d.png) |

All taken from the runs in `tests/sample_outputs`.

## Features

- **Opening files**: File > Open on a `vasprun.xml`, dropping it (or the
  `OUTCAR`, `OSZICAR`, ... beside it) on MoleditPy or on the analyzer window,
  or Extensions > VASP Result Analyzer. Other `.xml` files are passed on to
  whatever else opens them. Large files load in the background and can be
  cancelled.
- **Structure and cell**: the final structure goes into the 3D view with its
  unit cell drawn as a box, and the cell is stored on the molecule for the
  other periodic plugins. A supercell control repeats it a x b x c times.
- **Status**: finished, SCF not converged (NELM reached), geometry not
  converged, stopped by STOPCAR, the error VASP stopped with, or still
  running (a file VASP is still writing keeps every complete ionic step).
  The OUTCAR and OSZICAR beside the vasprun.xml are read when they are of
  the same run, for the error message, STOPCAR, "reached required accuracy"
  and the exact magnetization. An improved dimer run (IBRION 44) is a
  transition-state search, converged only when OUTCAR says so; an IRC run
  (IBRION 40) is shown as a path.
- **Properties**: run settings, energies, energy terms, k points, the
  per-site charge and magnetic moment from OUTCAR, and the space group (with
  the optional spglib).
- **SCF Trace**: the energy of each electronic step, per ionic step.
- **Optimization / MD**: energy, forces and the cell per ionic step;
  temperature and the conserved energy of an MD run; playback and GIF. For
  MD, an RDF / MSD tab: g(r) of any pair of species with the coordination
  number, and the mean squared displacement with a diffusion coefficient.
- **Forces**: per atom, with the fixed components of selective dynamics.
- **Bands** and **DOS**: from the eigenvalues and k-point weights, with the
  band gap. Path names (L, Γ, X, ...) come from a line-mode KPOINTS beside
  the vasprun.xml; the zero-weight path points of a hybrid (HSE) run and the
  KPOINTS_OPT path of VASP 6 are drawn as the band structure. Effective
  masses at the VBM and CBM come from the band curvature along the path.
- **Post-processing** (the button is enabled when the file has the data):
  - **Projected DOS** (LORBIT): by atom, element or orbital, per spin.
  - **Fat bands** (LORBIT): the weight of each orbital as the marker size,
    along a band path or on a mesh, and the orbital charges (OUTCAR's
    "total charge" table).
  - **Gamma-point modes** (IBRION 5-8): frequencies in cm⁻¹, THz and meV,
    IR intensities from the Born charges (LEPSILON or LCALCEPS), ε∞ and the
    ionic part of ε, the displacement arrows in the 3D view, an animation and
    a GIF.
  - **Dielectric function** (LOPTICS, LEPSILON, ALGO=CHI): ε1, ε2 and the
    loss function per Cartesian direction; the ionic ε(ω) of IBRION 7/8
    against cm⁻¹; the screened Coulomb block of ALGO=CHI as ε⁻¹ - 1.
  - **Volumetric data** (CHGCAR, AECCAR0/2, PARCHG, LOCPOT, ELFCAR beside
    the vasprun.xml): the planar average along any cell vector and the
    integral; for LOCPOT the vacuum levels of a slab and the work function;
    charge differences and AECCAR0 + AECCAR2 for Bader analysis; export as
    Gaussian cube or VASP format.
  - **Elastic constants** (IBRION 6, ISIF 3): the tensors from OUTCAR in
    GPa (Voigt order), the Voigt / Reuss / Hill moduli, Young's modulus,
    Poisson's ratio, the anisotropy index and Born stability.
  - **NEB**: open the run's folder (image folders 00, 01, ...) for the
    energy of each image along the reaction coordinate, the barriers and
    each image in the 3D view.

Energies are shown in eV and forces in eV/Å, VASP's own units; the
Optimization / MD window also offers kJ/mol, kcal/mol and Hartree.

## Command line

The plugin also runs without opening a window, through MoleditPy:

```bash
moleditpy -r vasp_result_analyzer parse vasprun.xml                    # summary
moleditpy -r vasp_result_analyzer parse vasprun.xml --json             # the parsed data
moleditpy -r vasp_result_analyzer xyz vasprun.xml --all -o steps.xyz   # every step
```

## Installation

1. Ensure MoleditPy 5 is installed.
2. Download the plugin from the
   [MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=VASP+Result+Analyzer)
   and run `moleditpy --install-plugin vasp_result_analyzer_<version>.zip`,
   or install it with MoleditPy's Plugin Installer.
3. Restart MoleditPy: **VASP Result Analyzer** appears under Extensions.

From a checkout, run `git submodule update --init` and
`python scripts/materialize_shared.py`, then install the
`vasp_result_analyzer` folder as a plugin.

No other plugin is needed.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, matplotlib, Pillow, PySide6, rdkit (all provided by MoleditPy)

## Development

The cell box and the supercell come from
[moleditpy-periodic-shared](https://github.com/HiroYokoyama/moleditpy-periodic-shared),
pinned as the `_periodic_shared` submodule and copied into the package before
testing or packaging:

```bash
git submodule update --init
python scripts/materialize_shared.py
python run_tests.py
```

Real VASP outputs are in `tests/sample_outputs/`, and the tests check the
parser against the OSZICAR and OUTCAR beside each one. Small synthetic files
cover the parser's edge cases. POTCAR files are licensed VASP data and are
never committed. The design is in
[docs/DESIGN.md](docs/DESIGN.md).

`tests/` runs with PySide6 stubbed out, as CI does. `tests_qt/` drives the
real windows under PySide6 (offscreen) on every sample run: each window
opens and is freed when closed, the worker-thread load is cancelled by its
button and by Esc, Save GIF, File > New. It runs locally only, not in CI:

```bash
python run_tests.py tests_qt
```

## Other result analyzers

- [ORCA Result Analyzer](../../../moleditpy_orca_result_analyzer_plugin/): ORCA output
- [Gaussian Result Analyzer](../../../moleditpy_gaussian_result_analyzer/): Gaussian output and formatted checkpoints
- [GAMESS Result Analyzer](../../../moleditpy_gamess_result_analyzer/): GAMESS (US) output
- [Molden Analyzer](../../../moleditpy_molden_analyzer/): Molden files from ORCA, Psi4, PySCF, Molpro, xtb and others
- [Quantum ESPRESSO Result Analyzer](../../../moleditpy_quantum_espresso_result_analyzer/): `pw.x` output and the files of the post-processing programs

## License Note on Sample Output Files

The test fixtures in `tests/sample_outputs/` are input and output files
generated by running [VASP](https://www.vasp.at/) on common textbook
systems.

VASP is proprietary software distributed under its own license. These files
are included solely as test fixtures for the parser. They are **excluded from
this project's LGPL-3.0-or-later license**: they are not source code of this
project and carry no additional redistribution grant beyond what the general
scientific community norm considers acceptable for test data. No POTCAR file
is included, and the POTCAR header VASP repeats in each OUTCAR has been
removed (only the potential's name is left). The volumetric files (CHGCAR,
LOCPOT, ...) are stored gzipped; the tests uncompress them. See [tests/sample_outputs/NOTICE](tests/sample_outputs/NOTICE).

If you need to regenerate these files, you will need your own VASP
installation, license and POTCAR files.

## License & Disclaimer

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).

Provided *as is* without warranty of any kind, and the author assumes no
responsibility or liability for the results. Users are responsible for
checking and validating the results before using them, especially in
publications. If you find a bug, please
[open an issue](https://github.com/HiroYokoyama/moleditpy_vasp_result_analyzer/issues).
