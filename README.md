# VASP Result Analyzer for MoleditPy

[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)

> **Under development.** The parser is checked against 22 VASP 6.5.1 runs
> (energies, MD temperatures, magnetization and status agree with OSZICAR
> and OUTCAR), but the windows still show Ry and Ry/Bohr and several VASP
> results (PDOS, phonon modes, optics) have no window yet.

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that reads VASP's `vasprun.xml` and shows it the way the Gaussian,
GAMESS, ORCA and Quantum ESPRESSO result analyzers do: one window that loads
the result and puts the structure and its cell in MoleditPy's 3D view, and one
window per kind of result. It started as a copy of the
[Quantum ESPRESSO Result Analyzer](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer).

![MoleditPy with the analyzer open on a silicon vc-relax run, shown as a 3 x 3 x 3 supercell](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/main.png)

| | |
|---|---|
| ![Total energy per SCF iteration for bcc iron](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/scf.png) | ![Silicon band structure along L-Γ-X-W-K, named from KPOINTS, with the valence band maximum and conduction band minimum marked](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/bands.png) |
| ![Spin-polarized DOS of bcc iron from the eigenvalues in vasprun.xml](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/dos.png) | ![Forces on each atom of a water relax, in Ry/Bohr](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/forces.png) |
| ![Energy against step for a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/optimization.png) | ![Energy against step for a silicon MD run](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/md.png) |

![Run settings of a silicon vc-relax](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_vasp_result_analyzer/main/img/properties.png)

## Features

- **Opening files**: File > Open on a `vasprun.xml`, dropping it (or the
  `OUTCAR`, `OSZICAR`, ... beside it) on MoleditPy or on the analyzer window,
  or Extensions > VASP Result Analyzer. Other `.xml` files are passed on to
  whatever else opens them.
- **Bands**: path names (L, Γ, X, ...) from a line-mode KPOINTS beside the
  vasprun.xml.
- **Status**: finished, SCF not converged (NELM reached), geometry not
  converged, stopped by STOPCAR, the error VASP stopped with, or still
  running: a file VASP is still writing keeps every complete ionic step. The
  OUTCAR and OSZICAR beside the vasprun.xml are read when they are of the
  same run (error message, STOPCAR, "reached required accuracy", the exact
  magnetization).
- **Structure and cell**: the final structure goes into the 3D view with its
  unit cell drawn as a box, and the cell is stored on the molecule for the
  other periodic plugins. A supercell control repeats it a x b x c times.
- **SCF Trace**: the energy of each electronic step, per ionic step.
- **Optimization / MD**: energy, forces and the cell per ionic step;
  temperature and the conserved energy of an MD run.
- **Forces**: per atom, with the fixed components of selective dynamics.
- **Bands** and **DOS**: from the eigenvalues and k-point weights.
- **Properties**: run settings, energies, energy terms, k points.
- **Command line**: `moleditpy -r vasp_result_analyzer parse vasprun.xml`
  prints a summary (`--json` the parsed data); `xyz` writes the structure.

The windows came from the Quantum ESPRESSO analyzer and still show **Ry** and
**Ry/Bohr**; the parser converts VASP's eV and eV/Angstrom. Showing VASP's own
units is planned (see [docs/DESIGN.md](docs/DESIGN.md)).

## Installation

Not released yet. From a checkout:

```bash
git submodule update --init
python scripts/materialize_shared.py
```

then install the `vasp_result_analyzer` folder as a plugin.

Requires MoleditPy 5. No other plugin is needed.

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

Real VASP 6.5.1 outputs of textbook systems, kindly provided by
[kuwahatakazuaki](https://github.com/kuwahatakazuaki), are in
`tests/sample_outputs/`, cleaned with `tools/sanitize_vasp_output.py`;
`tests/test_real_outputs.py` checks the parser against the OSZICAR and
OUTCAR beside each one. Small synthetic files (`tests/synthetic.py`,
invented numbers) cover the parser's edge cases. POTCAR
files are licensed VASP data and are never committed. The design is in
[docs/DESIGN.md](docs/DESIGN.md).

## License

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).
