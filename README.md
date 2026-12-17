# VASP Result Analyzer for MoleditPy

[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)

> **Under development.** The windows work on `vasprun.xml`, but they have
> not yet been checked against a set of VASP runs made for this plugin.
> Until then, compare what they show with VASP's own files.

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor)
plugin that reads VASP's `vasprun.xml` and shows it the way the Gaussian,
GAMESS, ORCA and Quantum ESPRESSO result analyzers do: one window that loads
the result and puts the structure and its cell in MoleditPy's 3D view, and one
window per kind of result. It started as a copy of the
[Quantum ESPRESSO Result Analyzer](https://github.com/HiroYokoyama/moleditpy_quantum_espresso_result_analyzer).

## Features

- **Opening files**: File > Open on a `vasprun.xml`, dropping it (or the
  `OUTCAR`, `OSZICAR`, ... beside it) on MoleditPy or on the analyzer window,
  or Extensions > VASP Result Analyzer. Other `.xml` files are passed on to
  whatever else opens them.
- **Status**: finished, SCF not converged (NELM reached), geometry not
  converged (NSW reached), or still running / stopped early: a file VASP is
  still writing keeps every complete ionic step.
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

The tests use small **synthetic** vasprun.xml files written by
`tests/synthetic.py`; their numbers are invented. Real VASP outputs of
textbook systems, kindly provided by
[kuwahatakazuaki](https://github.com/kuwahatakazuaki), go into
`tests/sample_outputs/` after
`tools/sanitize_vasp_output.py` has removed hosts, users and paths. POTCAR
files are licensed VASP data and are never committed. The design is in
[docs/DESIGN.md](docs/DESIGN.md).

## License

LGPL-3.0-or-later. See [LICENSING.md](LICENSING.md).
