# VASP Result Analyzer: design

A MoleditPy plugin that reads VASP's `vasprun.xml` and shows it the way the
Gaussian, GAMESS, ORCA and Quantum ESPRESSO result analyzers show theirs: one
hub window that loads the result, puts the structure in the main 3D view, and
opens one window per kind of result.

Status: **under development (0.1.0)**. Started from the Quantum ESPRESSO
Result Analyzer 1.1.1: its hub, windows, CLI, supercell, settings file and
test harness were kept; its pw.x parser and post-processing windows were
replaced or removed.

## Principles

Those of the Quantum ESPRESSO analyzer, which follow the Gaussian one:

- **Same shape as the other analyzers.** A user of one finds the same
  buttons, shortcuts and behaviour here.
- **Features follow the program.** A control exists only for something VASP
  writes.
- **Show everything, hide nothing.** Every mode, every step, the program's
  own numbering.
- **Periodic structures stay periodic.** The final cell is stored on the
  loaded molecule as the suite-wide `moleditpy_cell` record, so the VASP
  Input Generator and the other periodic plugins can take it up.

## Reading files

- The opener is registered for `.xml` at priority 110 and declines any file
  whose first 16 KB hold no `<modeling>` / `<generator>` with program `vasp`
  (`detect.py`, shared with the window). On a host older than MoleditPy 5.2
  it raises instead, which passes the file on.
- `OUTCAR`, `OSZICAR`, `CONTCAR`, `XDATCAR`, `EIGENVAL`, `DOSCAR` and `PROCAR`
  dropped on MoleditPy or on the window open the `vasprun.xml` beside them.
- Files are decoded as in the other analyzers (`loading.py`): UTF-16 only
  with a BOM, then UTF-8, cp1252, latin-1.

## Parser (`parser.py`)

`VASPParser` fills the `data` dict the copied windows read, step by step
behind the progress dialog:

| Step | Reads |
|---|---|
| `parse_xml` | the element tree, with an `XMLPullParser` fed in chunks |
| `parse_basic` | `<generator>`, `<incar>`, `<parameters>`, calculation type |
| `parse_structure` | `<atominfo>`, `initialpos` / `finalpos`, selective dynamics |
| `parse_steps` | each `<calculation>`: energy, forces, stress, MD terms |
| `parse_scf_traces` | each `<scstep>`'s energy |
| `parse_bands` | `<kpoints>`, `<eigenvalues>`, `efermi` |
| `parse_status` | how the run ended |

- **Truncated files.** A file VASP is still writing ends inside an element.
  The pull parser stops at the error and keeps the tree so far; only
  `<calculation>` elements whose end tag was read count as steps. Another
  program's XML (any root but `<modeling>`) is no run at all.
- **Units.** The windows came from the Quantum ESPRESSO analyzer and read Ry,
  Ry/Bohr, kbar and k points cartesian in 2 pi / alat. The parser converts
  VASP's eV and eV/Angstrom with Quantum ESPRESSO's constants and takes alat
  as |a1|. Eigenvalues stay in eV, as in pw.x.
- **K-point weights.** VASP's weights sum to 1; pw.x's hold the spin
  degeneracy. The parser doubles them for a spin-unpolarized collinear run so
  that the DOS windows integrate to the electron count.
- **Calculation type.** From the parameters: IBRION 5-8 is `phonon`; ICHARG
  >= 10 is `nscf`, or `bands` with a line-mode (`listgenerated`) path;
  NSW > 0 with IBRION 0 is `md`, with IBRION 1-3 `relax`; ISIF >= 3 adds `vc-`.
- **Status.** `Terminated normally` once `</modeling>` is read; an ionic step
  with NELM electronic steps counts as an unconverged SCF; a relax that used
  NSW steps is `geometry not converged`; a truncated file is `Running or
  stopped early`.
- **OUTCAR and OSZICAR beside the file** (`parse_beside`). vasprun.xml has no
  error message, no sign of a STOPCAR and only occupations rounded to four
  decimals. An OUTCAR that started at the same date and time as the
  vasprun.xml gives VASP's ERROR box, a hard or soft stop, and "reached
  required accuracy" (the relax convergence); without one, convergence is
  VASP's own EDIFFG test on the last step. An OSZICAR with the same ionic
  steps and final energy gives the total magnetization (a vector for a
  noncollinear run); without one, none is shown.
- **Linear response.** IBRION 7 and 8 append their perturbation iterations
  to the ionic step's `<scstep>` list; the SCF trace ends at the first step
  with the step's final energy.
- **MD.** Time is step x POTIM. The temperature is 2 Ekin / (k_B (3N - 3)),
  Ekin being `kinetic` in the step's `<energy>`, which agrees with
  OSZICAR's `T=`; the conserved energy is `total`.

## Not done yet

In the order they are best taken, once real outputs exist:

1. **Open every window on every sample** in MoleditPy (the parser is
   checked against OSZICAR and OUTCAR; the windows are not yet).
2. **VASP's own units**: eV, eV/Angstrom and fractional k points in the
   windows, instead of the copied Ry and Ry/Bohr.
3. **OUTCAR**: per-site magnetic moments, timing, and the magnetization per
   electronic step (OSZICAR).
4. **Band path labels** from a line-mode KPOINTS beside the vasprun.xml
   (`klabels.py` still reads Quantum ESPRESSO inputs).
5. **Post-processing**: PDOS and fat bands from `<projected>` / PROCAR /
   DOSCAR, the Gamma-point modes of IBRION 5-8 (OUTCAR eigenvectors, Born
   charges, IR intensities), the LOPTICS dielectric function.
6. Noncollinear runs: the magnetization vector and the PROCAR layout.
7. The docstrings of the copied windows still describe pw.x in places.

## Sample outputs and privacy

Tests of physical results use only outputs of textbook systems (Si, 3C-SiC,
bcc Fe, fcc Au, a water molecule in a box), 22 VASP 6.5.1 runs kindly
provided by [kuwahatakazuaki](https://github.com/kuwahatakazuaki)
(`tests/sample_outputs/README.md`). Before an output is committed, `tools/sanitize_vasp_output.py`
replaces hosts, users and absolute paths, and refuses to write a file that
still holds a path, an address, an e-mail address or POTCAR data.
`tests/test_fixture_privacy.py` checks every sample. **POTCAR files are
licensed VASP data and are never committed**; OUTCAR's echo of their headers
is kept, since the parser may need it.

`tests/synthetic.py` adds small vasprun.xml files with invented numbers for
edge cases (a truncated file, another program's XML); they exercise the
parser and the windows, never physics.

## Testing

As in the Quantum ESPRESSO analyzer: `python run_tests.py` (plugin autoload
off; it also runs the shared submodule's tests), dialogs through
`tests/gui_harness.py`, the API checker against MoleditPy, and pylint as a
ratchet in CI.
