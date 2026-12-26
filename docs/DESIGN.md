# VASP Result Analyzer: design

A MoleditPy plugin that reads VASP's `vasprun.xml` and shows it the way the
Gaussian, GAMESS, ORCA and Quantum ESPRESSO result analyzers show theirs: one
hub window that loads the result, puts the structure in the main 3D view, and
opens one window per kind of result.

Status: **released** (see `CHANGELOG.md`). Started from the Quantum ESPRESSO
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
- **Units.** Forces (eV/Angstrom) and the SCF trace (eV) keep VASP's units
  and are shown so. The windows came from the Quantum ESPRESSO analyzer, so
  the step and final energies are also kept in Ry (``energy_ry``,
  ``final_energy_ry``), converted with Quantum ESPRESSO's constants, and the
  windows show them in eV; k points are cartesian in 2 pi / alat with alat
  taken as |a1|. Eigenvalues are in eV.
- **K-point weights.** VASP's weights sum to 1; pw.x's hold the spin
  degeneracy. The parser doubles them for a spin-unpolarized collinear run so
  that the DOS windows integrate to the electron count.
- **Calculation type.** From the parameters: IBRION 5-8 is `phonon`; ICHARG
  >= 10 is `nscf`, or `bands` with a line-mode (`listgenerated`) path;
  NSW > 0 with IBRION 0 is `md`, with IBRION 1-3 `relax`; ISIF >= 3 adds `vc-`.
  IBRION 44 (the improved dimer method) is `ts-search`: a saddle point, whose
  convergence is told only by OUTCAR's "reached required accuracy", else
  unknown. IBRION 40 is `irc`, a path down from a transition state with no
  convergence of its own.
- **Status.** `Terminated normally` once `</modeling>` is read; an ionic step
  with NELM electronic steps counts as an unconverged SCF unless OUTCAR or
  OSZICAR says that EDIFF was reached; a relax that used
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
- **Damaged k points.** A k-point row without three numbers keeps its place
  with unknown coordinates; weights that are not one number per k point are
  dropped (no DOS); eigenvalue sets whose count differs from the k-point
  list's are left out, since none can be put at its k point. Each case is
  logged and listed under `band_warnings` (Properties: "Bands note").
- **KPOINTS_OPT** (VASP 6.3 and later). `<eigenvalues_kpoints_opt>` in the
  last ionic step, with its own `<kpoints>`, goes into `bands_kpoints_opt`,
  which the Bands window draws; `bands` stays the SCF grid, for the gap, the
  DOS and the Fermi energy (a `<dos comment="kpoints_opt">` is not read). A
  block whose spin sets or k points do not match is ignored with a warning.
- **Linear response.** IBRION 7 and 8 append their perturbation iterations
  to the ionic step's `<scstep>` list; the SCF trace ends at the first step
  with the step's final energy.
- **MD.** Time is step x POTIM. The temperature is 2 Ekin / (k_B (3N - 3)),
  Ekin being `kinetic` in the step's `<energy>`, which agrees with
  OSZICAR's `T=`; the conserved energy is `total`.

## Not done yet

1. **Phonons away from Gamma**: VASP computes only the Gamma point; a phonon
   band structure needs a supercell code such as phonopy, which this plugin
   does not read.
2. **OUTCAR timing** and the magnetization per electronic step (OSZICAR) in
   the SCF Trace window.
3. **Noncollinear projections**: only the total (the first of the four sets)
   is drawn, not the mx, my, mz parts.
4. **PROCAR and DOSCAR** on their own, for a run whose vasprun.xml is lost.

## Sample outputs and privacy

Tests of physical results use only outputs of textbook systems (Si, 3C-SiC,
alpha-quartz, bcc Fe, fcc Au, and water, ammonia and O2 molecules), real
VASP 6.5.1 runs (`tests/sample_outputs/README.md`). Before an output is committed, `tools/sanitize_vasp_output.py`
replaces hosts, users and absolute paths, and refuses to write a file that
still holds a path, an address, an e-mail address or POTCAR data.
`tests/test_fixture_privacy.py` checks every sample. **POTCAR files are
licensed VASP data and are never committed**. The sanitizer also replaces
the header OUTCAR repeats of each POTCAR (SHA256, copyright lines,
parameters, Description table) with the line `POTCAR_HEADER_REMOVED`; only
the `POTCAR:` line with the potential's name stays. The parser reads nothing
from that block, which `tests/test_potcar_header_ignored.py` checks by
putting a header of the same shape back.

`tests/synthetic.py` adds small vasprun.xml files with invented numbers for
edge cases (a truncated file, another program's XML); they exercise the
parser and the windows, never physics.

## Testing

As in the Quantum ESPRESSO analyzer: `python run_tests.py` (plugin autoload
off; it also runs the shared submodule's tests), dialogs through
`tests/gui_harness.py`, the API checker against MoleditPy, and pylint as a
ratchet in CI.
