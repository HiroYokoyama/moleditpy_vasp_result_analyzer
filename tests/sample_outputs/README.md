# Sample outputs

The VASP outputs in this folder were kindly provided by
[kuwahatakazuaki](https://github.com/kuwahatakazuaki). Thank you!

- Textbook systems only (Si, 3C-SiC, alpha-quartz, bcc Fe, fcc Au, and
  water, ammonia and O2 molecules in a box), run with VASP 6.5.1 and the PAW
  PBE potentials.
- Each case keeps the INCAR, POSCAR and KPOINTS it was run with, unchanged.
- Every file went through `tools/sanitize_vasp_output.py`, which replaces
  hosts, users and paths; `tests/test_fixture_privacy.py` checks them all.
- **No POTCAR is included.** POTCAR files are licensed VASP data and are never
  committed here. The POTCAR header that OUTCAR repeats is removed too
  (`POTCAR_HEADER_REMOVED`).
- See `NOTICE` for the licensing position on these files: they are VASP
  input and output, excluded from this project's LGPL-3.0-or-later license.
- The volumetric files (CHGCAR, LOCPOT, ELFCAR, AECCAR0/2, PARCHG) are
  stored gzipped to keep the repository small. The plugin reads them as VASP
  writes them, so the tests expand them into a temporary folder first
  (`tests/_samples.py`).
- `al111_slab_locpot_dipole` did not converge (its SCF reached NELM while
  oscillating, as a dipole correction switched on from the start can); it is
  kept to check that the windows say so. `si_parchg` is the second step of a
  partial-charge run, which stops after writing PARCHG: its vasprun.xml is
  unfinished and its OSZICAR and CONTCAR are empty. `nh3_neb` keeps the image
  folders 00-06 without a vasprun.xml.
