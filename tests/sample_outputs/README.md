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
