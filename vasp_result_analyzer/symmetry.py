"""Space group of a structure, through spglib when it is installed.

spglib is optional: without it the Properties window leaves the row out.
The tolerance is spglib's usual 1e-5 Angstrom loosened to 1e-3, so that the
rounding of the positions VASP writes (eight digits, fractional) does not
lower the symmetry; a relaxed structure with small distortions may still
come out lower than the ideal group, which is then what was computed.
"""

from .elements import atomic_number

#: spglib's symprec, Angstrom.
SYMPREC = 1e-3


def _spglib():
    try:
        import spglib  # pylint: disable=import-outside-toplevel
    except ImportError:
        return None
    return spglib


def available():
    """Whether spglib can be imported."""
    return _spglib() is not None


def space_group(atoms, coords, lattice, symprec=SYMPREC):
    """{"symbol", "number", "crystal_system"} of the structure, or None.

    *coords* are Cartesian (Angstrom), *lattice* the cell rows. Atoms are
    told apart by element only, so magnetic order (different moments on one
    element) is not part of the group.
    """
    spglib = _spglib()
    if spglib is None or not atoms or not lattice or len(lattice) != 3:
        return None
    try:
        import numpy as np  # pylint: disable=import-outside-toplevel

        cell = np.asarray(lattice, dtype=float)
        frac = np.asarray(coords, dtype=float) @ np.linalg.inv(cell)
        numbers = [atomic_number(a) or 0 for a in atoms]
        data = spglib.get_symmetry_dataset((cell, frac, numbers), symprec=symprec)
        if data is None:
            return None
        # spglib >= 2.5 returns an object, older versions a dict.
        if isinstance(data, dict):
            number, symbol = data["number"], data["international"]
        else:
            number, symbol = data.number, data.international
        number = int(number)
    # An optional row: any spglib failure (SpglibError in spglib 3, a missing
    # field) leaves it out rather than stopping the Properties window.
    except Exception:  # pylint: disable=broad-exception-caught  # noqa: BLE001
        return None
    return {
        "symbol": str(symbol),
        "number": number,
        "crystal_system": crystal_system(number),
    }


def crystal_system(number):
    """The crystal system of space group *number* (1-230)."""
    for last, name in (
        (2, "triclinic"),
        (15, "monoclinic"),
        (74, "orthorhombic"),
        (142, "tetragonal"),
        (167, "trigonal"),
        (194, "hexagonal"),
        (230, "cubic"),
    ):
        if number <= last:
            return name
    return ""
