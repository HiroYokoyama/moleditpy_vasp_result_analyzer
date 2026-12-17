"""
tests/synthetic.py

Small vasprun.xml files written for the tests, in the layout VASP 6 uses.

THE NUMBERS ARE INVENTED. They exercise the parser and the windows, not the
physics: no test may check a physical result against them. Real outputs
computed with VASP go into tests/sample_outputs once they exist
(docs/DESIGN.md, "Sample outputs and privacy"), and tests of results use those.
"""

import atexit
import os
import shutil
import tempfile

_HEADER = """<?xml version="1.0" encoding="ISO-8859-1"?>
<modeling>
 <generator>
  <i name="program" type="string">vasp </i>
  <i name="version" type="string">6.4.2  </i>
  <i name="subversion" type="string">(build test) complex  serial </i>
  <i name="platform" type="string">LinuxGNU </i>
  <i name="date" type="string">2026 01 01 </i>
  <i name="time" type="string">00:00:00 </i>
 </generator>
"""

SI_CELL = [[0.0, 2.715, 2.715], [2.715, 0.0, 2.715], [2.715, 2.715, 0.0]]
BOX_CELL = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]]


def _v(row, kind=None):
    attr = f' type="{kind}"' if kind else ""
    return f"   <v{attr}>" + " ".join(str(x) for x in row) + " </v>\n"


def _varray(name, rows, kind=None):
    return f'  <varray name="{name}" >\n' + "".join(_v(r, kind) for r in rows) + "  </varray>\n"


def _structure(cell, frac, name=None, selective=None):
    attr = f' name="{name}"' if name else ""
    text = f" <structure{attr}>\n  <crystal>\n" + _varray("basis", cell) + "  </crystal>\n"
    text += _varray("positions", frac)
    if selective is not None:
        text += _varray(
            "selective", [["T" if f else "F" for f in r] for r in selective], "logical"
        )
    return text + " </structure>\n"


def _params(params):
    text = " <parameters>\n  <separator name=\"general\" >\n"
    for name, (kind, value) in params.items():
        attr = f' type="{kind}"' if kind != "float" else ""
        text += f'   <i{attr} name="{name}">{value}</i>\n'
    return text + "  </separator>\n </parameters>\n"


def _atominfo(atoms):
    text = f" <atominfo>\n  <atoms>{len(atoms)}</atoms>\n  <array name=\"atoms\" >\n  <set>\n"
    for n, a in enumerate(atoms, start=1):
        text += f"    <rc><c>{a} </c><c>{n}</c></rc>\n"
    return text + "  </set>\n  </array>\n </atominfo>\n"


def _kpoints(points, weights, param="Gamma"):
    text = f' <kpoints>\n  <generation param="{param}">\n  </generation>\n'
    text += _varray("kpointlist", points) + _varray("weights", [[w] for w in weights])
    return text + " </kpoints>\n"


def _energy(e, extra=None):
    items = {"e_fr_energy": e, "e_wo_entrp": e, "e_0_energy": e}
    items.update(extra or {})
    return "  <energy>\n" + "".join(
        f'   <i name="{k}">{v}</i>\n' for k, v in items.items()
    ) + "  </energy>\n"


def _calculation(cell, frac, scf, forces, stress=None, eigen=None, efermi=None, extra=None):
    text = " <calculation>\n"
    for e in scf:
        text += "  <scstep>\n" + _energy(e, {"alphaZ": 1.0, "ewald": -100.0}) + "  </scstep>\n"
    text += _structure(cell, frac)
    text += _varray("forces", forces)
    if stress is not None:
        text += _varray("stress", stress)
    text += _energy(scf[-1], extra)
    if eigen is not None:
        text += "  <eigenvalues>\n   <array>\n    <set>\n"
        for s, per_k in enumerate(eigen, start=1):
            text += f'     <set comment="spin {s}">\n'
            for k, levels in enumerate(per_k, start=1):
                text += f'      <set comment="kpoint {k}">\n'
                text += "".join(f"       <r> {e} {o} </r>\n" for e, o in levels)
                text += "      </set>\n"
            text += "     </set>\n"
        text += "    </set>\n   </array>\n  </eigenvalues>\n"
    if efermi is not None:
        text += f'  <dos>\n   <i name="efermi">{efermi}</i>\n  </dos>\n'
    return text + " </calculation>\n"


_SI_FRAC = [[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]]
_SI_KPTS = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0]]
_SI_WEIGHTS = [0.25, 0.75]
_SI_LEVELS = [
    [(-5.8, 1.0), (6.2, 1.0), (6.2, 1.0), (6.2, 1.0), (8.7, 0.0), (8.7, 0.0)],
    [(-3.0, 1.0), (1.0, 1.0), (4.6, 1.0), (4.6, 1.0), (7.3, 0.0), (9.1, 0.0)],
]
_STRESS = [[-5.0, 0.0, 0.0], [0.0, -5.0, 0.0], [0.0, 0.0, -5.0]]


def _si_params(**more):
    params = {
        "NELECT": ("float", "8.0"),
        "NBANDS": ("int", "6"),
        "ISPIN": ("int", "1"),
        "ENMAX": ("float", "300.0"),
        "NELM": ("int", "60"),
        "IBRION": ("int", "-1"),
        "NSW": ("int", "0"),
        "ISIF": ("int", "2"),
        "ICHARG": ("int", "2"),
        "EDIFFG": ("float", "-0.01"),
        "POTIM": ("float", "0.5"),
        "LNONCOLLINEAR": ("logical", "F"),
        "LSORBIT": ("logical", "F"),
    }
    params.update(more)
    return params


def si_scf():
    return (
        _HEADER
        + ' <incar>\n  <i type="string" name="SYSTEM">Si scf</i>\n </incar>\n'
        + _kpoints(_SI_KPTS, _SI_WEIGHTS)
        + _params(_si_params())
        + _atominfo(["Si", "Si"])
        + _structure(SI_CELL, _SI_FRAC, "initialpos")
        + _calculation(
            SI_CELL,
            _SI_FRAC,
            [-10.0, -10.8, -10.85, -10.851],
            [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            _STRESS,
            eigen=[_SI_LEVELS],
            efermi=6.2,
        )
        + _structure(SI_CELL, _SI_FRAC, "finalpos")
        + "</modeling>\n"
    )


def si_scf_unconverged():
    return si_scf().replace(
        '<i type="int" name="NELM">60</i>', '<i type="int" name="NELM">4</i>'
    )


def si_relax():
    frac0 = [[0.0, 0.0, 0.0], [0.26, 0.25, 0.25]]
    frac1 = [[0.0, 0.0, 0.0], [0.252, 0.25, 0.25]]
    return (
        _HEADER
        + _kpoints(_SI_KPTS, _SI_WEIGHTS)
        + _params(_si_params(IBRION=("int", "2"), NSW=("int", "20")))
        + _atominfo(["Si", "Si"])
        + _structure(SI_CELL, frac0, "initialpos", selective=[[False] * 3, [True] * 3])
        + _calculation(SI_CELL, frac0, [-10.0, -10.7, -10.70], [[0.0, 0.0, 0.0], [-0.5, 0.0, 0.0]], _STRESS)
        + _calculation(SI_CELL, frac1, [-10.8, -10.85], [[0.0, 0.0, 0.0], [-0.005, 0.0, 0.0]], _STRESS, eigen=[_SI_LEVELS], efermi=6.2)
        + _structure(SI_CELL, frac1, "finalpos")
        + "</modeling>\n"
    )


def si_relax_truncated():
    """si_relax cut inside its second ionic step, as a running job leaves it."""
    text = si_relax()
    second = text.index(" <calculation>", text.index(" <calculation>") + 1)
    return text[: second + 60]


def si_bands():
    path = [[0.5, 0.5, 0.5], [0.25, 0.25, 0.25], [0.0, 0.0, 0.0], [0.25, 0.0, 0.25], [0.5, 0.0, 0.5]]
    levels = [[(-5.0 + i, 1.0 if i < 4 else 0.0) for i in range(6)] for _ in path]
    return (
        _HEADER
        + _kpoints(path, [0.2] * 5, param="listgenerated")
        + _params(_si_params(ICHARG=("int", "11")))
        + _atominfo(["Si", "Si"])
        + _structure(SI_CELL, _SI_FRAC, "initialpos")
        + _calculation(SI_CELL, _SI_FRAC, [-10.851], [[0.0] * 3, [0.0] * 3], eigen=[levels], efermi=6.2)
        + _structure(SI_CELL, _SI_FRAC, "finalpos")
        + "</modeling>\n"
    )


def fe_spin_scf():
    cell = [[2.83, 0.0, 0.0], [0.0, 2.83, 0.0], [0.0, 0.0, 2.83]]
    frac = [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]]
    up = [[(0.0, 1.0), (5.0, 1.0), (9.0, 0.0)]]
    down = [[(0.5, 1.0), (7.0, 0.0), (9.5, 0.0)]]
    return (
        _HEADER
        + _kpoints([[0.0, 0.0, 0.0]], [1.0])
        + _params(_si_params(ISPIN=("int", "2"), NELECT=("float", "3.0"), NBANDS=("int", "3")))
        + _atominfo(["Fe", "Fe"])
        + _structure(cell, frac, "initialpos")
        + _calculation(cell, frac, [-16.0, -16.4], [[0.0] * 3, [0.0] * 3], eigen=[up, down], efermi=6.0)
        + _structure(cell, frac, "finalpos")
        + "</modeling>\n"
    )


def n2_box():
    frac = [[0.0, 0.0, 0.0], [0.11, 0.0, 0.0]]
    return (
        _HEADER
        + _kpoints([[0.0, 0.0, 0.0]], [1.0])
        + _params(_si_params(NELECT=("float", "10.0")))
        + _atominfo(["N", "N"])
        + _structure(BOX_CELL, frac, "initialpos")
        + _calculation(BOX_CELL, frac, [-16.0, -16.6], [[0.1, 0.0, 0.0], [-0.1, 0.0, 0.0]])
        + _structure(BOX_CELL, frac, "finalpos")
        + "</modeling>\n"
    )


def si_md():
    steps = ""
    for n in range(3):
        frac = [[0.0, 0.0, 0.0], [0.25 + 0.001 * n, 0.25, 0.25]]
        steps += _calculation(
            SI_CELL,
            frac,
            [-10.8 + 0.01 * n],
            [[0.0] * 3, [0.01, 0.0, 0.0]],
            extra={"kinetic": 0.05, "total": -10.75},
        )
    return (
        _HEADER
        + _kpoints([[0.0, 0.0, 0.0]], [1.0])
        + _params(_si_params(IBRION=("int", "0"), NSW=("int", "3"), POTIM=("float", "2.0")))
        + _atominfo(["Si", "Si"])
        + _structure(SI_CELL, _SI_FRAC, "initialpos")
        + steps
        + _structure(SI_CELL, _SI_FRAC, "finalpos")
        + "</modeling>\n"
    )


FILES = {
    "si_scf.xml": si_scf,
    "si_scf_unconverged.xml": si_scf_unconverged,
    "si_relax.xml": si_relax,
    "si_relax_truncated.xml": si_relax_truncated,
    "si_bands.xml": si_bands,
    "fe_spin_scf.xml": fe_spin_scf,
    "n2_box.xml": n2_box,
    "si_md.xml": si_md,
}

_DIR = []


def directory():
    """A temporary directory holding every file of FILES, removed at exit."""
    if not _DIR:
        tmp = tempfile.mkdtemp(prefix="vasp_synthetic_")
        atexit.register(shutil.rmtree, tmp, ignore_errors=True)
        for name, build in FILES.items():
            with open(os.path.join(tmp, name), "w", encoding="utf-8") as f:
                f.write(build())
        _DIR.append(tmp)
    return _DIR[0]


def path(name):
    return os.path.join(directory(), name)


def text(name):
    return FILES[name]()
