"""VASPParser: reads vasprun.xml into one ``data`` dict, step by step.

The dict has the keys the windows copied from the Quantum ESPRESSO Result
Analyzer read. Forces and the SCF trace keep VASP's units (eV/Angstrom, eV)
and the windows show them so; the step energies are also kept in Ry
(``energy_ry``) for the copied trajectory code, which converts them to the
unit chosen there. Stress is in kbar, eigenvalues in eV, k points cartesian
in 2 pi / alat with alat the length of the first cell vector.

A file that is still being written, or that VASP left when it stopped, ends
inside an element: everything up to the last complete ionic step is kept.
"""

import logging
import math
import os
import re
import xml.etree.ElementTree as ET
from xml.parsers import expat

from .bandgap import filled_on_mesh
from .constants import BOHR_TO_ANGSTROM, RY_TO_EV
from .geometry import cell_volume, frac_to_cart, is_isolated

__all__ = ["ParseCancelled", "VASPParser"]

RY_TO_HARTREE = 0.5
#: Boltzmann constant in eV/K (CODATA 2018).
KB_EV = 8.617333262e-5

#: 1 kbar Angstrom^3 in eV.
KBAR_A3_EV = 1.0 / 1602.176634

#: How much text is handed to the XML parser at a time.
_CHUNK = 1 << 16


_UNIT_CELL = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]


class ParseCancelled(Exception):
    """Raised by a progress callback to abort ``parse_all`` between steps."""


def _num(text, kind=float):
    """A number from vasprun.xml text; VASP writes ``********`` on overflow."""
    try:
        return kind(text.strip())
    except (AttributeError, ValueError):
        return float("nan") if kind is float else None


def _value(element):
    """The Python value of an ``<i>`` element by its ``type`` attribute."""
    text = (element.text or "").strip()
    kind = element.get("type")
    if kind == "int":
        return _num(text, int)
    if kind == "logical":
        return text.upper().startswith("T")
    if kind == "string":
        return text
    return _num(text)


def _vector(element):
    """The numbers of a ``<v>`` element (logical ones as booleans)."""
    fields = (element.text or "").split()
    if element.get("type") == "logical":
        return [f.upper().startswith("T") for f in fields]
    if element.get("type") == "int":
        return [_num(f, int) for f in fields]
    return [_num(f) for f in fields]


def _varray(parent, name):
    """The rows of ``<varray name=name>`` under *parent*, or []."""
    if parent is None:
        return []
    for varray in parent.findall("varray"):
        if varray.get("name") == name:
            return [_vector(v) for v in varray.findall("v")]
    return []


def _named(parent, tag="i"):
    """{name: value} of the direct ``<i>`` children of *parent*."""
    if parent is None:
        return {}
    return {el.get("name"): _value(el) for el in parent.findall(tag) if el.get("name")}


def _all_parameters(parameters):
    """{name: value} of every ``<i>`` / ``<v>`` inside ``<parameters>``."""
    found = {}
    if parameters is None:
        return found
    for el in parameters.iter():
        name = el.get("name")
        if not name or el.tag not in ("i", "v"):
            continue
        found.setdefault(name, _value(el) if el.tag == "i" else _vector(el))
    return found


def _rec_lattice(lattice):
    """Reciprocal vectors (rows, 1/Angstrom, without 2 pi) of *lattice*."""
    a, b, c = lattice
    volume = sum(a[k] * v for k, v in enumerate(_cross(b, c)))
    if abs(volume) < 1e-12:
        return None
    return [[v / volume for v in _cross(*pair)] for pair in ((b, c), (c, a), (a, b))]


def _cross(u, v):
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


class VASPParser:
    """Parser for vasprun.xml."""

    def __init__(self):
        self.filename = ""
        self.raw_content = ""
        # Never filled: a second copy of the text that nothing reads. Kept
        # for callers that copy it from a freshly loaded parser.
        self.lines = []
        self.root = None
        self.complete = False
        self._calculations = []
        self._atoms = []
        self._open = []
        self._loose = []
        self._nothing_written = False
        self._outcar_reached = False
        self._reset_data()

    def _reset_data(self):
        """Discard every result derived from the previous input."""
        self.data = {
            "program": None,
            "version": None,
            "input_file": None,
            "termination_status": "Running",
            "unconverged_scf": [],  # 1-based ionic steps whose SCF hit NELM
            # Of the steps that used all NELM, those whose convergence no file tells.
            "unknown_scf": [],
            "filled_on_mesh": {},  # {channel: bands}; see bandgap.filled_on_mesh
            "error": None,
            "xml_error": None,  # {"line", "column", "message"} of malformed XML
            "calculation": None,
            "atoms": [],
            "coords": [],  # Angstrom
            "lattice": [],  # 3x3 cell, Angstrom
            "alat_bohr": None,  # |a1|, the unit of the k points
            "species": {},
            "isolated_molecule": False,
            "structures": [],
            "free_axes": None,  # per atom [a, b, c] (fractional) from selective dynamics
            "scf_traces": [],
            "energies_ry": [],
            "final_energy_ry": None,
            "final_energy_ev": None,
            "optimized_energy_ry": None,
            "optimized_quantity": None,
            "bfgs": None,
            "fermi_energy_ev": None,
            "fermi_energies_ev": None,  # [up, down] when they differ (NUPDOWN)
            "fermi_of_one_spin": False,  # NUPDOWN: fermi_energy_ev is one spin's level only
            "homo_ev": None,
            "lumo_ev": None,
            "scan_steps": [],
            "skipped_steps": [],  # [{"ionic_step", "reason"}] not in scan_steps
            "gradients": [],
            "forces_ev_a": [],
            "total_force_ev_a": None,
            "pressure_kbar": None,
            "stress_kbar": None,
            "non_self_consistent": False,  # ICHARG >= 10: no total energy or stress
            "single_diagonalization": False,  # ALGO = Exact, NELM = 1: no SCF in this run
            "pv_ry": None,  # P V within final_energy_ry (PSTRESS): that energy is an enthalpy
            "force_field_steps": None,  # steps an ML force field made, without electronic steps
            "positions_note": None,  # where the positions of such steps are from
            "energy_components": [],
            "settings": [],
            "incar": {},  # the <incar> block as VASP echoed it
            "parameters": {},  # every value of <parameters>
            "noncollinear": False,
            "total_magnetization": None,
            "total_magnetization_vector": None,
            "absolute_magnetization": None,
            "site_moments": [],
            "site_moments_warning": None,
            "wall_time": None,
            "bands": None,
            "kpoint_list": [],  # [{"k": [kx, ky, kz] (2pi/alat), "weight"}]
            "kpoints_fractional": [],
            "kpoints_mode": None,  # VASP's generation param, e.g. "Gamma", "listgenerated"
            "band_warnings": [],  # why k points or eigenvalues were left out
            "bands_kpoints_opt": None,  # VASP 6 KPOINTS_OPT: like "bands", with its kpoint_list
            "converged": False,  # None: unknown (a cell relaxation without OUTCAR)
            "stopped_by_stopcar": False,
            "outcar_read": False,  # the OUTCAR beside the file is of this run
            "oszicar_read": False,  # likewise the OSZICAR
            "symmetry": None,
            "timing": [],
        }

    #: (progress, done, total, label) of the step parse_all is running, or None.
    _running_step = None

    #: (method name, label) in execution order.
    PARSE_STEPS = (
        ("parse_xml", "Reading the XML"),
        ("parse_basic", "Reading job information"),
        ("parse_structure", "Reading structures"),
        ("parse_steps", "Reading ionic steps, energies and forces"),
        ("parse_scf_traces", "Reading SCF iterations"),
        ("parse_bands", "Reading eigenvalues"),
        ("parse_beside", "Reading OUTCAR and OSZICAR beside the file"),
        ("parse_status", "Reading how the run ended"),
    )

    def load_from_memory(self, content, filename="", progress=None):
        """Store the file's text and run parse_all on it."""
        self._reset_data()
        self.filename = filename
        self.raw_content = content
        self.parse_all(progress=progress)

    def parse_all(self, progress=None):
        """Run every parse step.

        *progress* is called as ``progress(done, total, label)`` before each
        step and once when finished; it may raise ``ParseCancelled`` to abort.
        """
        total = len(self.PARSE_STEPS)
        try:
            for done, (method, label) in enumerate(self.PARSE_STEPS):
                if progress is not None:
                    progress(done, total, label)
                    self._running_step = (progress, done, total, label)
                getattr(self, method)()
        finally:
            self._running_step = None
        if progress is not None:
            progress(total, total, "Finished")

    def _step_fraction(self, fraction):
        """Report how much of a long step is done; the callback may cancel it."""
        if self._running_step is not None:
            progress, done, total, label = self._running_step
            progress(done + fraction, total, label)

    # -- XML ---------------------------------------------------------------

    def parse_xml(self):
        """Build the element tree, keeping what precedes a truncation.

        ``self._calculations`` lists only the ``<calculation>`` elements whose
        end tag was read: a step VASP was still writing is left out. A step
        made by an ML force field has no such element: VASP writes its parts
        directly under the root, ending with the time, and they are put into
        one here.
        """
        self.root = None
        self.complete = False
        self._calculations = []
        self._loose = []
        self._atoms = []
        self.data["xml_error"] = None
        text = self.raw_content.lstrip("\ufeff \t\r\n")
        if text.startswith("<?xml"):
            # The declaration names an encoding the text is already decoded from.
            end = text.find("?>")
            text = text[end + 2 :] if end >= 0 else text
        # A job that has just started has written nothing, or the declaration only.
        self._nothing_written = not text.strip()
        parser = ET.XMLPullParser(events=("start", "end"))
        self._open = []
        try:
            for start in range(0, len(text), _CHUNK):
                parser.feed(text[start : start + _CHUNK])
                self._collect(parser)
                if start and start % (16 * _CHUNK) == 0:
                    self._step_fraction(start / len(text))
            parser.close()
            self._collect(parser)
        except ET.ParseError as error:
            self._collect(parser)
            if not self.complete:
                self.data["xml_error"] = _xml_error(error, self.raw_content, text)
        # The tree holds an element from its start tag on: drop those whose end
        # tag was not read, whose text and children may be cut short.
        for parent, child in reversed(list(zip(self._open, self._open[1:]))):
            parent.remove(child)
        self._open = []
        if self.root is None or self.root.tag != "modeling":
            # Another program's XML, or no XML: nothing in it is a VASP result.
            self.root = None
            self.complete = False
            self._calculations = []
            self.data["xml_error"] = None

    def _collect(self, parser):
        for event, element in parser.read_events():
            if event == "start":
                if self.root is None:
                    self.root = element
                self._open.append(element)
                continue
            self._open.pop()
            if element.tag == "calculation":
                self._calculations.append(element)
                self._loose = []
            elif element is self.root:
                self.complete = True
            elif len(self._open) == 1 and not element.get("name", "").endswith("pos"):
                if element.tag in ("structure", "varray", "energy"):
                    self._loose.append(element)
                elif element.tag == "time" and self._loose:
                    step = ET.Element("calculation", {"force_field": "T"})
                    step.extend(self._loose)
                    self._calculations.append(step)
                    self._loose = []

    # -- steps ---------------------------------------------------------------

    def _displacement_run(self):
        """Whether VASP displaced the atoms itself (IBRION 5, 6: finite differences).

        Its first ionic step is the undisplaced structure; every later one,
        and ``finalpos``, is a displaced copy.
        """
        return self.data["parameters"].get("IBRION") in (5, 6)

    def _linear_response(self):
        """Whether VASP appended linear-response steps to the SCF (DFPT)."""
        params = self.data["parameters"]
        return bool(
            params.get("IBRION") in (7, 8) or params.get("LEPSILON") or params.get("LCALCEPS")
        )

    def reference_calculation(self):
        """The ``<calculation>`` whose results describe the run, or None.

        The last complete ionic step, except for a finite-difference phonon
        run (IBRION 5, 6), whose undisplaced structure is the first.
        """
        if not self._calculations:
            return None
        if self._displacement_run():
            return self._calculations[0]
        return self._calculations[-1]

    def parse_basic(self):
        """Program, version, INCAR, parameters, calculation type."""
        root = self.root
        if root is None:
            return
        generator = _named(root.find("generator"))
        program = (generator.get("program") or "").strip()
        if program:
            self.data["program"] = program.upper()
        version = (generator.get("version") or "").strip()
        self.data["version"] = version or None
        self.data["incar"] = _named(root.find("incar"))
        params = _all_parameters(root.find("parameters"))
        self.data["parameters"] = params
        self.data["noncollinear"] = bool(params.get("LNONCOLLINEAR") or params.get("LSORBIT"))
        algo = str(self.data["incar"].get("ALGO") or "").upper()
        # The empty bands before GW or optics: from the orbitals read in.
        one_step = params.get("IALGO") == 90 and params.get("NELM") == 1
        self.data["single_diagonalization"] = one_step
        self.data["calculation"] = self._calculation_kind(params, algo, one_step)
        settings = []
        for label, key in (
            ("Electrons", "NELECT"),
            ("Bands", "NBANDS"),
            ("Spin", "ISPIN"),
            ("Plane-wave cutoff (eV)", "ENMAX"),
            ("Exchange-correlation", "GGA"),
            ("Smearing (ISMEAR)", "ISMEAR"),
            ("Smearing width (eV)", "SIGMA"),
            ("IBRION", "IBRION"),
            ("ISIF", "ISIF"),
            ("NSW", "NSW"),
            ("EDIFF", "EDIFF"),
            ("EDIFFG", "EDIFFG"),
            ("Target pressure PSTRESS (kbar)", "PSTRESS"),
        ):
            if key == "PSTRESS" and not params.get(key):
                continue
            if key in params and params[key] not in (None, ""):
                settings.append([label, _format(params[key])])
        self.data["settings"] = settings

    @staticmethod
    def _calculation_kind(params, algo="", one_step=False):
        """scf, nscf, bands, gw, relax, vc-relax, md, vc-md, ts-search, irc, phonon; or None."""
        if not params:
            return None
        ibrion = params.get("IBRION")
        nsw = params.get("NSW") or 0
        isif = params.get("ISIF") or 0
        icharg = params.get("ICHARG") or 0
        if ibrion in (5, 6, 7, 8):
            return "phonon"
        if icharg >= 10:
            return "nscf"  # parse_bands makes it "bands" for a line-mode path
        if nsw > 0 and ibrion == 0:
            return "vc-md" if isif >= 3 else "md"
        if nsw > 0 and ibrion in (1, 2, 3):
            return "vc-relax" if isif >= 3 else "relax"
        if nsw > 0 and ibrion == 44:
            return "ts-search"  # the improved dimer method: a saddle point, not a minimum
        if nsw > 0 and ibrion == 40:
            return "irc"  # a path down from a transition state, with no end criterion
        if "GW" in algo or "G0W0" in algo:
            return "gw"
        return "nscf" if one_step else "scf"

    def parse_structure(self):
        """Atoms, the initial structure and selective dynamics."""
        root = self.root
        if root is None:
            return
        atoms = []
        atom_types = []
        info = root.find("atominfo")
        if info is not None:
            for array in info.findall("array"):
                if array.get("name") != "atoms":
                    continue
                for rc in array.iter("rc"):
                    cells = rc.findall("c")
                    if cells:
                        atoms.append(_symbol((cells[0].text or "").strip()))
                        # The POTCAR entry: two types may share an element.
                        kind = (cells[1].text or "").strip() if len(cells) > 1 else ""
                        atom_types.append(int(kind) if kind.isdigit() else None)
        self._atoms = atoms
        self.data["atom_types"] = atom_types if None not in atom_types else []
        self.data["species"] = {a: a for a in atoms}
        structures = []
        initial = None
        final = None
        for structure in root.findall("structure"):
            parsed = self._structure(structure)
            if parsed is None:
                continue
            if structure.get("name") == "initialpos":
                initial = parsed
            elif structure.get("name") == "finalpos":
                final = parsed
            if structure.get("name") == "initialpos":
                selective = _varray(structure, "selective")
                if selective and len(selective) == len(atoms):
                    self.data["free_axes"] = selective
        if initial is not None:
            structures.append(initial)
        for calc in self._calculations:
            parsed = self._structure(calc.find("structure"))
            if parsed is not None:
                structures.append(parsed)
        self.data["structures"] = structures
        if self._displacement_run() and initial is not None:
            shown = initial  # finalpos is the last displaced copy
        else:
            shown = final or (structures[-1] if structures else None)
        if shown is not None:
            self._show(shown)

    def _structure(self, element):
        """{"atoms", "coords" (Angstrom), "lattice"} of a ``<structure>``, or None."""
        if element is None:
            return None
        crystal = element.find("crystal")
        lattice = _varray(crystal, "basis")
        positions = _varray(element, "positions")
        atoms = self._atoms
        if (
            len(lattice) != 3
            or not positions
            or len(positions) != len(atoms)
            or any(len(row) != 3 for row in lattice + positions)
            or not all(math.isfinite(v) for row in lattice + positions for v in row)
        ):
            return None
        return {
            "atoms": list(atoms),
            "coords": [frac_to_cart(p, lattice) for p in positions],
            "fractional": positions,
            "lattice": lattice,
        }

    def _show(self, structure):
        self.data["atoms"] = structure["atoms"]
        self.data["coords"] = structure["coords"]
        self.data["lattice"] = structure["lattice"]
        a1 = structure["lattice"][0]
        self.data["alat_bohr"] = math.sqrt(sum(v * v for v in a1)) / BOHR_TO_ANGSTROM
        self.data["isolated_molecule"] = is_isolated(
            structure["coords"], structure["lattice"]
        )

    def parse_steps(self):
        """One record per complete ionic step: energy, forces, stress, MD terms."""
        params = self.data["parameters"]
        calculations = self._calculations
        md = (self.data["calculation"] or "").endswith("md")
        # Selective-dynamics flags fix fractional coordinates, whether the
        # POSCAR is Direct or Cartesian (si_seldyn_direct / _cart move alike).
        free_axes = list(self.data["free_axes"] or [])
        # VASP applies EDIFFG to relaxations (IBRION 1, 2, 3) and the dimer method (44).
        relax = (self.data["calculation"] or "").endswith("relax") or (
            self.data["calculation"] == "ts-search"
        )
        thresholds = self._thresholds(params) if relax else {}
        energy_limit = _energy_criterion(params) if relax else None
        # Information on how far a cell relaxation is from zero stress; with a
        # target pressure (PSTRESS) the reference is left unstated.
        cell_info = self.data["calculation"] == "vc-relax" and not params.get("PSTRESS")
        n_atoms = len(self._atoms)
        langevin = _algorithm(self.data, "MDALGO") == 3
        dof = _degrees_of_freedom(self.data["free_axes"], n_atoms, langevin)
        cell_dof = 0
        if langevin and self.data["calculation"] == "vc-md":
            cell_dof = _cell_degrees_of_freedom(self.data["incar"])
        # A pure force-field run writes every NBLOCK-th step only.
        nblock = params.get("NBLOCK") or 1
        if not all(c.get("force_field") and c.find("structure") is None for c in calculations):
            nblock = 1
        # A finite-difference run displaces along x, y, z, also where a flag
        # is set on a skew cell; a relaxation moves along the cell vectors.
        cartesian_flags = self._displacement_run()
        steps = []
        energies = []
        skipped = []
        for n, calc in enumerate(self._calculations, start=1):
            if n % 64 == 0:
                self._step_fraction(n / len(self._calculations))
            structure = self._structure(calc.find("structure"))
            energy = _named(calc.find("energy"))
            e_ev = energy.get("e_fr_energy")
            if structure is None and not energy and calc.find("scstep") is None:
                # A response calculation (ALGO = CHI, GW): VASP writes its
                # eigenvalues, DOS and dielectric functions in a calculation
                # without structure, energy or SCF steps. No ionic step.
                continue
            force_field = bool(calc.get("force_field"))
            if structure is None and not (force_field and calc.find("structure") is None):
                skipped.append({"ionic_step": n, "reason": "no readable structure"})
                continue
            if e_ev is None or not math.isfinite(e_ev):
                reason = "no energy" if e_ev is None else "a non-finite energy"
                skipped.append({"ionic_step": n, "reason": reason})
                continue
            e_ry = e_ev / RY_TO_EV
            energies.append(e_ry)
            # VASP's own unit, eV/Angstrom, as the windows show it.
            forces = _varray(calc, "forces")
            # VASP writes the full forces; it moves atoms, and tests EDIFFG,
            # on what is left once the fixed lattice directions are removed.
            free_forces, force_axes = _free_forces(
                forces,
                free_axes,
                _UNIT_CELL if cartesian_flags or structure is None else structure["lattice"],
            )
            step = {
                "type": "md_step" if md else "opt_cycle",
                "scan_step_id": 1,
                "step": len(steps) + 1,
                "energy": e_ry * RY_TO_HARTREE,
                "energy_ry": e_ry,
                "convergence": _convergence(free_forces, force_axes, thresholds),
                "gradients": gradient_records(free_forces, force_axes),
            }
            if structure is not None:
                _set_structure(step, structure)
                pv = self._pv_ev(calc, energy, step["volume"])
                if pv is not None:
                    step["pv_ry"] = pv / RY_TO_EV
            if force_field:
                step["force_field"] = True
            if forces:
                step["forces_ev_a"] = forces
                step["total_force_ev_a"] = math.sqrt(
                    sum(v * v for row in forces for v in row)
                )
            if energy_limit is not None and steps:
                change = (e_ry - steps[-1]["energy_ry"]) * RY_TO_EV
                step["convergence"]["energy change"] = {
                    "value": change,
                    "tolerance": energy_limit,
                    "converged": "YES" if abs(change) < energy_limit else "NO",
                }
            stress = _varray(calc, "stress")
            if len(stress) == 3 and all(len(row) == 3 for row in stress):
                step["stress_kbar"] = stress
                step["pressure_kbar"] = sum(stress[k][k] for k in range(3)) / 3.0
                components = [abs(v) for row in stress for v in row]
                if cell_info and all(map(math.isfinite, components)):
                    step["convergence"]["cell gradient"] = {
                        "value": max(components),
                        "converged": "INFO",
                    }
            if md:
                self._set_md_step(step, n * nblock)
                kinetic = energy.get("kinetic")
                if kinetic is not None and math.isfinite(kinetic):
                    # A moving cell has a kinetic energy too: OSZICAR's EK and
                    # T are of the ions and the cell together.
                    cell_kinetic = energy.get("lattice kinetic") if cell_dof else None
                    if cell_kinetic is not None and math.isfinite(cell_kinetic):
                        kinetic += cell_kinetic
                    step["ekin_ry"] = kinetic / RY_TO_EV
                    step["temperature_k"] = 2.0 * kinetic / ((dof + cell_dof) * KB_EV)
                total = energy.get("total")
                if total is not None and math.isfinite(total):
                    step["constant_ry"] = total / RY_TO_EV
            step["ionic_step"] = n
            steps.append(step)
        self.data["scan_steps"] = steps
        self.data["energies_ry"] = energies
        self.data["skipped_steps"] = skipped
        last = steps[-1] if steps else {}
        if steps and self._displacement_run():
            last = steps[0]  # the undisplaced structure
        if last:
            self.data["final_energy_ry"] = last["energy_ry"]
            self.data["final_energy_ev"] = last["energy_ry"] * RY_TO_EV
            self.data["pv_ry"] = last.get("pv_ry")
        self.data["gradients"] = last.get("gradients", [])
        self.data["forces_ev_a"] = last.get("forces_ev_a", [])
        self.data["total_force_ev_a"] = last.get("total_force_ev_a")
        self.data["pressure_kbar"] = last.get("pressure_kbar")
        self.data["stress_kbar"] = last.get("stress_kbar")
        if (params.get("ICHARG") or 0) >= 10:
            # The charge density was held fixed: VASP's energy and stress of
            # such a run are no total energy or stress of the structure.
            self.data["non_self_consistent"] = True
            self.data["pressure_kbar"] = None
            self.data["stress_kbar"] = None
            for step in steps:
                step.pop("pressure_kbar", None)
                step.pop("stress_kbar", None)
        self.data["force_field_steps"] = sum(1 for s in steps if s.get("force_field")) or None
        if (
            last.get("coords")
            and not self._displacement_run()
            and (
                self._last_step_skipped() is not None
                or not any(s.get("name") == "finalpos" for s in self.root.findall("structure"))
            )
        ):
            # finalpos is the last calculation's structure; shown only with its energy.
            self._show(last)
        self.data["energy_components"] = self._energy_terms()

    def _set_md_step(self, step, number):
        """The step's number in the MD run and its time; step 1, the start, is at t = 0."""
        step["md_step"] = number
        potim_fs = self.data["parameters"].get("POTIM")
        if isinstance(potim_fs, float) and potim_fs:
            step["time_ps"] = (number - 1) * potim_fs * 1e-3

    def _pv_ev(self, calc, energy, volume):
        """P V (eV) that VASP added to the ionic step's energy (PSTRESS), or None."""
        pstress = self.data["parameters"].get("PSTRESS")
        scsteps = _ground_state_steps(calc, self._linear_response())
        if not pstress or not scsteps:
            return None
        scf = _named(scsteps[-1].find("energy")).get("e_fr_energy")
        total = energy.get("e_fr_energy")
        if scf is None or total is None:
            return None
        pv = pstress * volume * KBAR_A3_EV
        # A van der Waals correction is in the difference as well.
        if abs(total - scf - pv) <= 1e-4 * max(1.0, abs(pv)) or self._ivdw():
            return pv
        return None

    def _ivdw(self):
        return self.data["incar"].get("IVDW") or self.data["parameters"].get("IVDW")

    def _last_step_skipped(self):
        """The skipped_steps entry of the last complete calculation, or None."""
        skipped = self.data["skipped_steps"]
        if skipped and skipped[-1]["ionic_step"] == len(self._calculations):
            return skipped[-1]
        return None

    @staticmethod
    def _thresholds(params):
        """{convergence key: threshold, eV/Angstrom} of a force-based EDIFFG."""
        ediffg = params.get("EDIFFG")
        if isinstance(ediffg, float) and ediffg < 0:
            return {"max gradient": -ediffg}
        return {}

    def _energy_terms(self):
        """The ground-state SCF's last energy terms, Ry (VASP prints them in eV).

        A linear-response run (IBRION 7, 8) appends its perturbation steps to
        the same ionic step; their terms are not the ground state's.
        """
        calc = self.reference_calculation()
        if calc is None:
            return []
        scsteps = _ground_state_steps(calc, self._linear_response())
        if not scsteps:
            return []
        energy = scsteps[-1].find("energy")
        if energy is None:
            return []
        terms = []
        for el in energy.findall("i"):
            name = el.get("name")
            value = _value(el)
            if name and isinstance(value, float) and math.isfinite(value):
                terms.append({"label": name.strip(), "value": value / RY_TO_EV, "unit": "Ry"})
        # VASP adds a van der Waals correction (IVDW) to the ionic step's
        # energy only, not to the electronic steps' terms.
        scf_final = _named(energy).get("e_fr_energy")
        step_final = _named(calc.find("energy")).get("e_fr_energy")
        if (
            scf_final is not None
            and step_final is not None
            and math.isfinite(step_final - scf_final)
        ):
            beyond = (step_final - scf_final) / RY_TO_EV
            pv = self.data["pv_ry"]
            if pv is not None:
                terms.append({"label": "PV", "value": pv, "unit": "Ry"})
                beyond -= pv
            # P V is known to about 1e-5 eV: the volume is of printed vectors.
            if abs(beyond) * RY_TO_EV > (1e-6 if pv is None else 1e-4):
                terms.append(
                    {
                        "label": "Edisp"
                        if self._ivdw()
                        else "Ionic-step energy not in the SCF terms",
                        "value": beyond,
                        "unit": "Ry",
                    }
                )
        return terms

    def parse_scf_traces(self):
        """One block per ionic step, every electronic step's energy and change."""
        traces = []
        missed = []
        unknown = []
        nelm = self.data["parameters"].get("NELM")
        ediff = self.data["parameters"].get("EDIFF")
        if not isinstance(ediff, float) or ediff <= 0:
            ediff = 1e-4
        for n, calc in enumerate(self._calculations, start=1):
            iterations = []
            previous = None
            scsteps = _ground_state_steps(calc, self._linear_response())
            for i, scstep in enumerate(scsteps, start=1):
                energy = _named(scstep.find("energy")).get("e_fr_energy")
                if energy is None or not math.isfinite(energy):
                    continue
                # eV, VASP's unit, as the SCF Trace window shows it.
                iterations.append(
                    {
                        "iter": i,
                        "energy": energy,
                        "accuracy": abs(energy - previous) if previous is not None else None,
                    }
                )
                previous = energy
            if iterations:
                traces.append(
                    {
                        # Labelled by ionic step: steps without electronic
                        # steps (ML force-field steps) leave gaps.
                        "step": f"SCF {n}",
                        "ionic_step": n,
                        "iterations": iterations,
                        "converged_energy": iterations[-1]["energy"],
                    }
                )
            last_change = iterations[-1]["accuracy"] if iterations else None
            if (
                not self.data["single_diagonalization"]
                and isinstance(nelm, int)
                and 0 < nelm <= len(scsteps)
            ):
                if last_change is not None and last_change < ediff:
                    # VASP also wants the band-energy change ("d eps") below
                    # EDIFF, which only OUTCAR and OSZICAR have (parse_beside).
                    unknown.append(n)
                else:
                    # NELM steps without the energy settling: VASP gave up.
                    missed.append(n)
        self.data["scf_traces"] = traces
        self.data["unconverged_scf"] = missed
        self.data["unknown_scf"] = unknown

    def _settle_scf(self, reached):
        """Sort the ``unknown_scf`` steps by *reached*, {ionic step: converged}."""
        data = self.data
        missed = [n for n in data["unknown_scf"] if reached.get(n) is False]
        data["unconverged_scf"] = sorted(data["unconverged_scf"] + missed)
        data["unknown_scf"] = [n for n in data["unknown_scf"] if n not in reached]

    def parse_bands(self):
        """K points, eigenvalues and the Fermi energy (E-fermi of a non-SCF run kept apart)."""
        root = self.root
        if root is None:
            return
        lattice = self.data["lattice"]
        kpoints_el = root.find("kpoints")
        fractional, weights, mode = self._kpoint_table(kpoints_el, "k-point list")
        self.data["kpoints_mode"] = mode
        self.data["kpoints_fractional"] = fractional
        if mode == "listgenerated" and self.data["calculation"] == "nscf":
            self.data["calculation"] = "bands"
        # A hybrid band structure: the grid with weights, then the path with weight 0.
        zero = [i for i, w in enumerate(weights) if w == 0]
        weighted = len(zero) < len(weights)
        self.data["band_path_indices"] = zero if weighted and len(zero) >= 2 else []
        cartesian = _cartesian_kpoints(fractional, lattice)
        spin = self.data["parameters"].get("ISPIN") or 1
        # The DOS windows (from the QE analyzer) expect weights that hold the spin degeneracy.
        factor = 2.0 if spin == 1 and not self.data["noncollinear"] else 1.0
        self.data["kpoint_list"] = [
            {"k": k, "weight": w * factor, "vasp_weight": w}
            for k, w in zip(cartesian, weights)
        ]
        self.data["settings"].append(["k points", str(len(fractional))])
        if lattice:
            self.data["settings"].append(
                ["Unit-cell volume", f"{cell_volume(lattice):.4f} Angstrom^3"]
            )
        calc = self.reference_calculation()
        if calc is None:
            return
        dos = _first_child(calc, "dos")
        self.data["nscf_fermi_energy_ev"] = None
        if dos is not None:
            fermi = _named(dos).get("efermi")
            if fermi is not None and math.isfinite(fermi):
                if (self.data["parameters"].get("ICHARG") or 0) >= 10:
                    # Re-bisected on this run's own k points (a path's spacing
                    # in line mode): not the Fermi level of the SCF run.
                    self.data["nscf_fermi_energy_ev"] = fermi
                else:
                    self.data["fermi_energy_ev"] = fermi
                    # A fixed moment gives each spin a level of its own;
                    # vasprun.xml has one. parse_beside looks for both.
                    moment = self.data["parameters"].get("NUPDOWN")
                    self.data["fermi_of_one_spin"] = (
                        spin == 2 and isinstance(moment, float) and moment >= 0
                    )
        channels = _eigenvalues(_first_child(calc, "eigenvalues"))
        if not channels:
            return
        counts = sorted({len(values) for values, _occupations in channels})
        if counts != [len(fractional)]:
            # A row lost or repeated somewhere: no eigenvalue set can be put at its k point.
            self._band_warning(
                f"Eigenvalues left out: {', '.join(map(str, counts))} k points"
                f" have eigenvalues, the k-point list has {len(fractional)}"
            )
            return
        # vasprun.xml prints occupations to four decimals: summing them gives
        # the magnetization only roughly, so it comes from OSZICAR instead.
        self.data["bands"] = {"kpoints": cartesian, "eigenvalues": _channel_names(channels)}
        self._kpoints_opt(calc, lattice, factor, len(channels))

    def _kpoint_table(self, element, what):
        """(fractional rows, weights, generation param) of a ``<kpoints>`` element.

        A row without three numbers keeps its place with non-finite
        coordinates; weights that are not one number per k point are dropped.
        """
        rows = _varray(element, "kpointlist")
        fractional = [row if len(row) == 3 else [float("nan")] * 3 for row in rows]
        unreadable = [n for n, row in enumerate(rows, start=1) if len(row) != 3]
        if unreadable:
            self._band_warning(
                f"{what}: k point(s) {_format_indices(unreadable)} without three"
                " coordinates, kept with unknown coordinates"
            )
        weight_rows = _varray(element, "weights")
        weights = [row[0] if len(row) == 1 else float("nan") for row in weight_rows]
        if weight_rows and (
            len(weights) != len(fractional) or not all(map(math.isfinite, weights))
        ):
            self._band_warning(
                f"{what}: the weights are unreadable or not one per k point;"
                " the DOS and a weight-0 band path are left out"
            )
            weights = []
        generation = element.find("generation") if element is not None else None
        mode = generation.get("param") if generation is not None else None
        return fractional, weights, mode

    def _kpoints_opt(self, calc, lattice, factor, n_channels):
        """The k points and eigenvalues of VASP 6's KPOINTS_OPT set, when the step has one.

        VASP (6.3 and later) computes them after the SCF from its density and
        writes them in ``<eigenvalues_kpoints_opt>``, with a ``<kpoints>`` of
        their own; ``<eigenvalues>`` keeps the SCF grid.
        """
        block = calc.find("eigenvalues_kpoints_opt")
        if block is None:
            return
        fractional, weights, mode = self._kpoint_table(block.find("kpoints"), "KPOINTS_OPT")
        channels = _eigenvalues(block.find("eigenvalues"))
        reason = None
        if not any(_finite_row(k) for k in fractional):
            reason = "no readable k-point list"
        elif len(channels) != n_channels:
            reason = f"{len(channels)} spin sets where the SCF grid has {n_channels}"
        elif any(len(values) != len(fractional) for values, _occupations in channels):
            reason = f"the eigenvalue sets do not match its {len(fractional)} k points"
        if reason:
            self._band_warning(f"KPOINTS_OPT eigenvalues ignored: {reason}")
            return
        cartesian = _cartesian_kpoints(fractional, lattice)
        self.data["bands_kpoints_opt"] = {
            "kpoints": cartesian,
            "eigenvalues": _channel_names(channels),
            "kpoint_list": [
                {"k": k, "weight": w * factor, "vasp_weight": w}
                for k, w in zip(cartesian, weights)
            ],
            "kpoints_mode": mode,
            # A mesh is no path; a line-mode or explicit list is one.
            "is_path": (mode or "").strip().lower() not in _MESH_MODES,
        }
        self.data["settings"].append(["KPOINTS_OPT k points", str(len(fractional))])

    def _band_warning(self, text):
        logging.warning(
            "VASP: reading the eigenvalues of %s: %s", self.filename or "vasprun.xml", text
        )
        self.data["band_warnings"].append(text)

    def parse_status(self):
        """How the run ended, from what the file holds."""
        data = self.data
        xml_error = data["xml_error"]
        if self.root is None:
            if self._nothing_written:
                data["termination_status"] = "Running (nothing written yet)"
            else:
                data["termination_status"] = "Error termination (not a vasprun.xml)"
            return
        data["filled_on_mesh"] = filled_on_mesh(data)
        calc = data["calculation"] or ""
        nsw = data["parameters"].get("NSW") or 0
        steps = len(self._calculations)
        missed = data["unconverged_scf"]
        error = data["error"]
        skipped_last = self._last_step_skipped()
        if error is not None:
            data["termination_status"] = f"Error termination ({error['message']})"
        elif xml_error is not None:
            data["termination_status"] = _xml_error_status(xml_error, steps)
        elif data["stopped_by_stopcar"]:
            data["termination_status"] = (
                f"Stopped by STOPCAR ({steps} complete ionic steps)"
            )
        elif not self.complete:
            data["termination_status"] = (
                f"Running or stopped early ({steps} complete ionic steps)"
                if skipped_last is None
                else f"Running or stopped early ({steps} complete ionic steps;"
                f" the last has {skipped_last['reason']})"
            )
        elif not steps:
            data["termination_status"] = "Terminated without a complete ionic step"
        elif skipped_last is not None:
            shown = data["scan_steps"][-1]["ionic_step"] if data["scan_steps"] else None
            data["termination_status"] = (
                f"Terminated (ionic step {skipped_last['ionic_step']} has"
                f" {skipped_last['reason']}; "
                + (f"results are of step {shown})" if shown else "no step to show)")
            )
        elif missed and missed[-1] == steps:
            data["termination_status"] = "Terminated (SCF not converged)"
        elif missed:
            data["termination_status"] = (
                f"Terminated (SCF not converged in {len(missed)} of {steps} steps)"
            )
        elif data["unknown_scf"]:
            data["termination_status"] = (
                "Terminated (all NELM steps used; SCF convergence unknown)"
            )
        else:
            data["termination_status"] = "Terminated normally"
        if calc == "ts-search":
            # Whether the dimer method writes "reached required accuracy", and
            # whose forces its ionic steps hold, is not known here: only a yes is told.
            data["converged"] = True if data["outcar_read"] and self._outcar_reached else None
        elif not calc.endswith("relax"):
            data["converged"] = False
        elif data["outcar_read"]:
            data["converged"] = self._outcar_reached
        elif (
            not self.complete
            or missed
            or data["stopped_by_stopcar"]
            or skipped_last is not None
        ):
            data["converged"] = False
        elif data["unknown_scf"] and data["unknown_scf"][-1] == steps:
            data["converged"] = None
        else:
            data["converged"] = self._ediffg_reached()
        if data["converged"] and data["scan_steps"]:
            # VASP judged the relaxation finished; the change between a trial
            # and a corrector step (IBRION = 2) is not what it compared.
            change = data["scan_steps"][-1]["convergence"].get("energy change", {})
            if change.get("converged") == "NO":
                change["converged"] = "INFO"
        if (
            calc.endswith("relax")
            and data["termination_status"] == "Terminated normally"
            and nsw
            and steps >= nsw
            and not data["converged"]
        ):
            # All NSW ionic steps used without reaching EDIFFG, or without a
            # way to tell (a cell relaxation with no OUTCAR beside it).
            data["termination_status"] = (
                "Terminated (geometry not converged)"
                if data["converged"] is False
                else "Terminated (all NSW steps used; convergence unknown)"
            )

    def _ediffg_reached(self):
        """VASP's own test of EDIFFG on the last ionic step: True, False or None (unknown).

        Negative: every free force component below |EDIFFG| (eV/Angstrom),
        unknown for a cell relaxation whose forces pass; positive: the
        energy change of the last step below EDIFFG (eV). A larger change is
        no proof against it in a conjugate-gradient relaxation (IBRION = 2),
        whose last step may correct a trial step (si_pstress_relax: 0.097 eV
        against 1E-4, "reached required accuracy"): None then.
        """
        steps = self.data["scan_steps"]
        if not steps:
            return False
        ediffg = self.data["parameters"].get("EDIFFG")
        if isinstance(ediffg, float) and ediffg < 0:
            # The largest force on any atom (its norm), as VASP tests it.
            largest = steps[-1]["convergence"].get("max gradient", {}).get("value")
            if largest is None or largest >= -ediffg:
                return False
            # With ISIF >= 3 VASP also tests the stress (si_vcrelax went on
            # with zero forces); its threshold is not known here.
            return None if self.data["calculation"] == "vc-relax" else True
        # parse_steps compared the change with EDIFFG.
        change = steps[-1]["convergence"].get("energy change", {})
        if change.get("converged") == "YES":
            return True
        return None if self.data["parameters"].get("IBRION") == 2 and change else False

    # -- OUTCAR and OSZICAR -------------------------------------------------

    def parse_beside(self):
        """Read the OUTCAR and OSZICAR beside the file, when they are of this run.

        vasprun.xml has no error message, no sign of a STOPCAR, no "reached
        required accuracy" and only rounded occupations; OUTCAR and OSZICAR
        have them. An OUTCAR counts as this run's when it started at the
        same date and time; an OSZICAR when its ionic steps and final
        energy agree.
        """
        self._outcar_reached = False
        if self.root is None or not self.filename:
            return
        folder, name = os.path.split(os.path.abspath(self.filename))
        # custodian's copies go together: vasprun.xml.relax1 with OUTCAR.relax1.
        suffix = name.partition(".xml")[2]
        outcar = (suffix and _read_beside(folder, "OUTCAR" + suffix, head_and_tail=True)) or (
            _read_beside(folder, "OUTCAR", head_and_tail=True)
        )
        if outcar and self._same_run(outcar):
            self.data["outcar_read"] = True
            self._outcar_reached = "reached required accuracy" in outcar
            self.data["stopped_by_stopcar"] = bool(_STOP.search(outcar))
            message = _error_message(outcar)
            if message:
                self.data["error"] = {"routine": "VASP", "code": None, "message": message}
            self._site_moments(outcar)
            self._spin_fermi_levels(outcar)
            self._settle_scf(_scf_reached(outcar))
        oszicar = (suffix and _read_beside(folder, "OSZICAR" + suffix)) or (
            _read_beside(folder, "OSZICAR")
        )
        if oszicar:
            self._read_oszicar(oszicar)
        if any("coords" not in step for step in self.data["scan_steps"]):
            self._read_xdatcar(
                (suffix and _read_beside(folder, "XDATCAR" + suffix))
                or _read_beside(folder, "XDATCAR")
            )

    def _spin_fermi_levels(self, outcar):
        """Both Fermi energies of a run with a fixed moment (NUPDOWN), from OUTCAR."""
        level = self.data["fermi_energy_ev"]
        if not self.data["fermi_of_one_spin"] or level is None:
            return
        levels = [(float(v), int(spin)) for v, spin in _SPIN_FERMI.findall(outcar)]
        pairs = [
            (up, levels[n][0])
            for n, (up, spin) in enumerate(levels[:-1], start=1)
            if (spin, levels[n][1]) == (1, 2)
            and min(abs(up - level), abs(levels[n][0] - level)) < 1e-3
        ]
        if not pairs:
            return
        self.data["fermi_of_one_spin"] = False
        up, down = pairs[0 if self._displacement_run() else -1]
        if abs(up - down) > 1e-4:
            self.data["fermi_energies_ev"] = [up, down]
            self.data["fermi_energy_ev"] = None

    def _read_xdatcar(self, text):
        """Positions of the force-field steps vasprun.xml has only the energies of.

        XDATCAR has no date: it is taken when it has the atoms and the cell
        of this run, a frame with the number of every step, and ends next to
        the final positions.
        """
        steps = self.data["scan_steps"]
        missing = [s for s in steps if "coords" not in s]
        what = f"{len(missing)} force-field step(s) in vasprun.xml have energies only"
        self.data["positions_note"] = (
            f"{what}; no XDATCAR of this run beside it to take the positions from"
        )
        frames = {}
        for number, lattice, rows in _xdatcar_frames(text):
            frames[number] = {
                "atoms": list(self._atoms),
                "coords": [frac_to_cart(p, lattice) for p in rows],
                "fractional": rows,
                "lattice": lattice,
            }
        found = [frames.get(s.get("md_step")) for s in missing]
        if not all(found) or len(frames) != len(steps):
            return
        if any(len(f["coords"]) != len(self._atoms) for f in found):
            return
        final = [s for s in self.root.findall("structure") if s.get("name") == "finalpos"]
        final = self._structure(final[0]) if final else None
        if final is None or not _next_to(found[-1], final):
            return
        for step, frame in zip(missing, found):
            _set_structure(step, frame)
        self.data["structures"].extend(found)
        self.data["positions_note"] = f"{what}; their positions are from XDATCAR"

    def _site_moments(self, outcar):
        """Charge and moment of each atom from OUTCAR's last tables.

        VASP integrates them in a sphere of radius RWIGS around each atom
        ("total charge", "magnetization (x)", and (y), (z) for a
        noncollinear run); the last tables are the final SCF's.
        """
        charges = _last_table(outcar, "total charge")
        if not charges:
            return
        axes = [_last_table(outcar, f"magnetization ({a})") for a in "xyz"]
        if not axes[0]:
            return
        noncollinear = bool(self.data.get("noncollinear")) and all(axes)
        moments = []
        for i, charge in enumerate(charges):
            if i >= len(axes[0]):
                break
            site = {"atom_idx": i, "charge": charge}
            if noncollinear and all(i < len(a) for a in axes):
                vector = [a[i] for a in axes]
                site["vector"] = vector
                site["magnetization"] = math.sqrt(sum(v * v for v in vector))
            else:
                site["magnetization"] = axes[0][i]
            moments.append(site)
        self.data["site_moments"] = moments
        self.data["site_moments_warning"] = (
            "OUTCAR's values in a sphere of radius RWIGS around each atom; "
            "they do not add up to the cell's totals"
        )

    def _same_run(self, outcar):
        generator = _named(self.root.find("generator"))
        date = (generator.get("date") or "").split()
        time = (generator.get("time") or "").strip()
        match = _OUTCAR_DATE.search(outcar)
        return bool(match and date and match.group(1).split(".") == date and match.group(2) == time)

    def _read_oszicar(self, text):
        # A last line without its newline may still be being written.
        text = text[: text.rfind("\n") + 1]
        finals = _OSZICAR_STEP.findall(text)
        steps = self.data["scan_steps"]
        if not finals or len(finals) != len(steps):
            return
        try:
            last_ev = float(finals[-1][1])
            # The magnetization of the step the run is shown by.
            mag = [float(v) for v in finals[0 if self._displacement_run() else -1][2].split()]
        except ValueError:
            return
        final_ev = steps[-1]["energy_ry"] * RY_TO_EV
        # OSZICAR prints F= to 8 significant digits.
        if not abs(last_ev - final_ev) <= max(1e-4, 1e-7 * abs(final_ev)):
            return
        self.data["oszicar_read"] = True
        ediff = self.data["parameters"].get("EDIFF")
        if isinstance(ediff, float) and ediff > 0:
            self._settle_scf(_oszicar_reached(text, ediff))
        for final, step in zip(finals, steps):
            # The step's own number: a force-field run writes every NBLOCK-th.
            if "md_step" in step and step["md_step"] != int(final[0]):
                self._set_md_step(step, int(final[0]))
        if self.data["noncollinear"] and len(mag) == 3:
            self.data["total_magnetization_vector"] = mag
            self.data["total_magnetization"] = math.sqrt(sum(v * v for v in mag))
        elif not self.data["noncollinear"] and len(mag) == 1:
            self.data["total_magnetization"] = mag[0]


#: OUTCAR's start line: "executed on  LinuxIFC date 2026.12.17  18:17:33".
_OUTCAR_DATE = re.compile(r"executed on\s+\S+\s+date\s+(\S+)\s+(\S+)")
#: A STOPCAR stop, LSTOP (soft) or LABORT (hard).
_STOP = re.compile(r"(?:hard|soft) stop (?:was set|encountered)")
#: A spin's Fermi energy, printed above its eigenvalues.
_SPIN_FERMI = re.compile(r"Fermi energy:\s+(-?\d+\.\d+)\s+spin component ([12])\b")
#: An OSZICAR ionic step: its number, free energy and, for a magnetic run, mag=.
_OSZICAR_STEP = re.compile(
    r"^\s*(\d+)\s+(?:T=.*?)?F=\s*(\S+).*?(?:mag=\s*([-\d.E+\s]+?))?\s*$",
    re.MULTILINE,
)
#: OUTCAR's head of an electronic step, "Iteration      1(  12)", or its line
#: at the end of a converged SCF.
_ITERATION = re.compile(
    r"-\s*Iteration\s+(\d+)\(\s*\d+\)|aborting loop because EDIFF is reached"
)
#: An OSZICAR electronic step: algorithm, number, E, dE, d eps.
_OSZICAR_ELECTRONIC = re.compile(r"^\s*[A-Z]{3}:\s*\d+\s+\S+\s+(\S+)\s+(\S+)")
#: Files beside vasprun.xml larger than this are not read whole.
_BESIDE_MAX_BYTES = 50_000_000
#: Of a larger OUTCAR: the start (date and time) and the end (the last ionic
#: step's tables, "reached required accuracy", a STOPCAR stop, an error).
_HEAD_BYTES = 1 << 16
_TAIL_BYTES = 20 << 20
_XDATCAR_FRAME = re.compile(r"\s*Direct configuration=\s*(\d+)")
_BOX_EDGE = re.compile(r"^\s*\|(.*)\|\s*$")
_ART = re.compile(r"^[\sERO#]+$")


def _scf_reached(outcar):
    """{ionic step: whether its SCF reached EDIFF} of the steps in an OUTCAR."""
    reached = {}
    step = None
    for match in _ITERATION.finditer(outcar):
        if match.group(1):
            step = int(match.group(1))
            reached[step] = False
        elif step is not None:
            reached[step] = True
    return reached


def _oszicar_reached(text, ediff):
    """{ionic step: whether dE and d eps of its last electronic step are below EDIFF}."""
    reached = {}
    last = None
    for line in text.splitlines():
        electronic = _OSZICAR_ELECTRONIC.match(line)
        if electronic:
            try:
                last = max(abs(float(v)) for v in electronic.groups()) < ediff
            except ValueError:  # fused or overflowed columns
                last = None
            continue
        final = _OSZICAR_STEP.match(line)
        if final:
            if last is not None:
                reached[int(final.group(1))] = last
            last = None
    return reached


def _xml_error(error, original, fed):
    """{"line", "column", "message"} of a ParseError inside the file, or None at its end.

    *fed* is what the XML parser was given: *original* without its leading
    blanks and declaration. An error on the last line, or followed only by
    blanks and NUL bytes, is where a file still being written ends.
    """
    line, column = error.position
    offset = 0
    for _ in range(line - 1):
        offset = fed.find("\n", offset) + 1
        if offset == 0:
            return None
    end_of_line = fed.find("\n", offset)
    if end_of_line < 0 or not fed[end_of_line:].strip(" \t\r\n\x00"):
        return None
    prefix = original[: len(original) - len(fed)]
    if line == 1:
        column += len(prefix) - (prefix.rfind("\n") + 1)
    return {
        "line": line + prefix.count("\n"),
        "column": column + 1,
        "message": expat.ErrorString(error.code) if error.code else str(error),
    }


def _xml_error_status(xml_error, steps):
    return (
        f"Unreadable vasprun.xml ({xml_error['message']} at line {xml_error['line']}, "
        f"column {xml_error['column']}; {steps} complete ionic steps before it)"
    )


def _last_table(text, title):
    """The "tot" column of OUTCAR's last table under *title*, one per atom."""
    start = None
    for match in re.finditer(r"^ *" + re.escape(title) + r" *$", text, re.MULTILINE):
        start = match.end()
    if start is None:
        return []
    values = []
    seen_rows = False
    for line in text[start : start + 200_000].splitlines():
        fields = line.split()
        if fields and fields[0].isdigit():
            try:
                values.append(float(fields[-1]))
            except ValueError:
                break
            seen_rows = True
        elif seen_rows and (not fields or line.lstrip().startswith("-")):
            break
    return values


def _read_beside(folder, name, head_and_tail=False):
    """The text of *name* in *folder*, or "" when there is none.

    A file over _BESIDE_MAX_BYTES is not read whole: with *head_and_tail*
    its first _HEAD_BYTES and last _TAIL_BYTES are, otherwise nothing is.
    """
    path = os.path.join(folder, name)
    try:
        if not os.path.isfile(path):
            return ""
        size = os.path.getsize(path)
        if size <= _BESIDE_MAX_BYTES:
            with open(path, encoding="latin-1") as f:
                return f.read()
        if not head_and_tail:
            logging.warning(
                "VASP: %s is %d bytes, over the %d read beside vasprun.xml; it is ignored",
                path,
                size,
                _BESIDE_MAX_BYTES,
            )
            return ""
        with open(path, "rb") as f:
            head = f.read(_HEAD_BYTES)
            f.seek(max(size - _TAIL_BYTES, _HEAD_BYTES))
            tail = f.read()
    except OSError as error:
        logging.warning("VASP: reading %s beside vasprun.xml failed: %s", path, error)
        return ""
    logging.info(
        "VASP: %s is %d bytes; reading its first %d and last %d bytes",
        path,
        size,
        _HEAD_BYTES,
        _TAIL_BYTES,
    )
    # The tail starts inside a line; the gap is marked by a blank line.
    tail = tail[tail.find(b"\n") + 1 :]
    text = (head + b"\n\n" + tail).decode("latin-1")
    return text.replace("\r\n", "\n").replace("\r", "\n")


def _error_message(text):
    """The text of the last ERROR box VASP printed, or None.

    VASP 6 frames an error in "|" lines, under a banner of the letters
    E R R O R drawn in E, R, O and #, ending with "I REFUSE TO CONTINUE".
    """
    lines = text.splitlines()
    found = None
    for i, line in enumerate(lines):
        if "EEEEEEE  RRRRRR" not in line:
            continue
        words = []
        for follow in lines[i + 1 :]:
            match = _BOX_EDGE.match(follow)
            if not match:
                break
            body = match.group(1).strip()
            if not body or _ART.match(body):
                continue
            if "I REFUSE TO CONTINUE" in body:
                break
            words.append(body)
        if words:
            found = " ".join(words)
    return found


def _ground_state_steps(calc, linear_response=True):
    """The ``<scstep>`` elements of the ground-state SCF of one ionic step.

    A linear-response run (IBRION 7, 8, LEPSILON, LCALCEPS) appends its
    perturbation iterations to the same step, after the step's own
    ``<energy>``: the ground-state SCF is the electronic steps before it.
    Any other run keeps every step.
    """
    scsteps = calc.findall("scstep")
    if not linear_response:
        return scsteps
    ground = []
    for child in calc:
        if child.tag == "energy":
            return ground or scsteps
        if child.tag == "scstep":
            ground.append(child)
    return scsteps


def _energy_criterion(params):
    """A positive EDIFFG (eV; VASP's default 10 EDIFF), or None for a force criterion."""
    ediffg = params.get("EDIFFG")
    if not isinstance(ediffg, float):
        ediffg = 10 * (params.get("EDIFF") or 1e-4)
    return ediffg if ediffg > 0 else None


def _format(value):
    if isinstance(value, list):
        return " ".join(_format(v) for v in value)
    if isinstance(value, bool):
        return "T" if value else "F"
    return str(value).strip()


def _symbol(text):
    """``Si``, ``Fe`` from vasprun's element field (``"Si"``, ``"Fe_pv"``, ``"X "``)."""
    text = text.split("_")[0].strip()
    return text[:1].upper() + text[1:].lower() if text else "X"


def _cartesian_kpoints(fractional, lattice):
    """Fractional k points as cartesian ones in 2 pi / alat, alat = |a1|."""
    if len(lattice) != 3:
        return [list(k) for k in fractional]
    rec = _rec_lattice(lattice)
    if rec is None:
        return [list(k) for k in fractional]
    alat = math.sqrt(sum(v * v for v in lattice[0]))
    return [
        [sum(k[i] * rec[i][c] for i in range(3)) * alat for c in range(3)]
        for k in fractional
    ]


#: ``<generation param>`` values of a k-point mesh (any other list may be a path).
_MESH_MODES = ("gamma", "monkhorst-pack", "auto")


def _finite_row(k):
    return len(k) == 3 and all(math.isfinite(v) for v in k)


def _format_indices(indices, shown=5):
    text = ", ".join(map(str, indices[:shown]))
    return text + (f" and {len(indices) - shown} more" if len(indices) > shown else "")


def _first_child(calc, tag):
    """The first *tag* child of *calc* that is not the KPOINTS_OPT copy, or None."""
    for element in calc.findall(tag):
        if element.get("comment") != "kpoints_opt":
            return element
    return None


def _channel_names(channels):
    """{"none"} or {"up", "down"}: eigenvalues per k point of each spin set."""
    if len(channels) == 2:
        return {"up": channels[0][0], "down": channels[1][0]}
    return {"none": channels[0][0]}


def _eigenvalues(element):
    """[(values per k, occupations per k) per spin] from ``<eigenvalues>``."""
    if element is None:
        return []
    array = element.find("array")
    top = array.find("set") if array is not None else None
    if top is None:
        return []
    channels = []
    for spin in top.findall("set"):
        values, occupations = [], []
        for kpoint in spin.findall("set"):
            rows = [_vector(r) for r in kpoint.findall("r")]
            # An unreadable row keeps its band's place.
            values.append([r[0] if r else float("nan") for r in rows])
            occupations.append([r[1] if len(r) > 1 else float("nan") for r in rows])
        channels.append((values, occupations))
    return channels


def _axes_of(free_axes, i):
    if free_axes and i < len(free_axes):
        return free_axes[i]
    return [True, True, True]


def _set_structure(step, structure):
    for key in ("atoms", "coords", "lattice"):
        step[key] = structure[key]
    step["volume"] = cell_volume(structure["lattice"])


def _algorithm(data, key):
    """An INCAR number that some versions leave out of ``<parameters>``."""
    value = data["incar"].get(key)
    return data["parameters"].get(key) if value is None else value


def _cell_degrees_of_freedom(incar):
    """9 for a freely moving cell, 3 per axis LATTICE_CONSTRAINTS leaves free."""
    flags = incar.get("LATTICE_CONSTRAINTS")
    if isinstance(flags, str):
        flags = [f.strip(".").upper().startswith("T") for f in flags.split()]
    return 3 * sum(map(bool, flags)) if isinstance(flags, list) and len(flags) == 3 else 9


def _xdatcar_frames(text):
    """(number, lattice, fractional rows) of each configuration in an XDATCAR.

    The seven header lines are written once, or before every configuration
    of a run whose cell moves.
    """
    lattice, count = None, 0
    lines = text.splitlines()
    head = 0
    while head < len(lines):
        match = _XDATCAR_FRAME.match(lines[head])
        if match is None and _XDATCAR_FRAME.match("".join(lines[head + 7 : head + 8])):
            scale = _num(lines[head + 1])
            rows = [[_num(v) * scale for v in line.split()] for line in lines[head + 2 : head + 5]]
            counts = [_num(v, int) for v in lines[head + 6].split()]
            valid = scale > 0 and all(len(r) == 3 for r in rows) and None not in counts
            lattice, count = (rows, sum(counts)) if valid else (None, 0)
            head += 7
            continue
        if match is None or lattice is None:
            head += 1
            continue
        rows = [[_num(v) for v in line.split()[:3]] for line in lines[head + 1 : head + 1 + count]]
        if len(rows) == count and all(len(r) == 3 and all(map(math.isfinite, r)) for r in rows):
            yield int(match.group(1)), lattice, rows
        head += 1 + count


def _next_to(structure, other, limit=0.5):
    """Whether every atom of two structures is within *limit* Angstrom, and the cells agree."""
    lattice = structure["lattice"]
    if any(abs(a - b) > 0.05 for u, v in zip(lattice, other["lattice"]) for a, b in zip(u, v)):
        return False
    for p, q in zip(structure["fractional"], other["fractional"]):
        shift = frac_to_cart([a - b - round(a - b) for a, b in zip(p, q)], lattice)
        if math.sqrt(sum(v * v for v in shift)) > limit:
            return False
    return True


def _degrees_of_freedom(free_axes, n_atoms, langevin=False):
    """The degrees of freedom VASP's MD temperature is divided by.

    3N - 3 (the centre of mass is fixed), 3N with the Langevin thermostat
    (MDALGO = 3), which does not fix it; with selective dynamics, the
    number of free coordinates.
    """
    if free_axes and any(not all(axes) for axes in free_axes):
        return max(sum(bool(f) for axes in free_axes for f in axes), 1)
    return 3 * n_atoms if langevin else max(3 * n_atoms - 3, 1)


def _axis_aligned(lattice, tol=1e-6):
    """Whether each cell vector lies along x, y and z in turn."""
    if len(lattice or []) != 3:
        return False
    return all(abs(lattice[i][j]) < tol for i in range(3) for j in range(3) if i != j)


def _free_forces(forces, free_axes, lattice):
    """(forces on the free directions, per-atom Cartesian axes for the windows).

    A flag fixes a fractional coordinate, so the fixed part of a force is
    its coefficient along that cell vector: write the force in the basis of
    the cell vectors, zero the fixed coefficients, and go back. On a cell
    whose vectors lie along x, y, z this zeroes the Cartesian components,
    which keep their axis marks; on a skew cell a partly fixed atom has no
    Cartesian component that is fixed, and is marked free.
    """
    if not free_axes or len(lattice or []) != 3:
        return forces, free_axes
    aligned = _axis_aligned(lattice)
    try:
        inverse = _inverse3([list(row) for row in zip(*lattice)])
    except ZeroDivisionError:
        return forces, free_axes
    out, axes_out = [], []
    for i, force in enumerate(forces):
        axes = _axes_of(free_axes, i)
        if all(axes) or not any(axes) or len(force) != 3:
            out.append(force)
            axes_out.append(axes)
            continue
        coef = [sum(inverse[r][k] * force[k] for k in range(3)) for r in range(3)]
        coef = [c if free else 0.0 for c, free in zip(coef, axes)]
        out.append([sum(coef[r] * lattice[r][k] for r in range(3)) for k in range(3)])
        axes_out.append(list(axes) if aligned else [True] * 3)
    return out, axes_out


def _inverse3(m):
    """Inverse of a 3x3 matrix (rows); ZeroDivisionError when singular."""
    a, b, c = m
    det = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if abs(det) < 1e-12:
        raise ZeroDivisionError("singular cell")
    cof = [
        [b[1] * c[2] - b[2] * c[1], a[2] * c[1] - a[1] * c[2], a[1] * b[2] - a[2] * b[1]],
        [b[2] * c[0] - b[0] * c[2], a[0] * c[2] - a[2] * c[0], a[2] * b[0] - a[0] * b[2]],
        [b[0] * c[1] - b[1] * c[0], a[1] * c[0] - a[0] * c[1], a[0] * b[1] - a[1] * b[0]],
    ]
    return [[v / det for v in row] for row in cof]


def gradient_records(forces, free_axes=None):
    """Gradient records for the Forces window: minus the force, eV/Angstrom.

    *forces* are those on the free directions (``_free_forces``); fixed
    atoms are still marked for the window. *free_axes* is per atom and
    Cartesian (``_free_forces`` gives the marks).
    """
    records = []
    for i, force in enumerate(forces):
        axes = _axes_of(free_axes, i)
        record = {
            "atom_idx": i,
            "vector": [-v if free else 0.0 for v, free in zip(force, axes)],
        }
        if not all(axes):
            record["fixed_axes"] = [k for k, free in zip("xyz", axes) if not free]
        records.append(record)
    return records


def _convergence(forces, free_axes=None, thresholds=None):
    """The largest force on an atom and the RMS force, in the window's keys.

    The largest is the norm of an atom's force on its free components, the
    quantity VASP compares with a negative EDIFFG; atoms fixed in every
    direction are left out.
    """
    norms, components = [], []
    for i, force in enumerate(forces):
        axes = _axes_of(free_axes, i)
        if not any(axes):
            continue
        free = [v if f else 0.0 for v, f in zip(force, axes)]
        norms.append(math.sqrt(sum(v * v for v in free)))
        components.extend(v for v, f in zip(force, axes) if f)
    conv = {}
    if norms:
        conv["max gradient"] = {"value": max(norms)}
        conv["rms gradient"] = {
            "value": math.sqrt(sum(v * v for v in components) / len(components))
        }
    thresholds = thresholds or {}
    for key, value in conv.items():
        limit = thresholds.get(key)
        if limit is None:
            value["converged"] = "INFO"
            continue
        value["tolerance"] = limit
        value["converged"] = "YES" if abs(value["value"]) < limit else "NO"
    return conv
