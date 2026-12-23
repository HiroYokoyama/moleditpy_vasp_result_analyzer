"""Every sample run, read whole.

Two checks cover each folder of sample_outputs, failed runs included: the main
results are read a second time straight from OUTCAR, OSZICAR, EIGENVAL and
XDATCAR, and a digest of everything the plugin's readers return is compared
with expected.json, so a change in any value shows up.

After an intended change, rewrite the digests and review the diff:
    python tests/test_job_outputs.py --update
"""

import importlib
import json
import math
import os
import re
import sys
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import _samples
from _parser_loader import load_standalone_parser

EXPECTED = os.path.join(_samples.SAMPLES, "expected.json")
RY = 13.605693122994
_READERS = {
    "pdos": "read_pdos",
    "fatbands": "read_projections",
    "modes": "read_modes",
    "optics": "read_optics",
}
_PACKAGE = load_standalone_parser("job_outputs").__package__
_CACHE = {}


def _module(name):
    return importlib.import_module(f"{_PACKAGE}.{name}")


def _cases():
    return sorted(
        name
        for name in os.listdir(_samples.SAMPLES)
        if os.path.isdir(os.path.join(_samples.SAMPLES, name))
    )


def _runs():
    """The cases with a vasprun.xml: all but the NEB."""
    return [c for c in _cases() if os.path.isfile(_file(c, "vasprun.xml"))]


def _file(case, name):
    return os.path.join(_samples.SAMPLES, case, name)


def _text(case, name):
    """The text of a file, "" when the run left none."""
    if not os.path.isfile(_file(case, name)):
        return ""
    with open(_file(case, name), encoding="utf-8") as handle:
        return handle.read()


def _data(case):
    """What the plugin reads from *case*, as {key: value}, read once."""
    if case not in _CACHE:
        _CACHE[case] = _read(case)
    return _CACHE[case]


def _read(case):
    data = {}
    if case in _runs():
        parser = _module("parser").VASPParser()
        path = _file(case, "vasprun.xml")
        parser.load_from_memory(_module("detect").read_vasp_text(path), path)
        data = dict(parser.data)
        data["filename"] = None
        data["band_gap"] = _module("bandgap").band_gap(parser.data)
        data["md_rows"] = _module("results").md_rows(data["scan_steps"])
        data["energy_rows"] = _module("energy_analysis").energy_rows(data)
        postproc = _module("postproc")
        for kind, _title in postproc.available(parser):
            data[kind] = getattr(postproc, _READERS[kind])(parser)
        outcar = _file(case, "OUTCAR")
        if os.path.isfile(outcar) and _module("elastic").has_tensor(outcar):
            data["elastic"] = _module("elastic").read_outcar(outcar)
    elif os.path.isdir(_file(case, "00")):
        data["neb"] = _module("neb").read_neb(os.path.join(_samples.SAMPLES, case))
        del data["neb"]["directory"]  # where the checkout is
        for image in data["neb"]["images"]:
            image["path"] = None
    folder = os.path.join(_samples.SAMPLES, case)
    if any(name.endswith(".gz") for name in os.listdir(folder)):
        volumetric = _module("volumetric")
        for path in volumetric.files_beside(_samples.expanded(case)):
            volume = volumetric.read(path)
            grid = volume["blocks"][0]
            # As numbers: the mean of a LOCPOT is rounding noise around zero.
            data["volume " + os.path.basename(path).replace(".", " ")] = {
                "grid": [int(n) for n in volume["grid"]],
                "volume": float(volume["volume"]),
                "unit": volume["unit"],
                "values": [float(v) for v in (grid.min(), grid.max(), grid.mean())],
                "electrons": volumetric.electrons(volume, 0),
            }
    return data


def _leaves(value):
    """Every number and text inside nested *value*, in a fixed order."""
    if isinstance(value, dict):
        for key in sorted(value, key=str):
            yield str(key)
            yield from _leaves(value[key])
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _leaves(item)
    else:
        yield value


def _digest(value):
    """*value* itself when it is a scalar, else its size, sums and text checksum."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    total = size = 0.0
    words = []
    for leaf in _leaves(value):
        if isinstance(leaf, complex):
            total += leaf.real + leaf.imag
            size += abs(leaf)
        elif isinstance(leaf, (int, float)) and not isinstance(leaf, bool) and math.isfinite(leaf):
            total += leaf
            size += abs(leaf)
        else:
            words.append(str(leaf))
    return {
        "entries": len(value),
        "sum": round(total, 6),
        "abs_sum": round(size, 6),
        "text": zlib.crc32("\n".join(words).encode("utf-8")),
    }


def _digests(case):
    return {k: _digest(v) for k, v in _data(case).items() if v not in (None, [], {}, "")}


def _same(got, want):
    """Equal, allowing floating-point noise between platforms."""
    if isinstance(got, dict) and isinstance(want, dict):
        # The noise of a sum is that of its terms, also where they cancel.
        noise = max(1e-9 * want.get("abs_sum", 0.0), 2e-6)
        return got.keys() == want.keys() and all(
            math.isclose(got[k], want[k], abs_tol=noise)
            if k in ("sum", "abs_sum")
            else _same(got[k], want[k])
            for k in got
        )
    if isinstance(got, float) or isinstance(want, float):
        if not isinstance(got, (int, float)) or not isinstance(want, (int, float)):
            return False
        return math.isclose(got, want, rel_tol=1e-9, abs_tol=2e-6)
    return got == want


class TestDigests(unittest.TestCase):
    def test_nothing_the_readers_return_has_changed(self):
        with open(EXPECTED, encoding="utf-8") as handle:
            expected = json.load(handle)
        self.assertEqual(sorted(expected), _cases())
        for case, want in expected.items():
            got = _digests(case)
            changed = [
                f"{key}: {want.get(key)} -> {got.get(key)}"
                for key in sorted(got.keys() | want.keys())
                if not _same(got.get(key), want.get(key))
            ]
            with self.subTest(case=case):
                self.assertEqual(changed, [])


#: OSZICAR's line of an ionic step.
_STEP = re.compile(
    r"^ *(\d+) (?:T= *(\S+) E= *(\S+) )?F= *(\S+) E0= *(\S+)"
    r"(?: +EK= *(\S+) SP= *(\S+) SK= *(\S+))?(?:.*mag= *(.+))?",
    re.MULTILINE,
)


class TestAgainstTheText(unittest.TestCase):
    """The main results, read a second time without the parser."""

    def test_every_ionic_step_of_oszicar(self):
        checked = 0
        for case in _runs():
            lines = _STEP.findall(_text(case, "OSZICAR"))
            steps = _data(case)["scan_steps"]
            with self.subTest(case=case):
                self.assertEqual(len(steps), len(lines))
                for step, (number, temp, total, free, _e0, kin, *_rest) in zip(steps, lines):
                    free = float(free)
                    self.assertAlmostEqual(
                        step["energy_ry"] * RY, free, delta=max(1e-7 * abs(free), 1e-7)
                    )
                    if temp:
                        self.assertEqual(step["md_step"], int(number))
                        self.assertAlmostEqual(step["temperature_k"], float(temp), delta=0.51)
                        self.assertAlmostEqual(step["constant_ry"] * RY, float(total), delta=2e-5)
                        self.assertAlmostEqual(step["ekin_ry"] * RY, float(kin), delta=1e-4)
                    checked += 1
        self.assertGreater(checked, 300)

    def test_free_energy_of_outcar(self):
        for case in _runs():
            found = re.findall(r"free  energy   TOTEN  = +(\S+) eV", _text(case, "OUTCAR"))
            data = _data(case)
            if not found or data["final_energy_ry"] is None:
                continue
            got = (data["final_energy_ry"] - (data["pv_ry"] or 0.0)) * RY
            if data["force_field_steps"]:
                continue  # the last step has no electronic energy
            with self.subTest(case=case):
                want = found[0 if data["calculation"] == "phonon" else -1]
                dispersion = [c for c in data["energy_components"] if c["label"] == "Edisp"]
                if not dispersion:
                    self.assertAlmostEqual(got, float(want), delta=1e-5)

    def test_eigenvalues_of_eigenval(self):
        checked = 0
        for case in _runs():
            lines = [l.split() for l in _text(case, "EIGENVAL").splitlines()[7:]]
            bands = _data(case)["bands"]
            if not bands or not lines or _data(case)["calculation"] == "phonon":
                continue
            channels = list(bands["eigenvalues"].values())
            rows = [r for r in lines if r and r[0].isdigit() and len(r) == 1 + 2 * len(channels)]
            for spin, per_k in enumerate(channels):
                got = [e for values in per_k for e in values]
                want = [float(r[1 + spin]) for r in rows]
                with self.subTest(case=case, spin=spin):
                    self.assertEqual(len(got), len(want))
                    self.assertLess(max(abs(a - b) for a, b in zip(got, want)), 1.1e-4)
            checked += 1
        self.assertGreater(checked, 10)

    def test_positions_of_xdatcar(self):
        checked = 0
        for case in _runs():
            steps = [s for s in _data(case)["scan_steps"] if "md_step" in s]
            blocks = _text(case, "XDATCAR").split("Direct configuration=")[1:]
            if not steps or not blocks:
                continue
            geometry = _module("geometry")
            with self.subTest(case=case):
                self.assertEqual(len(steps), len(blocks))
                for step, block in zip(steps, blocks):
                    number, *rows = block.splitlines()
                    self.assertEqual(int(number), step["md_step"])
                    for row, xyz in zip(rows, step["coords"]):
                        want = [float(v) for v in row.split()]
                        inverse = geometry._inverse(step["lattice"])
                        here = geometry._matmul_row(xyz, inverse)
                        # XDATCAR folds the positions into the cell.
                        apart = [a - b - round(a - b) for a, b in zip(here, want)]
                        self.assertLess(max(map(abs, apart)), 1e-6)
            checked += 1
        self.assertGreater(checked, 6)

    def test_stress_of_outcar(self):
        for case in _runs():
            data = _data(case)
            rows = re.findall(r"^  in kB +(.+)$", _text(case, "OUTCAR"), re.MULTILINE)
            if not rows or data["pressure_kbar"] is None:
                continue
            row = rows[0 if data["calculation"] == "phonon" else -1].split()
            with self.subTest(case=case):
                want = sum(map(float, row[:3])) / 3
                self.assertAlmostEqual(data["pressure_kbar"], want, delta=2e-3)

    def test_the_modes_and_their_atoms(self):
        checked = 0
        for case in _runs():
            if "modes" not in _data(case):
                continue
            text = _text(case, "OUTCAR").split("Eigenvectors and eigenvalues of the dynamical")[1]
            blocks = re.split(r"\n +\d+ f(?=[ /])", text.split("Finite differences")[0])[1:]
            modes = _data(case)["modes"]
            atoms = len(modes["structure"]["atoms"])
            printed = []
            for block in blocks[: len(modes["modes"])]:
                sign = -1.0 if block.startswith("/i") else 1.0
                frequency = sign * float(re.search(r"(\S+) cm-1", block).group(1))
                rows = [list(map(float, l.split()))[3:] for l in block.splitlines()[2 : 2 + atoms]]
                printed.append((frequency, rows))
            masses = modes["structure"]["masses"]
            with self.subTest(case=case):
                self.assertEqual(len(printed), len(modes["modes"]))
                for mode in modes["modes"]:
                    got = [c.real * math.sqrt(m) for u, m in zip(mode["vector"], masses) for c in u]
                    # Degenerate modes come in any order.
                    near = [r for f, r in printed if abs(f - mode["cm1"]) < 2e-3]
                    apart = [math.dist(got, [v for row in r for v in row]) for r in near]
                    self.assertLess(min(apart), 1e-5)
            checked += 1
        self.assertGreater(checked, 3)

    def test_moments_of_oszicar_and_outcar(self):
        for case in _runs():
            data = _data(case)
            lines = _STEP.findall(_text(case, "OSZICAR"))
            if data["total_magnetization"] is None:
                continue
            moment = lines[0 if data["calculation"] == "phonon" else -1][-1].split()
            with self.subTest(case=case):
                want = math.hypot(*map(float, moment)) if len(moment) > 1 else float(moment[0])
                self.assertAlmostEqual(data["total_magnetization"], want, places=6)

    def test_how_each_run_ended(self):
        for case in _runs():
            data = _data(case)
            text = _text(case, "OUTCAR")
            with self.subTest(case=case):
                if "I REFUSE TO CONTINUE" in text:
                    self.assertTrue(data["termination_status"].startswith("Error"))
                if (data["calculation"] or "").endswith("relax"):
                    self.assertEqual(data["converged"], "reached required accuracy" in text)


def _update():
    digests = {case: _digests(case) for case in _cases()}
    with open(EXPECTED, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(digests, handle, indent=1, sort_keys=True, ensure_ascii=False)
        handle.write("\n")


if __name__ == "__main__":
    if "--update" in sys.argv:
        _update()
    else:
        unittest.main()
