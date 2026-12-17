#!/usr/bin/env python3
"""Remove machine and user details from a VASP output before committing it.

Usage:
    python tools/sanitize_vasp_output.py INPUT OUTPUT [--host NAME ...] [--strip-preamble]

Host names in MPI messages (``Host: name`` and ``[name:pid]``), any further
``--host`` names (host, user, job directory) and absolute paths become
neutral placeholders. ``--strip-preamble`` also drops whatever MPI printed
before VASP's first line in its standard output. The result is checked
again, and the script fails without writing if anything that looks like a
path, a fully qualified host name, an address or POTCAR data is left.

A ``--host`` name is replaced only as a whole word. The script also refuses
to write when that would change VASP's own output: a name that is an element
symbol or a word the committed sample outputs contain (``ion``, ``Si``,
``energy``), or a replacement that alters vasprun.xml's markup or any of its
values other than free-text strings.

POTCAR files are licensed VASP data and must never be committed. OUTCAR
repeats each POTCAR's header after its ``POTCAR:`` line (``SHA256``,
``COPYR``, ``VRHFIN``, ``TITEL``, the parameters, the atomic configuration and
the ``Description`` table, through "PAW grid and wavefunctions read in"). The
sanitizer replaces that block with one line, ``POTCAR_HEADER_REMOVED``, and
keeps the ``POTCAR:`` line with the potential's name, which vasprun.xml also
holds. A header line or a line of a POTCAR's body left behind makes the
check fail.
"""

import argparse
import functools
import os
import re
import sys
import xml.etree.ElementTree as ET

#: Any absolute path of two or more components (/lustre/..., /gpfs/..., /data/...);
#: not a URL, a closing tag or a unit such as eV/A.
_ABS_PATH = r"(?<![\w.<>/:~-])/(?:[\w.+~-]+/)+[^\s'\"<]*"

_PATTERNS = (
    (re.compile(r"^(\s*Host:\s+)\S+", re.MULTILINE), r"\1localhost"),
    (re.compile(r"\[[A-Za-z0-9._-]+:(\d+)\]"), r"[localhost:\1]"),
    (re.compile(r"/(?:home|Users|root|scratch|work|tmp|mnt)/[^\s'\"<]*"), "<path>"),
    (re.compile(_ABS_PATH), "<path>"),
    (re.compile(r"[A-Za-z]:\\[^\s'\"<]*"), "<path>"),
)

#: Left behind by nothing a clean output contains.
SUSPICIOUS = re.compile(
    r"/home/|/Users/|[A-Za-z]:\\|DESKTOP-"
    rf"|{_ABS_PATH}"
    r"|\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b"
    r"|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"
)

#: A fully qualified host name such as node042.hpc.example.ac.jp.
_FQDN = re.compile(
    r"(?<![\w.-])(?=[a-z0-9-]*[a-z])[a-z0-9-]+(?:\.[a-z0-9-]+)+\.[a-z]{2,}(?![\w-])",
    re.IGNORECASE,
)
#: Names that look like host names but are not private.
_SAFE_NAMES = frozenset({"vasp.at", "www.vasp.at"})
#: Endings of file names, which look like a top-level domain.
# fmt: off
_FILE_ENDINGS = frozenset({
    "xml", "gz", "bz2", "xz", "zip", "tar", "tgz", "out", "txt", "dat", "log",
    "vasp", "cif", "xyz", "json", "h5", "hdf5", "py", "png", "pdf",
})

#: Element symbols in lower case, which a --host name must not be.
_ELEMENTS = frozenset({
    "h", "he", "li", "be", "b", "c", "n", "o", "f", "ne", "na", "mg", "al", "si",
    "p", "s", "cl", "ar", "k", "ca", "sc", "ti", "v", "cr", "mn", "fe", "co", "ni",
    "cu", "zn", "ga", "ge", "as", "se", "br", "kr", "rb", "sr", "y", "zr", "nb",
    "mo", "tc", "ru", "rh", "pd", "ag", "cd", "in", "sn", "sb", "te", "i", "xe",
    "cs", "ba", "la", "ce", "pr", "nd", "pm", "sm", "eu", "gd", "tb", "dy", "ho",
    "er", "tm", "yb", "lu", "hf", "ta", "w", "re", "os", "ir", "pt", "au", "hg",
    "tl", "pb", "bi", "po", "at", "rn", "fr", "ra", "ac", "th", "pa", "u", "np",
    "pu", "am", "cm", "bk", "cf", "es", "fm", "md", "no", "lr", "rf", "db", "sg",
    "bh", "hs", "mt", "ds", "rg", "cn", "nh", "fl", "mc", "lv", "ts", "og",
})
# fmt: on

_SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "tests", "sample_outputs"
)

#: Lines in the body of a POTCAR, never in what VASP writes.
POTCAR_BODY = re.compile(
    r"^\s*(?:Error from kinetic energy argument"
    r"|Non local Part|Reciprocal Space Part|Real Space Part"
    r"|PAW radial sets|End of Dataset)",
    re.MULTILINE,
)

#: The first line of a POTCAR header in OUTCAR, after its "POTCAR:" line.
_HEADER_START = re.compile(r"^\s*(?:SHA256|COPYR|VRHFIN|TITEL)\s*=")
#: The last line VASP prints for each POTCAR it read.
_HEADER_END = re.compile(r"^\s*PAW grid and wavefunctions read in")
#: Put where a header was.
HEADER_REMOVED = "   POTCAR_HEADER_REMOVED"

#: Lines of a POTCAR header, never in a sanitized output.
POTCAR_HEADER = re.compile(
    r"^\s*(?:SHA256|COPYR|VRHFIN|TITEL|LULTRA|IUNSCR|RPACOR|RCORE|RDEPT?)\s*=",
    re.MULTILINE,
)

#: VASP's first line on standard output ("running on ...", "vasp.6.4.2 ...").
_BANNER = re.compile(r"^\s*(?:running\s|vasp\.\d)", re.MULTILINE)


def strip_potcar_headers(text):
    """*text* with each POTCAR header block of an OUTCAR replaced by one line.

    A block starts on the line after a ``POTCAR:`` line, when that line is a
    header line (SHA256, COPYR, VRHFIN or TITEL), and ends with "PAW grid and
    wavefunctions read in", or at the first blank line if VASP never printed
    that (an ultrasoft potential).
    """
    lines = text.split("\n")
    out = []
    i = 0
    while i < len(lines):
        line = lines[i]
        out.append(line)
        i += 1
        if not line.lstrip().startswith("POTCAR:") or i >= len(lines):
            continue
        if not _HEADER_START.match(lines[i]):
            continue
        end = i
        while end < len(lines) and not _HEADER_END.match(lines[end]):
            end += 1
        if end == len(lines):  # no PAW line: stop at the first blank line
            end = i
            while end < len(lines) and lines[end].strip():
                end += 1
            end -= 1
        out.append(HEADER_REMOVED)
        i = end + 1
    return "\n".join(out)


def host_pattern(host):
    """A case-insensitive pattern matching *host* as a whole word."""
    return re.compile(
        rf"(?<![A-Za-z0-9]){re.escape(host)}(?![A-Za-z0-9])", re.IGNORECASE
    )


def replace_hosts(text, hosts):
    """*text* with each whole-word occurrence of a *hosts* name made localhost."""
    for host in hosts:
        if host:
            text = host_pattern(host).sub("localhost", text)
    return text


class HostCollision(ValueError):
    """A --host name that cannot be replaced without altering VASP's own output."""


def sanitize(text, hosts=(), strip_preamble=False):
    """The sanitized text; HostCollision if a *hosts* name would damage it."""
    text = strip_potcar_headers(text)
    if strip_preamble:
        match = _BANNER.search(text)
        if match:
            text = text[match.start() :]
    for pattern, replacement in _PATTERNS:
        text = pattern.sub(replacement, text)
    damage = host_damage(text, hosts)
    if damage:
        raise HostCollision("; ".join(damage))
    return replace_hosts(text, hosts)


@functools.cache
def vasp_words(samples=_SAMPLES):
    """The lower-case words with a letter in the committed sample outputs."""
    words = set()
    for folder, _dirs, names in os.walk(samples):
        for name in names:
            with open(
                os.path.join(folder, name), encoding="utf-8", errors="replace"
            ) as f:
                words.update(re.findall(r"[a-z0-9]*[a-z][a-z0-9]*", f.read().lower()))
    return frozenset(words)


def _xml_damage(before, after, host):
    """How replacing *host* changed vasprun.xml beyond free-text strings, or None."""
    try:
        old = ET.fromstring(before)
    except ET.ParseError:
        return None  # not XML, or not whole: nothing to compare
    try:
        new = ET.fromstring(after)
    except ET.ParseError as e:
        return f"replacing {host!r} breaks the XML ({e})"
    for a, b in zip(old.iter(), new.iter()):
        if (a.tag, a.attrib) != (b.tag, b.attrib):
            return f"replacing {host!r} changes the markup <{a.tag} {a.attrib}>"
        free = a.tag == "i" and a.get("type") == "string"
        if not free and (a.text or "").strip() != (b.text or "").strip():
            return f"replacing {host!r} changes the value <{a.tag}>{(a.text or '').strip()}"
    return None


def host_damage(text, hosts, samples=_SAMPLES):
    """Why replacing *hosts* in *text* would alter VASP's own output, as sorted strings."""
    found = set()
    for host in hosts:
        if not host or not host_pattern(host).search(text):
            continue
        if not re.search(r"[A-Za-z]", host):
            found.add(f"--host {host!r} has no letter")
        elif host.lower() in _ELEMENTS:
            found.add(f"--host {host!r} is an element symbol")
        elif host.lower() in vasp_words(samples):
            found.add(f"--host {host!r} is a word VASP itself writes")
        else:
            damage = _xml_damage(text, replace_hosts(text, [host]), host)
            if damage:
                found.add(damage)
    return sorted(found)


def _host_left(text, host):
    """The occurrences of *host* left in *text* that are not inside a word VASP writes."""
    left = set()
    words = vasp_words()
    for m in re.finditer(re.escape(host), text, flags=re.IGNORECASE):
        lo, hi = m.start(), m.end()
        while lo > 0 and text[lo - 1].isalnum():
            lo -= 1
        while hi < len(text) and text[hi].isalnum():
            hi += 1
        word = text[lo:hi]
        if (lo, hi) == (m.start(), m.end()):
            left.add(host)
        elif word.lower() not in words:
            left.add(f"{host} (in {word!r})")
    return left


def fqdn_names(text):
    """Fully qualified host names in *text*, other than known public ones."""
    found = set()
    for m in _FQDN.finditer(text):
        name = m.group(0)
        if name.lower() in _SAFE_NAMES:
            continue
        if name.rsplit(".", 1)[1].lower() in _FILE_ENDINGS:
            continue
        found.add(name)
    return found


def problems(text, hosts=()):
    """What is left that must not be committed, as sorted strings."""
    found = {m.group(0) for m in SUSPICIOUS.finditer(text)}
    found |= fqdn_names(text)
    found |= {f"POTCAR data: {m.group(0).strip()}" for m in POTCAR_BODY.finditer(text)}
    found |= {
        f"POTCAR header: {m.group(0).strip()}" for m in POTCAR_HEADER.finditer(text)
    }
    for host in hosts:
        if host:
            found |= _host_left(text, host)
    return sorted(found)


def main(argv=None):
    """Sanitize one file; exit 1 if anything suspicious is left."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("output")
    parser.add_argument("--host", action="append", default=[])
    parser.add_argument("--strip-preamble", action="store_true")
    args = parser.parse_args(argv)
    if args.input.upper().endswith("POTCAR"):
        print(f"{args.input}: POTCAR files are never committed", file=sys.stderr)
        return 1
    with open(args.input, encoding="utf-8", errors="replace") as f:
        raw = f.read()
    try:
        text = sanitize(raw, args.host, args.strip_preamble)
    except HostCollision as e:
        print(
            f"{args.input}: not written: {e}; edit that name by hand", file=sys.stderr
        )
        return 1
    left = problems(text, args.host)
    if left:
        print(f"{args.input}: still contains {left}", file=sys.stderr)
        return 1
    with open(args.output, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
