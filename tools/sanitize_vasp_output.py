#!/usr/bin/env python3
"""Remove machine and user details from a VASP output before committing it.

Usage:
    python tools/sanitize_vasp_output.py INPUT OUTPUT [--host NAME ...] [--strip-preamble]

Host names in MPI messages (``Host: name`` and ``[name:pid]``), any further
``--host`` names (host, user, job directory) and absolute paths become
neutral placeholders. ``--strip-preamble`` also drops whatever MPI printed
before VASP's first line in its standard output. The result is checked
again, and the script fails without writing if anything that looks like a
path, a host, an address or POTCAR data is left.

POTCAR files are licensed VASP data and must never be committed. OUTCAR
echoes each POTCAR's header (``POTCAR:``, ``TITEL``, ``ZVAL``, ``SHA256``,
``COPYR`` and the ``Description`` table), which is kept; lines only the body
of a POTCAR holds make the check fail.
"""

import argparse
import re
import sys

_PATTERNS = (
    (re.compile(r"^(\s*Host:\s+)\S+", re.MULTILINE), r"\1localhost"),
    (re.compile(r"\[[A-Za-z0-9._-]+:(\d+)\]"), r"[localhost:\1]"),
    (re.compile(r"/(?:home|Users|root|scratch|work|tmp|mnt)/[^\s'\"<]*"), "<path>"),
    (re.compile(r"[A-Za-z]:\\[^\s'\"<]*"), "<path>"),
)

#: Left behind by nothing a clean output contains.
SUSPICIOUS = re.compile(
    r"/home/|/Users/|[A-Za-z]:\\|DESKTOP-"
    r"|\b\d{1,3}\.\d{1,3}\.\d{1,3}\.\d{1,3}\b"
    r"|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"
)

#: Lines in the body of a POTCAR, never in what VASP writes.
POTCAR_BODY = re.compile(
    r"^\s*(?:Error from kinetic energy argument"
    r"|Non local Part|Reciprocal Space Part|Real Space Part"
    r"|PAW radial sets|End of Dataset)",
    re.MULTILINE,
)

#: VASP's first line on standard output ("running on ...", "vasp.6.4.2 ...").
_BANNER = re.compile(r"^\s*(?:running\s|vasp\.\d)", re.MULTILINE)


def sanitize(text, hosts=(), strip_preamble=False):
    """The sanitized text."""
    if strip_preamble:
        match = _BANNER.search(text)
        if match:
            text = text[match.start() :]
    for pattern, replacement in _PATTERNS:
        text = pattern.sub(replacement, text)
    for host in hosts:
        if host:
            text = re.sub(re.escape(host), "localhost", text, flags=re.IGNORECASE)
    return text


def problems(text, hosts=()):
    """What is left that must not be committed, as sorted strings."""
    found = {m.group(0) for m in SUSPICIOUS.finditer(text)}
    found |= {f"POTCAR data: {m.group(0).strip()}" for m in POTCAR_BODY.finditer(text)}
    for host in hosts:
        if host and re.search(re.escape(host), text, flags=re.IGNORECASE):
            found.add(host)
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
        text = sanitize(f.read(), args.host, args.strip_preamble)
    left = problems(text, args.host)
    if left:
        print(f"{args.input}: still contains {left}", file=sys.stderr)
        return 1
    with open(args.output, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
