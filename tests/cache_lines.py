#!/usr/bin/env python3
"""Made-up PriVA caches for the tests, as the lines that
"priva cache-export CACHE --input CACHE --output -" prints: one
[key, value] per line, every value tagged with its Python type, floats
as the hexadecimal bits of the number. write_stand_in() writes a
stand-in "priva" that prints such a file back.
"""
import json
import os
import stat
import struct


def tagged(v):
    if v is None:
        return ["none"]
    if isinstance(v, bool):
        return ["bool", v]
    if isinstance(v, int):
        return ["int", str(v)]
    if isinstance(v, float):
        return ["float", struct.pack(">d", v).hex()]
    if isinstance(v, str):
        return ["str", v]
    if isinstance(v, dict):
        return ["dict", [[tagged(a), tagged(b)] for a, b in v.items()]]
    if isinstance(v, (set, frozenset)):
        return [type(v).__name__, sorted(tagged(x) for x in v)]
    return [type(v).__name__, [tagged(x) for x in v]]


def write_lines(path, entries):
    """entries: a dict, or a set written under the key None."""
    if not isinstance(entries, dict):
        entries = {None: entries}
    with open(path, "w") as out:
        for key, value in entries.items():
            out.write(json.dumps([tagged(key), tagged(value)]) + "\n")


STAND_IN = """#!/bin/sh
# Stand-in for PriVA's program: prints the made-up cache lines.
[ "$1" = cache-export ] && [ "$3" = --input ] && [ "$5" = --output ] &&
    [ "$6" = - ] || { echo "unexpected arguments: $*" >&2; exit 2; }
exec cat "$4"
"""


def write_stand_in(folder):
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "priva")
    with open(path, "w") as out:
        out.write(STAND_IN)
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
