"""Check which C library ``rand()`` sequence this platform's RDKit sees.

The Avalon toolkit (RDKit ``GetAvalonFP``) breaks ring-perception ties with
``rand()`` after ``srand(1)``. chematic reproduces glibc, Apple Libc and the
Microsoft C runtime (``chematic_fp::AvalonRand``); this script calls the
platform C library through ctypes and checks that its first outputs are the
sequence chematic uses as ``native`` here.

Usage: python libc_rand_probe.py
"""

import ctypes
import ctypes.util
import json
import platform
import sys

# Must match crates/chematic-fp/src/rdkit_avalon/rings.rs tests.
EXPECTED = {
    "glibc": [1804289383, 846930886, 1681692777, 1714636915, 1957747793],
    "apple": [33613, 564950497, 1097816498, 1969887315, 140734212],
    "msvc": [41, 18467, 6334, 26500, 19169],
}


def libc():
    system = platform.system()
    if system == "Windows":
        return "msvc", ctypes.CDLL("ucrtbase")
    if system == "Darwin":
        return "apple", ctypes.CDLL(ctypes.util.find_library("c"))
    return "glibc", ctypes.CDLL(None)


def main():
    kind, lib = libc()
    lib.srand(1)
    got = [lib.rand() for _ in range(5)]
    ok = got == EXPECTED[kind]
    print(json.dumps({"platform": platform.platform(), "native": kind, "rand": got, "match": ok}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
