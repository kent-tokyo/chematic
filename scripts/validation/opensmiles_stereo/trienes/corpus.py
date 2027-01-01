"""Small, asymmetric trienes. No toolkit is used to label the inputs."""

import argparse
import csv
import re
from functools import lru_cache
from itertools import product
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parents[4] / "validation/opensmiles_stereo/trienes"
NAMES = ("chematic", "rdkit", "openbabel", "indigo", "cdk")
EXAMPLE = r"O1CCC\C(=C/C)C1=C2C(=C/C)/CCCN2"
COUNTER = r"O1CCCC(=C/C)\C1=C2/C(=C/C)CCCN2"
# Left ring, right ring, left chain end, left branch, right branch, right chain end
FAMILIES = {
    "johnmay": ("OCCC", "CCCN", "C", "", "", "C"),
    "small": ("OCC", "CCN", "C", "", "", "C"),
    "large": ("NCCCC", "CCCCO", "C", "", "", "C"),
    "ether": ("OCCC", "CCCO", "C", "", "", "F"),
    "chain": ("", "", "F", "Cl", "Br", "I"),
    "alkyl": ("", "", "C", "F", "Cl", "C"),
    "left_ring": ("OCCC", "", "C", "", "Br", "F"),
    "right_ring": ("", "CCCN", "F", "Cl", "", "C"),
}


def swap(s):
    return {"/": "\\", "\\": "/", "": ""}[s]


def build(family, left, mid, right, placement):
    L, R, x, y, z, w = FAMILIES[family]
    b = "\\" if left == "E" else "/"
    c = "/" if (right == "E") == bool(R) else "\\"
    r = "/"
    # A ring places the higher-priority heteroatom off the triene backbone.
    is_e = (b == c) ^ (bool(L) != bool(R))
    if mid in "EZ" and is_e != (mid == "E"):
        c, r = swap(c), swap(r)
    a = b if L else swap(b)
    d = c
    if placement in ("left", "both"):
        a = ""
    else:
        b = ""
    if placement in ("right", "both"):
        d = ""
    else:
        c = ""
    if L:
        ls = L[0] + "1" + L[1:] + a + f"C(=C/{x}){b}C1"
        k = len(L)
        lp = (k + 3, k, k + 1, k + 2)
        ml = (0, k + 3)
    else:
        ls = f"{x}/C=C({a}{y}){b}C"
        lp = (0, 1, 2, 3)
        ml = (2, 4)
    j = ml[1] + 1
    if R:
        rs = f"C2{c}C(=C{r}{w}){d}{R}2"
        mr = (j, j + 3 + len(R))
        rp = (j, j + 1, j + 2, j + 3)
    else:
        rs = f"C{c}C({d}{z})=C{r}{w}"
        mr = (j, j + 1)
        rp = (j + 2, j + 1, j + 3, j + 4)
    s = ls + "=" + rs
    if placement == "none":
        s = s.replace("/", "").replace("\\", "")
    return s, (lp, ml + mr, rp)


def cases():
    for family in FAMILIES:
        for left, right in product("EZ", repeat=2):
            for mid, p in [
                ("U", "outside"),
                ("U", "left"),
                ("U", "right"),
                ("E", "both"),
                ("Z", "both"),
            ]:
                s, paths = build(family, left, mid, right, p)
                state = left + mid + right
                yield f"{family}-{state}-{p}", family, state, p, s, paths
        s, paths = build(family, "E", "U", "E", "none")
        yield f"{family}-UUU-none", family, "UUU", "none", s, paths

    # With just one branch, only one of the two shared single bonds can be unmarked.
    for family in ("short_R", "short_L"):
        for l, m, r in product("EZU", repeat=3):
            if m == "U":
                placement = (
                    "one"
                    if l != "U" and r != "U"
                    else "partial"
                    if l != "U" or r != "U"
                    else "none"
                )
            elif l == "U" or r == "U":
                continue
            else:
                placement = "both"
            if family == "short_R":
                # C/C=C/C=CC(/F)=C/C
                a = "/" if l != "U" else ""
                b = "/" if l == "E" else swap(a)
                d = "/" if r == "Z" else ("\\" if r == "E" else "")
                e = "/" if r != "U" else ""
                if m != "U":
                    c = b if m == "E" else swap(b)
                    if c != d:
                        e = swap(e)
                    d = ""
                else:
                    c = ""
                s = f"C{a}C=C{b}C=C{c}C({d}F)=C{e}C"
                paths = ((0, 1, 2, 3), (2, 3, 4, 5), (6, 5, 7, 8))
            else:
                # F/C=C(/Cl)C=C/C=C/C
                a = "/" if l != "U" else ""
                branch = "/" if l == "E" else swap(a)
                c = "/" if r != "U" else ""
                d = c if r == "E" else swap(c)
                if m != "U":
                    b = c if m == "E" else swap(c)
                    if b != swap(branch):
                        a = swap(a)
                    branch = ""
                else:
                    b = ""
                s = f"F{a}C=C({branch}Cl){b}C=C{c}C=C{d}C"
                paths = ((0, 1, 2, 3), (2, 4, 5, 6), (5, 6, 7, 8))
            state = l + m + r
            yield f"{family}-{state}-{placement}", family, state, placement, s, paths

    # Keep the middle bond specified and leave at least one outer bond unspecified.
    # The shared marks define the middle. Only the unspecified ends lose their mark.
    for left, mid, right in product("EZU", "EZ", "EZU"):
        if "U" not in (left, right):
            continue
        s, paths = build(
            "chain", left.replace("U", "E"), mid, right.replace("U", "E"), "both"
        )
        if left == "U":
            s = s.replace("F/", "F", 1)
        if right == "U":
            s = s[:-2] + s[-1]
        state = left + mid + right
        yield f"chain-{state}-middle", "chain", state, "middle", s, paths


CASES = list(cases())


def save(path, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def load(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@lru_cache(None)
def parse(s):
    """Parse only the neutral subset emitted here, retaining written edge directions."""
    tok = re.findall(r"Cl|Br|[CNOFI]|%\d\d|\d|[()=/\\-]", s)
    assert "".join(tok) == s, s
    G = nx.Graph()
    prev = None
    stack = []
    rings = {}
    directions = {}
    mark = ""

    def link(i, j, m):
        assert not G.has_edge(i, j)
        G.add_edge(i, j, order=2 if m == "=" else 1)
        if m in ("/", "\\"):
            directions[i, j] = 1 if m == "/" else -1
            directions[j, i] = -directions[i, j]

    for t in tok:
        if t.isalpha():
            n = len(G)
            G.add_node(n, el=t)
            if prev is not None:
                link(prev, n, mark)
            prev = n
            mark = ""
        elif t == "(":
            stack.append(prev)
        elif t == ")":
            prev = stack.pop()
        elif t in ("/", "\\", "=", "-"):
            mark = t
        else:
            k = int(t.lstrip("%"))
            if k in rings:
                other, m = rings.pop(k)
                if m and mark:
                    assert m == swap(mark)
                if m:
                    link(other, prev, m)
                else:
                    link(prev, other, mark)
            else:
                rings[k] = (prev, mark)
            mark = ""
    assert not rings and not stack and not mark
    return G, directions


def state_text(s, paths):
    G, dirs = parse(s)

    def side(i, j, ref):
        assert G.has_edge(i, ref) and G.edges[i, j]["order"] == 2
        signs = {
            dirs[i, k] * (1 if k == ref else -1)
            for k in G[i]
            if k != j and (i, k) in dirs
        }
        assert len(signs) <= 1, (s, i, j, signs)
        return next(iter(signs), 0)

    def state(a, b, c, d):
        v = side(b, c, a) * side(c, b, d)
        return {-1: "E", 1: "Z", 0: "U"}[v]

    return "".join(state(*p) for p in paths)


@lru_cache(None)
def align(s, t, paths):
    G = parse(s)[0]
    H = parse(t)[0]
    gm = nx.isomorphism.GraphMatcher(
        G, H, node_match=lambda a, b: a == b, edge_match=lambda a, b: a == b
    )
    candidates = {
        tuple(tuple(m[i] for i in p) for p in paths) for m in gm.isomorphisms_iter()
    }
    if len(candidates) != 1:
        raise ValueError((s, t, len(candidates)))
    return candidates.pop()


def inputs():
    assert len(CASES) == len({c[4] for c in CASES}) == 212
    result = []
    for id_, family, state, p, s, paths in CASES:
        assert state_text(s, paths) == state, (s, paths, state)
        result.append(
            {
                "id": id_,
                "family": family,
                "expected": state,
                "placement": p,
                "input": s,
                "paths": "|".join(",".join(map(str, p)) for p in paths),
            }
        )
    original = next(v for v in CASES if v[4] == EXAMPLE)
    assert original[2] == "EUE"
    assert state_text(COUNTER, align(EXAMPLE, COUNTER, original[5])) == "EZE"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output file")
    save(args.output, inputs())
