"""OpenSMILES reader and writer (tetrahedral @/@@ and / \\ double bonds).

The reader accepts what toolkits write as isomeric SMILES: organic subset and
bracket atoms, aromatic lowercase atoms (kekulized here), branches, ring
closures incl. ``%nn``, ``.`` and the bond symbols ``- = # $ : / \\``.
Unsupported chirality classes (@TB, @OH, @SP, @AL) raise ``Unsupported``.
"""
from __future__ import annotations

import random
import re

from .model import (
    SMILES_AT,
    Atom,
    Mol,
    bond_sum,
    default_hcount,
    fold_hydrogens,
    kekulize,
    key,
    perm_sign,
)


class Unsupported(ValueError):
    pass


ORGANIC = ["Cl", "Br", "B", "C", "N", "O", "P", "S", "F", "I"]
AROMATIC_ORGANIC = ["b", "c", "n", "o", "p", "s"]
BRACKET = re.compile(
    r"\[(\d+)?([A-Z][a-z]?|se|as|te|si|b|c|n|o|p|s|\*)"
    r"(@@|@(?:TH[12]|AL\d+|SP\d+|TB\d+|OH\d+)?)?(H\d*)?([+-]+\d*)?(:\d+)?\]")


def parse(smiles: str) -> Mol:
    mol = Mol()
    aromatic_atoms, aromatic_bonds = set(), set()
    bracket = {}  # atom -> explicit H count
    chiral = {}  # atom -> '@' | '@@'
    nbr_order = {}  # atom -> list of neighbours in SMILES order
    h_slot = {}  # atom -> index in nbr_order where implicit H / lone pair goes
    dir_bonds = {}  # (u, v) written order -> '/' or '\\'
    explicit_order = {}  # key -> order given by symbol
    rings = {}
    stack = []
    prev = None
    pending = None  # bond symbol
    i = 0
    n = len(smiles)

    def new_atom(atom: Atom, arom: bool):
        nonlocal prev, pending
        idx = mol.add_atom(atom)
        if arom:
            aromatic_atoms.add(idx)
        nbr_order[idx] = []
        if prev is not None:
            bond(prev, idx, pending)
            h_slot[idx] = 1
        else:
            h_slot[idx] = 0
        pending = None
        prev = idx
        return idx

    def bond(u, v, sym, lists=True):
        if sym == ".":
            return
        order = {None: 1, "-": 1, "/": 1, "\\": 1, "=": 2, "#": 3, "$": 4, ":": 1}[sym]
        if order == 4:
            raise Unsupported("quadruple bond")
        mol.add_bond(u, v, order)
        if sym in ("/", "\\"):
            dir_bonds[(u, v)] = sym
        if sym is None and u in aromatic_atoms and v in aromatic_atoms:
            aromatic_bonds.add(key(u, v))
        if sym == ":":
            aromatic_bonds.add(key(u, v))
        if sym is not None and sym != ":":
            explicit_order[key(u, v)] = order
        if lists:
            nbr_order[u].append(v)
            nbr_order[v].append(u)

    while i < n:
        ch = smiles[i]
        if ch == "[":
            m = BRACKET.match(smiles, i)
            if not m:
                raise ValueError(f"bad bracket atom at {i}")
            iso, sym, chi, hs, chg, _cls = m.groups()
            if sym == "*":
                raise Unsupported("wildcard atom")
            arom = sym[0].islower()
            element = sym.capitalize() if arom else sym
            charge = 0
            if chg:
                sign = 1 if chg[0] == "+" else -1
                rest = chg.lstrip("+-")
                charge = sign * (int(rest) if rest else len(chg))
            atom = Atom(element, charge, int(iso) if iso else 0, 0)
            idx = new_atom(atom, arom)
            hcount = 0
            if hs:
                hcount = int(hs[1:]) if len(hs) > 1 else 1
            bracket[idx] = hcount
            if chi:
                if chi in ("@", "@TH1"):
                    chiral[idx] = "@"
                elif chi in ("@@", "@TH2"):
                    chiral[idx] = "@@"
                else:
                    raise Unsupported(f"chirality {chi}")
                if hcount:
                    nbr_order[idx].insert(h_slot[idx], -1)
            i = m.end()
            continue
        matched = False
        for sym in ORGANIC:
            if smiles.startswith(sym, i):
                new_atom(Atom(sym), False)
                i += len(sym)
                matched = True
                break
        if matched:
            continue
        if ch in AROMATIC_ORGANIC:
            new_atom(Atom(ch.upper()), True)
            i += 1
            continue
        if ch == "(":
            stack.append(prev)
            i += 1
            continue
        if ch == ")":
            prev = stack.pop()
            i += 1
            continue
        if ch in "-=#$:/\\.":
            pending = ch
            if ch == ".":
                prev = None
                pending = None
            i += 1
            continue
        if ch.isdigit() or ch == "%":
            if ch == "%":
                num = int(smiles[i + 1:i + 3])
                i += 3
            else:
                num = int(ch)
                i += 1
            if num in rings:
                other, osym, slot = rings.pop(num)
                sym = pending or osym
                bond(other, prev, sym, lists=False)
                nbr_order[prev].append(other)
                nbr_order[other][slot] = prev
                dir_bonds.pop((other, prev), None)
                if pending in ("/", "\\"):
                    dir_bonds[(prev, other)] = pending
                elif osym in ("/", "\\"):
                    dir_bonds[(other, prev)] = osym
                pending = None
            else:
                nbr_order[prev].append(("ring", num))
                rings[num] = (prev, pending, len(nbr_order[prev]) - 1)
                pending = None
            continue
        raise ValueError(f"unexpected {ch!r} at {i}")
    if rings:
        raise ValueError("unclosed ring")

    # Hydrogen counts and kekulization.
    needs_pi = set()
    for a in range(len(mol.atoms)):
        at = mol.atoms[a]
        if a in bracket:
            at.hcount = bracket[a]
        if a in aromatic_atoms:
            nb = bond_sum(mol, a)  # aromatic bonds count 1 here
            hs = bracket.get(a, 0)
            if at.element in ("C", "B", "N", "P", "As"):
                base = default_hcount(at.element, at.charge, 0)
                if a in bracket:
                    if base - nb - hs >= 1:
                        needs_pi.add(a)
                elif base - nb >= 1:
                    needs_pi.add(a)
            elif at.element in ("Se", "S", "O") and at.charge > 0:
                if default_hcount(at.element, at.charge, 0) - nb - hs >= 1:
                    needs_pi.add(a)
    kekulize(mol, needs_pi, aromatic_bonds)
    for k, o in explicit_order.items():
        mol.bonds[k] = o
    for a, at in enumerate(mol.atoms):
        if a not in bracket:
            at.hcount = default_hcount(at.element, at.charge, bond_sum(mol, a))

    # Tetrahedral centres.
    for a, chi in chiral.items():
        order = list(nbr_order[a])
        if len(order) == 3 and -1 not in order:
            order.insert(h_slot[a], -1)  # lone pair
            if h_slot[a] == 0:
                # OpenSMILES does not say where a lone pair goes when the
                # centre starts the string; toolkits differ. Flag it.
                mol.flags.append(("lone_pair_first", a))
        if len(order) != 4:
            continue  # not tetrahedral (e.g. allene centre): ignored
        sign = SMILES_AT if chi == "@" else -SMILES_AT
        mol.tetra[a] = (tuple(order), sign)

    # Double bonds.
    def dirval(sub_, atom):
        if (sub_, atom) in dir_bonds:
            return 1 if dir_bonds[(sub_, atom)] == "/" else -1
        if (atom, sub_) in dir_bonds:
            return -1 if dir_bonds[(atom, sub_)] == "/" else 1
        return 0

    for (u, v), o in list(mol.bonds.items()):
        if o != 2:
            continue
        ref = []
        for atom, partner in ((u, v), (v, u)):
            found = None
            for s in nbr_order[atom]:
                if s in (-1, partner) or isinstance(s, tuple):
                    continue
                d = dirval(s, atom)
                if d:
                    found = (s, d)
                    break
            ref.append(found)
        if ref[0] and ref[1]:
            mol.db[(u, v)] = (ref[0][0], ref[1][0], ref[0][1] * ref[1][1] == 1)
    if mol.db:
        # Marks around a double bond in a ring smaller than 8 do not declare
        # E/Z (the ring fixes it); conjugated marks often reach such bonds.
        from .geometry import ring_size_ok
        from .model import ring_bond_size

        sizes = ring_bond_size(mol)
        for b in [b for b in mol.db if not ring_size_ok(sizes.get(b))]:
            del mol.db[b]
    flags = mol.flags
    mol = fold_hydrogens(mol)
    mol.flags = flags
    return mol


# ---------------------------------------------------------------- writer

def _needs_bracket(mol: Mol, a: int, chiral: bool) -> bool:
    at = mol.atoms[a]
    if chiral or at.charge or at.isotope or at.element not in ORGANIC:
        return True
    return default_hcount(at.element, at.charge, bond_sum(mol, a)) != at.hcount


def write(mol: Mol, seed: int | None = None, start: int | None = None) -> str:
    """Kekulé isomeric SMILES; atom visiting order randomised by ``seed``."""
    rng = random.Random(seed)
    n = len(mol.atoms)
    adj = mol.adjacency()
    if seed is not None:
        for row in adj:
            rng.shuffle(row)
    visited = [False] * n
    ring_counter = [0]
    free = []
    ring_open = {}  # (a, b) -> number
    written_nbrs = {a: [] for a in range(n)}
    h_slot = {}
    tree_parent = {}

    # First pass: DFS tree to find ring closures.
    def dfs_tree(root):
        stack = [(root, None)]
        seen_edges = set()
        while stack:
            a, p = stack.pop()
            if visited[a]:
                continue
            visited[a] = True
            tree_parent[a] = p
            kids = [b for b in adj[a] if b != p]
            for b in reversed(kids):
                if not visited[b]:
                    stack.append((b, a))
        return seen_edges

    roots = []
    starts = list(range(n))
    if seed is not None:
        rng.shuffle(starts)
    if start is not None:
        starts.remove(start)
        starts.insert(0, start)
    for s in starts:
        if not visited[s]:
            roots.append(s)
            dfs_tree(s)
    tree_edges = {key(a, p) for a, p in tree_parent.items() if p is not None}
    ring_edges = [k for k in mol.bonds if k not in tree_edges]

    # Second pass: emit, recording neighbour order as written.
    visited = [False] * n
    tokens = []
    dir_plan = _plan_directions(mol, tree_parent, ring_edges)

    def bond_symbol(u, v):
        o = mol.order(u, v)
        if o == 2:
            return "="
        if o == 3:
            return "#"
        if (u, v) in dir_plan:
            return dir_plan[(u, v)]
        if (v, u) in dir_plan:
            # written as u..v but planned as v..u: reverse the symbol
            return "\\" if dir_plan[(v, u)] == "/" else "/"
        return ""

    def atom_token(a):
        at = mol.atoms[a]
        chiral = a in mol.tetra
        if not _needs_bracket(mol, a, chiral):
            return at.element, False
        t = "["
        if at.isotope:
            t += str(at.isotope)
        t += at.element
        t += "{CHI}" if chiral else ""
        if at.hcount:
            t += "H" + (str(at.hcount) if at.hcount > 1 else "")
        if at.charge:
            t += ("+" if at.charge > 0 else "-") + (str(abs(at.charge)) if abs(at.charge) > 1 else "")
        return t + "]", True

    atom_tok_index = {}

    def emit(a, parent):
        visited[a] = True
        tok, br = atom_token(a)
        if parent is not None:
            written_nbrs[a].append(parent)
            h_slot[a] = 1
        else:
            h_slot[a] = 0
        if br and mol.atoms[a].hcount and a in mol.tetra:
            written_nbrs[a].append(-1)
        atom_tok_index[a] = len(tokens)
        tokens.append(tok)
        for k in ring_edges:
            if a in k:
                other = k[0] if k[1] == a else k[1]
                if k in ring_open:
                    num = ring_open.pop(k)
                    tokens.append(_rnum(num))
                    free.append(num)
                    free.sort()
                else:
                    if free:
                        num = free.pop(0)
                    else:
                        ring_counter[0] += 1
                        num = ring_counter[0]
                    ring_open[k] = num
                    tokens.append(bond_symbol(a, other) + _rnum(num))
                written_nbrs[a].append(other)
        kids = [b for b in adj[a] if tree_parent.get(b) == a and not visited[b]]
        for idx, b in enumerate(kids):
            written_nbrs[a].append(b)
            branch = idx < len(kids) - 1
            if branch:
                tokens.append("(")
            tokens.append(bond_symbol(a, b))
            emit(b, a)
            if branch:
                tokens.append(")")

    for r_i, r in enumerate(roots):
        if r_i:
            tokens.append(".")
        emit(r, None)
    # Ring-closure partners written on the *later* atom must be recorded on
    # the earlier atom at its digit position: emit() already appended the
    # partner at that point for both ends.
    for a, (nb, sign) in mol.tetra.items():
        wn = list(written_nbrs[a])
        if len(wn) == 3 and -1 not in wn:
            wn.insert(h_slot[a], -1)
        if sorted(wn) != sorted(nb):
            raise ValueError("neighbour mismatch while writing chirality")
        s = sign * perm_sign(wn, nb)
        tok = tokens[atom_tok_index[a]]
        tokens[atom_tok_index[a]] = tok.replace("{CHI}", "@" if s == SMILES_AT else "@@")
    return "".join(tokens)


def _rnum(num: int) -> str:
    return str(num) if num < 10 else f"%{num}"


def _plan_directions(mol: Mol, tree_parent, ring_edges) -> dict:
    """Assign '/' or '\\' to single bonds so every specified db is encoded.

    Returns {(u, v): sym} meaning the bond written from u to v carries sym.
    Writing direction follows the DFS tree (parent -> child); ring-closure
    bonds are not used as references.
    """
    if not mol.db:
        return {}
    ring_set = set(ring_edges)

    def written(u, v):
        return (u, v) if tree_parent.get(v) == u else (v, u)

    # variable per single bond: value +1 for '/', -1 for '\\' (as written)
    # dir(sub, atom) = +c if written sub->atom, -c if written atom->sub
    # First pick one usable single bond per side, preferring bonds already
    # picked by a neighbouring double bond (conjugated systems share them).
    marked = set()
    picks = []
    for (i, j), val in sorted(mol.db.items()):
        if val is None:
            continue
        for atom, partner in ((i, j), (j, i)):
            cand = [x for x in mol.neighbors(atom)
                    if x != partner and mol.order(atom, x) == 1 and key(atom, x) not in ring_set]
            if not cand:
                raise Unsupported("no usable single bond for E/Z")
            shared = [x for x in cand if key(atom, x) in marked]
            marked.add(key(atom, (shared or cand)[0]))
        picks.append((i, j, val))
    # Every marked bond next to a double bond is read as a reference by some
    # reader, so constrain all of them, pairwise across the double bond.
    constraints = []  # (bondA, coefA, bondB, coefB, product)
    for i, j, (ri, rj, cis) in picks:
        sides = []
        for atom, ref, partner in ((i, ri, j), (j, rj, i)):
            terms = []
            for x in mol.neighbors(atom):
                if x == partner or key(atom, x) not in marked:
                    continue
                flip = 1 if x == ref else -1
                u, v = written(atom, x)
                coef = 1 if (u, v) == (x, atom) else -1
                terms.append(((u, v), coef * flip))
            sides.append(terms)
        for ta in sides[0]:
            for tb in sides[1]:
                constraints.append((ta[0], ta[1], tb[0], tb[1], 1 if cis else -1))
        # two marks on the same atom must also agree with each other
        for terms in sides:
            for k in range(1, len(terms)):
                constraints.append((terms[0][0], terms[0][1], terms[k][0], terms[k][1], -1))
    value = {}
    graph = {}
    for a, ca, b, cb, p in constraints:
        rel = ca * cb * p  # value[a] * value[b] must equal rel
        graph.setdefault(a, []).append((b, rel))
        graph.setdefault(b, []).append((a, rel))
    for start in graph:
        if start in value:
            continue
        value[start] = 1
        stack = [start]
        while stack:
            x = stack.pop()
            for y, rel in graph[x]:
                want = value[x] * rel
                if y in value:
                    if value[y] != want:
                        raise Unsupported("inconsistent E/Z direction marks")
                else:
                    value[y] = want
                    stack.append(y)
    return {k: ("/" if v == 1 else "\\") for k, v in value.items()}
