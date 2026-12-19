"""Identity and grading by graph isomorphism with stereo parities.

* Constitution: element, charge, isotope, H count and per-atom unsaturation
  (sum of bond order - 1, which is the same for every Kekulé structure) on
  atoms; bond order on bonds, except that ring bonds of order 1/2 compare
  equal (alternative Kekulé structures).
* Stereo: a specified element of A equals one of B under a mapping when the
  mapped neighbour order gives the same parity (tetrahedral) or the mapped
  substituents give the same cis/trans relation (double bond).
* A specified element is *stereogenic* when inverting it alone gives a
  molecule that no automorphism maps back onto the original (all other
  specifications kept). Non-stereogenic specifications are dropped before
  comparison, repeatedly until nothing changes.
"""
from __future__ import annotations

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

from .model import Mol, key, perm_sign, ring_bond_size

MAX_MAPPINGS = 20000
MAX_STEREO_SEARCH_STATES = 2_000_000


class TooSymmetric(RuntimeError):
    pass


def constitution_graph(mol: Mol) -> nx.Graph:
    g = nx.Graph()
    rings = ring_bond_size(mol)
    unsat = [0] * len(mol.atoms)
    for (a, b), o in mol.bonds.items():
        unsat[a] += o - 1
        unsat[b] += o - 1
    for i, at in enumerate(mol.atoms):
        g.add_node(i, lab=(at.element, at.charge, at.isotope, at.hcount, unsat[i]))
    for (a, b), o in mol.bonds.items():
        cls = "r12" if (a, b) in rings and o in (1, 2) else o
        g.add_edge(a, b, lab=cls)
    return g


def mappings(a: Mol, b: Mol, ga=None, gb=None):
    ga = ga or constitution_graph(a)
    gb = gb or constitution_graph(b)
    if (ga.number_of_nodes() != gb.number_of_nodes()
            or ga.number_of_edges() != gb.number_of_edges()):
        return
    gm = GraphMatcher(ga, gb, node_match=lambda x, y: x["lab"] == y["lab"],
                      edge_match=lambda x, y: x["lab"] == y["lab"])
    for count, m in enumerate(gm.isomorphisms_iter()):
        if count >= MAX_MAPPINGS:
            raise TooSymmetric("too many mappings")
        yield m


def same_constitution(a: Mol, b: Mol) -> bool:
    for _ in mappings(a, b):
        return True
    return False


def tetra_relation(a: Mol, b: Mol, m: dict, c: int):
    """+1 same, -1 inverted, None if not comparable / unspecified in b."""
    if c not in a.tetra:
        return None
    cb = m[c]
    if cb not in b.tetra:
        return None
    na, sa = a.tetra[c]
    nb, sb = b.tetra[cb]
    mapped = tuple(-1 if x == -1 else m[x] for x in na)
    if sorted(mapped) != sorted(nb):
        return None
    return 1 if sa * perm_sign(mapped, nb) == sb else -1


def db_relation(a: Mol, b: Mol, m: dict, k: tuple):
    val = a.db.get(k)
    if val is None:
        return None
    i, j = k
    kb = key(m[i], m[j])
    vb = b.db.get(kb)
    if vb is None:
        return None
    ri, rj, cis = val
    bi = kb[0]
    # align sides
    if m[i] == bi:
        ri_b, rj_b = m[ri], m[rj]
    else:
        ri_b, rj_b = m[rj], m[ri]
    rbi, rbj, cisb = vb
    flips = (ri_b != rbi) + (rj_b != rbj)
    cis_in_b = cis if flips % 2 == 0 else (not cis)
    return 1 if cis_in_b == cisb else -1


def stereo_equal(a: Mol, b: Mol, m: dict) -> bool:
    inv = {v: k for k, v in m.items()}
    if len(a.tetra) != len(b.tetra):
        return False
    a_db = {k for k, v in a.db.items() if v is not None}
    b_db = {k for k, v in b.db.items() if v is not None}
    if len(a_db) != len(b_db):
        return False
    for c in a.tetra:
        if tetra_relation(a, b, m, c) != 1:
            return False
    for k in a_db:
        if db_relation(a, b, m, k) != 1:
            return False
    for c in b.tetra:
        if inv[c] not in a.tetra:
            return False
    return True


def invert(mol: Mol, element) -> Mol:
    out = mol.copy()
    kind, k = element
    if kind == "t":
        n, s = out.tetra[k]
        out.tetra[k] = (n, -s)
    else:
        ri, rj, cis = out.db[k]
        out.db[k] = (ri, rj, not cis)
    return out


def specified_elements(mol: Mol) -> list:
    return [("t", c) for c in sorted(mol.tetra)] + \
           [("d", k) for k in sorted(mol.db) if mol.db[k] is not None]


def _stereo_support_graph(mol: Mol) -> nx.Graph:
    """Color stereo locations, without encoding or comparing their parity.

    Every mapping accepted by stereo_equal must map specified tetrahedral
    centers and specified double bonds onto the same kind of location. These
    colors therefore discard only mappings that stereo_equal would reject.
    """
    g = constitution_graph(mol)
    for c in g.nodes:
        g.nodes[c]["lab"] = (g.nodes[c]["lab"], c in mol.tetra)
    for a, b in g.edges:
        g.edges[a, b]["lab"] = (g.edges[a, b]["lab"], mol.db.get(key(a, b)) is not None)
    return g


def _stereo_isomorphism_exists(a: Mol, b: Mol, graph_a: nx.Graph, graph_b: nx.Graph) -> bool:
    """Find a stereo-preserving mapping, pruning completed stereo units."""
    if (graph_a.number_of_nodes() != graph_b.number_of_nodes()
            or graph_a.number_of_edges() != graph_b.number_of_edges()):
        return False
    class StereoMatcher(GraphMatcher):
        explored = 0

        def semantic_feasibility(self, n1, n2):
            self.explored += 1
            if self.explored > MAX_STEREO_SEARCH_STATES:
                raise TooSymmetric("too many partial stereo mappings")
            if not super().semantic_feasibility(n1, n2):
                return False
            partial = self.core_1.copy()
            partial[n1] = n2
            for c, (neighbors, _) in a.tetra.items():
                if c in partial and all(x == -1 or x in partial for x in neighbors):
                    if tetra_relation(a, b, partial, c) != 1:
                        return False
            for bond, value in a.db.items():
                if value is None:
                    continue
                if all(x in partial for x in (*bond, value[0], value[1])):
                    if db_relation(a, b, partial, bond) != 1:
                        return False
            return True

    gm = StereoMatcher(graph_a, graph_b, node_match=lambda x, y: x["lab"] == y["lab"],
                       edge_match=lambda x, y: x["lab"] == y["lab"])
    return any(stereo_equal(a, b, m) for m in gm.isomorphisms_iter())


def cleanup(mol: Mol) -> Mol:
    """Drop specifications on non-stereogenic elements (fixed point)."""
    out = mol.copy()
    for c in [c for c in out.tetra if _tautomeric_centre(out, c)]:
        del out.tetra[c]
    # With no specified stereo, automorphisms cannot remove anything and
    # enumerating them can exceed the symmetry limit on ordinary mixtures.
    if not specified_elements(out):
        return out
    changed = True
    while changed:
        changed = False
        g = _stereo_support_graph(out)
        for el in specified_elements(out):
            inv = invert(out, el)
            if _stereo_isomorphism_exists(out, inv, g, g):
                if el[0] == "t":
                    del out.tetra[el[1]]
                else:
                    del out.db[el[1]]
                changed = True
                break
    return cleanup_cages(out)


CHALCOGENS = {"O", "S", "Se", "Te"}


def _tautomeric_centre(mol: Mol, c: int) -> bool:
    """P/As/S/Se centre with a terminal =X and a terminal -XH or -X(-)
    (X a chalcogen): moving the H or the charge exchanges the two, so the
    centre is not stereogenic (as in InChI's mobile-H layer); e.g. the
    phosphinate O[P@@H](OR)=O."""
    if mol.atoms[c].element not in {"P", "As", "S", "Se"}:
        return False
    adj = mol.adjacency()
    double = mobile = False
    for x in adj[c]:
        at = mol.atoms[x]
        if at.element not in CHALCOGENS or len(adj[x]) != 1 or at.isotope:
            continue
        o = mol.order(c, x)
        if o == 2 and at.charge == 0:
            double = True
        elif o == 1 and (at.hcount or at.charge < 0):
            mobile = True
    return double and mobile


def _bridgeheads(mol: Mol) -> dict:
    """Tetrahedral centres that are bridgeheads of a bridged ring system,
    grouped by ring system: {group id: [centre, ...]}."""
    from networkx.algorithms.connectivity import local_node_connectivity

    rings = ring_bond_size(mol)
    ring_adj = {i: [] for i in range(len(mol.atoms))}
    for (a, b) in rings:
        ring_adj[a].append(b)
        ring_adj[b].append(a)
    g = nx.Graph()
    g.add_nodes_from(range(len(mol.atoms)))
    g.add_edges_from(mol.bonds)
    heads = []
    for c in mol.tetra:
        if len(ring_adj[c]) < 3:
            continue
        nbrs = set(mol.neighbors(c))
        for x in range(len(mol.atoms)):
            if x != c and x not in nbrs and len(ring_adj[x]) >= 3 \
                    and local_node_connectivity(g, c, x) >= 3:
                heads.append(c)
                break
    groups = {}
    rg = nx.Graph()
    rg.add_nodes_from(range(len(mol.atoms)))
    rg.add_edges_from(rings)
    comp = {}
    for k, nodes in enumerate(nx.connected_components(rg)):
        for n in nodes:
            comp[n] = k
    for c in heads:
        groups.setdefault(comp[c], []).append(c)
    return groups


def cleanup_cages(mol: Mol) -> Mol:
    """Drop a ring system's bridgehead specifications when inverting all of
    them together gives the same molecule (e.g. 1-substituted adamantane:
    single bridgeheads cannot invert, and the cage as a whole is achiral)."""
    groups = _bridgeheads(mol)
    if not groups:
        return mol
    out = mol.copy()
    for members in groups.values():
        if len(members) < 2:
            continue
        inv = out.copy()
        for c in members:
            n, s = inv.tetra[c]
            inv.tetra[c] = (n, -s)
        g = _stereo_support_graph(out)
        if _stereo_isomorphism_exists(out, inv, g, g):
            for c in members:
                del out.tetra[c]
    return out


def identical(a: Mol, b: Mol) -> bool:
    a, b = cleanup(a), cleanup(b)
    return _stereo_isomorphism_exists(a, b, _stereo_support_graph(a), _stereo_support_graph(b))


OUTCOME_ORDER = ["stereo_flip", "stereo_loss", "false_assignment"]


def grade(truth: Mol, out: Mol) -> dict:
    """Classify ``out`` against ``truth`` (both already H-folded)."""
    t, o = cleanup(truth), cleanup(out)
    best = None
    any_map = False
    for m in mappings(t, o):
        any_map = True
        inv = {v: k for k, v in m.items()}
        flips = loss = false = 0
        for c in t.tetra:
            r = tetra_relation(t, o, m, c)
            if r == -1:
                flips += 1
            elif r is None:
                loss += 1
        for k, v in t.db.items():
            if v is None:
                continue
            r = db_relation(t, o, m, k)
            if r == -1:
                flips += 1
            elif r is None:
                loss += 1
        for c in o.tetra:
            if inv[c] not in t.tetra:
                false += 1
        for k, v in o.db.items():
            if v is None:
                continue
            kt = key(inv[k[0]], inv[k[1]])
            if t.db.get(kt) is None:
                false += 1
        score = (flips + loss + false, flips, loss, false)
        if best is None or score < best[0]:
            best = (score, flips, loss, false)
            if score[0] == 0:
                break
    if not any_map:
        return {"outcome": "constitution_change"}
    _, flips, loss, false = best
    counts = {"stereo_flip": flips, "stereo_loss": loss, "false_assignment": false}
    for name in OUTCOME_ORDER:
        if counts[name]:
            return {"outcome": name, **counts}
    return {"outcome": "correct", **counts}
