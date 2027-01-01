"""Compare one toolkit per process. Indices refer to SMILES atom order, zero-based."""

import csv
import sys
from importlib.metadata import version
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4] / "validation/opensmiles_stereo/rings"
ENGINES = ("chematic", "rdkit", "openbabel", "indigo", "cdk", "cdk_strict")


class Reject(Exception):
    pass


def graph(elements, edges):
    return tuple(elements), sorted((min(i, j), max(i, j), int(k)) for i, j, k in edges)


def expected_graph(s):
    """Only for the small, neutral, non-aromatic test alphabet. Ignore direction."""
    import re

    tokens = re.findall(r"Cl|[CNOF]|%\d\d|\d|[().=/\\-]", s)
    assert "".join(tokens) == s
    atoms, edges, branches, openings = [], [], [], {}
    prev, order = None, None
    for x in tokens:
        if x.isalpha():
            if prev is not None:
                edges.append((prev, len(atoms), order or 1))
            prev, order = len(atoms), None
            atoms.append(x)
        elif x == "(":
            branches.append(prev)
        elif x == ")":
            prev = branches.pop()
        elif x == ".":
            prev = None
        elif x in ("/", "\\", "-", "="):
            order = 2 if x == "=" else 1
        else:
            k = int(x.lstrip("%"))
            if k in openings:
                other, old = openings.pop(k)
                assert not (order and old and old != order)
                edges.append((other, prev, old or order or 1))
            else:
                openings[k] = prev, order
            order = None
    assert not branches and not openings
    return graph(atoms, edges)


def normalize(opposite, selected, path):
    # Replacing one of the two ligands flips cis/trans. Replacing both preserves it.
    switches = len(set(selected) - {path[0], path[3]})
    return "E" if opposite ^ bool(switches % 2) else "Z"


def adapter(name):
    if name == "chematic":
        import chematic as ch

        def read(s, path, refs):
            try:
                m = ch.from_smiles(s)
            except ch.ChematicInputError as e:
                raise Reject(str(e)) from e
            g = graph(
                [a[0] for a in m.atom_table],
                [(i, j, {"SINGLE": 1, "DOUBLE": 2}[k]) for i, j, k, _ in m.bond_table],
            )
            if not path:
                return g, "graph"
            st = [t["descriptor"] for t in m.cip_stereo() if "bond_atoms" in t]
            return g, st[0] if st else "U"

        return version("chematic"), read

    if name == "rdkit":
        from rdkit import Chem

        def read(s, path, refs):
            m = Chem.MolFromSmiles(s)
            if m is None:
                raise Reject("MolFromSmiles returned None")
            g = graph(
                [a.GetSymbol() for a in m.GetAtoms()],
                [
                    (b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble())
                    for b in m.GetBonds()
                ],
            )
            if not path:
                return g, "graph"
            b = m.GetBondBetweenAtoms(*path[1:3])
            if b is None:
                return g, "unresolved"
            code = str(b.GetStereo())
            if code in ("STEREONONE", "STEREOANY"):
                return g, "U"
            assert code in ("STEREOE", "STEREOZ", "STEREOTRANS", "STEREOCIS")
            return g, normalize(
                code in ("STEREOE", "STEREOTRANS"), list(b.GetStereoAtoms()), path
            )

        return version("rdkit"), read

    if name == "openbabel":
        from openbabel import openbabel as ob

        cv = ob.OBConversion()
        assert cv.SetInFormat("smi")

        def read(s, path, refs):
            m = ob.OBMol()
            if not cv.ReadString(m, s):
                raise Reject("ReadString returned false")
            g = graph(
                [ob.GetSymbol(a.GetAtomicNum()) for a in ob.OBMolAtomIter(m)],
                [
                    (b.GetBeginAtomIdx() - 1, b.GetEndAtomIdx() - 1, b.GetBondOrder())
                    for b in ob.OBMolBondIter(m)
                ],
            )
            if not path:
                return g, "graph"
            f = ob.OBStereoFacade(m)
            b = m.GetBond(path[1] + 1, path[2] + 1)
            if not b:
                return g, "unresolved"
            if not f.HasCisTransStereo(b.GetId()):
                return g, "U"
            st = f.GetCisTransStereo(b.GetId())
            if not st.IsSpecified():
                return g, "U"
            pair = [m.GetAtom(i + 1).GetId() for i in (path[0], path[3])]
            return g, "E" if st.IsTrans(*pair) else "Z" if st.IsCis(
                *pair
            ) else "unresolved"

        return ob.OBReleaseVersion(), read

    if name == "indigo":
        from indigo import Indigo, IndigoException

        ind = Indigo()

        def read(s, path, refs):
            try:
                m = ind.loadMolecule(s)
            except IndigoException as e:
                raise Reject(str(e)) from e
            g = graph(
                [a.symbol() for a in m.iterateAtoms()],
                [
                    (b.source().index(), b.destination().index(), b.bondOrder())
                    for b in m.iterateBonds()
                ],
            )
            if not path:
                return g, "graph"
            found = []
            for k, v in refs.items():
                ref = ind.loadMolecule(v)
                if (
                    ind.exactMatch(m, ref, "ALL") is not None
                    and ind.exactMatch(ref, m, "ALL") is not None
                ):
                    found.append(k)
            return g, found[0] if len(found) == 1 else "unresolved"

        return version("epam.indigo"), read

    import jpype as jp

    jp.startJVM(classpath=[sys.argv[2]])
    c = jp.JPackage("org").openscience.cdk
    parser = c.smiles.SmilesParser(c.silent.SilentChemObjectBuilder.getInstance())
    parser.setStrict(name == "cdk_strict")

    def read(s, path, refs):
        try:
            m = parser.parseSmiles(s)
        except c.exception.InvalidSmilesException as e:
            raise Reject(str(e)) from e

        def ends(b):
            return (int(b.getBegin().getIndex()), int(b.getEnd().getIndex()))

        g = graph(
            [str(a.getSymbol()) for a in m.atoms()],
            [(*ends(b), int(b.getOrder().numeric())) for b in m.bonds()],
        )
        if not path:
            return g, "graph"
        for stereo in m.stereoElements():
            if isinstance(stereo, c.interfaces.IDoubleBondStereochemistry):
                ligands = set().union(*(ends(b) for b in stereo.getBonds())) - set(
                    path[1:3]
                )
                assert len(ligands) == 2
                return g, normalize(
                    str(stereo.getStereo()) == "OPPOSITE", ligands, path
                )
        return g, "U"

    return str(c.CDK.getVersion()), read


def main(name):
    ver, read = adapter(name)
    with (ROOT / "cases.tsv").open(encoding="utf8") as f:
        cases = list(csv.DictReader(f, delimiter="\t"))
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["id", "engine", "version", "observed", "detail"])
    for row in cases:
        s = row["input"]
        path = list(map(int, row["path"].split(","))) if row["path"] else []
        refs = {k: row["reference_" + k] for k in "EZU"}
        info = ""
        print("[" + row["id"] + "]", file=sys.stderr, flush=True)
        try:
            g, obs = read(s, path, refs)
        except Reject as e:
            obs, info = "reject", " ".join(str(e).split())[:300]
        else:
            if row["expected"] == "invalid":
                obs = "accepted"
            elif g != expected_graph(s):
                obs, info = "graph_diff", str(g)
        out.writerow([row["id"], name, ver, obs, info])


if __name__ == "__main__":
    assert sys.argv[1] in ENGINES
    main(sys.argv[1])
