"""Each adapter reads a fresh molecule, inspects stereo and optionally writes it."""

import sys
from importlib.metadata import version
from pathlib import Path

from corpus import CASES, align, load, save, state_text


def adapter(name, jar):
    if name == "rdkit":
        from rdkit import Chem

        def apply(s, paths, family, write):
            m = Chem.MolFromSmiles(s)
            assert m is not None
            if write:
                return "", Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)
            codes = {"STEREOE": "E", "STEREOZ": "Z", "STEREONONE": "U"}
            st = "".join(
                codes[str(m.GetBondBetweenAtoms(b, c).GetStereo())]
                for a, b, c, d in paths
            )
            return st, ""

        return version("rdkit"), apply
    if name == "chematic":
        import chematic

        def apply(s, paths, family, write):
            m = chematic.from_smiles(s)
            if write:
                return "", m.smiles
            codes = {
                frozenset(i["bond_atoms"]): i["descriptor"]
                for i in m.cip_stereo()
                if "bond_atoms" in i
            }
            st = "".join(codes.get(frozenset([b, c]), "U") for a, b, c, d in paths)
            return st, ""

        return version("chematic"), apply
    if name == "openbabel":
        from openbabel import openbabel as ob

        cv = ob.OBConversion()
        assert cv.SetInAndOutFormats("smi", "can")

        def apply(s, paths, family, write):
            m = ob.OBMol()
            assert cv.ReadString(m, s)
            if write:
                return "", cv.WriteString(m).strip()
            f = ob.OBStereoFacade(m)

            def state(a, b, c, d):
                bond = m.GetBond(b + 1, c + 1)
                assert bond.GetBondOrder() == 2
                if not f.HasCisTransStereo(bond.GetId()):
                    return "U"
                st = f.GetCisTransStereo(bond.GetId())
                if not st.IsSpecified():
                    return "U"
                pair = m.GetAtom(a + 1).GetId(), m.GetAtom(d + 1).GetId()
                assert st.IsTrans(*pair) != st.IsCis(*pair)
                return "E" if st.IsTrans(*pair) else "Z"

            st = "".join(state(*p) for p in paths)
            return st, ""

        return ob.OBReleaseVersion(), apply
    if name == "indigo":
        from indigo import Indigo

        ing = Indigo()
        refs = {}
        for _, fam, code, placement, s, _ in CASES:
            if placement not in ("left", "right"):
                refs.setdefault(fam, {})[code] = ing.loadMolecule(s)

        def apply(s, paths, family, write):
            m = ing.loadMolecule(s)
            if write:
                return "", m.canonicalSmiles()
            stereo = {
                frozenset((b.source().index(), b.destination().index())): b.bondStereo()
                for b in m.iterateBonds()
                if b.bondOrder() == 2
            }
            present = tuple(bool(stereo[frozenset((b, c))]) for a, b, c, d in paths)
            hits = [
                st
                for st, ref in refs[family].items()
                if tuple(x != "U" for x in st) == present
                and ing.exactMatch(m, ref, "ALL") is not None
                and ing.exactMatch(ref, m, "ALL") is not None
            ]
            assert len(hits) == 1, (s, present, hits)
            return hits[0], ""

        return version("epam.indigo"), apply
    assert name == "cdk"
    import jpype as jp

    jp.startJVM(classpath=[jar])
    cdk = jp.JPackage("org").openscience.cdk
    parser = cdk.smiles.SmilesParser(cdk.silent.SilentChemObjectBuilder.getInstance())
    parser.setStrict(False)
    gen = cdk.smiles.SmilesGenerator.absolute()

    def ends(b):
        return {int(b.getBegin().getIndex()), int(b.getEnd().getIndex())}

    def apply(s, paths, family, write):
        m = parser.parseSmiles(s)
        if write:
            return "", str(gen.create(m))
        stereo = {
            frozenset(ends(t.getStereoBond())): t
            for t in m.stereoElements()
            if isinstance(t, cdk.interfaces.IDoubleBondStereochemistry)
        }

        def state(a, b, c, d):
            st = stereo.get(frozenset([b, c]))
            if st is None:
                return "U"
            lig = set().union(*(ends(z) for z in st.getBonds())) - {b, c}
            assert len(lig) == 2
            opposite = str(st.getStereo()) == "OPPOSITE"
            return "E" if opposite ^ (len(lig - {a, d}) == 1) else "Z"

        code = "".join(state(*p) for p in paths)
        return code, ""

    return str(cdk.CDK.getVersion()), apply


def run(name, jar, target, mode):
    ver, apply = adapter(name, jar)
    samples = {row[0]: row for row in CASES}
    rows = []
    if mode == "write":
        for key, fam, state, p, s, paths in CASES:
            before, _ = apply(s, paths, fam, False)
            _, out = apply(s, paths, fam, True)
            assert out
            refs = align(s, out, paths)
            literal = state_text(out, refs)
            rows.append(
                {
                    "id": key,
                    "writer": name,
                    "version": ver,
                    "expected": state,
                    "initial": before,
                    "encoded": literal,
                    "output": out,
                }
            )
    else:
        for r in load(target / "writers.tsv"):
            key, fam, state, _p, s, paths = samples[r["id"]]
            out = r["output"]
            after, _ = apply(out, align(s, out, paths), fam, False)
            rows.append(
                {
                    "id": key,
                    "writer": r["writer"],
                    "reader": name,
                    "version": ver,
                    "expected": state,
                    "initial": r["initial"],
                    "encoded": r["encoded"],
                    "reread": after,
                }
            )
    save(target / f"{mode}-{name}.tsv", rows)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2], Path(sys.argv[3]), sys.argv[4])
