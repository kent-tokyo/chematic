#!/usr/bin/env python3
"""Run cases.tsv and pairs.tsv through one Python toolkit and print `id<TAB>result`.

    python3 run_python_toolkits.py rdkit|openbabel|indigo|chematic

Each result compares the toolkit with itself: the input and both references are
read by the same toolkit and compared as its canonical stereo SMILES.
"""

import sys
from pathlib import Path

from check import read_table


def mirror(text):
    return text.replace("@@", "\0").replace("@", "@@").replace("\0", "@")


class RDKit:
    def __init__(self):
        from rdkit import Chem, RDLogger, rdBase

        RDLogger.DisableLog("rdApp.*")
        self.chem, self.version = Chem, rdBase.rdkitVersion

    def read(self, smiles):
        mol = self.chem.MolFromSmiles(smiles)
        if mol is None:
            raise ValueError(smiles)
        return mol

    def key(self, smiles):
        return self.chem.MolToSmiles(self.read(smiles))

    def matches(self, smarts, smiles):
        query = self.chem.MolFromSmarts(smarts)
        return self.read(smiles).HasSubstructMatch(query, useChirality=True)


class OpenBabel:
    def __init__(self):
        from openbabel import openbabel as ob

        ob.obErrorLog.SetOutputLevel(0)
        self.ob, self.version = ob, ob.OBReleaseVersion()
        self.conversion = ob.OBConversion()
        self.conversion.SetInAndOutFormats("smi", "can")

    def read(self, smiles):
        mol = self.ob.OBMol()
        if not self.conversion.ReadString(mol, smiles):
            raise ValueError(smiles)
        return mol

    def key(self, smiles):
        return self.conversion.WriteString(self.read(smiles)).strip()

    def matches(self, smarts, smiles):
        query = self.ob.OBSmartsPattern()
        if not query.Init(smarts):
            raise ValueError(smarts)
        return bool(query.Match(self.read(smiles)))


class Indigo:
    def __init__(self):
        from indigo import Indigo

        self.indigo = Indigo()
        self.version = self.indigo.version()

    def key(self, smiles):
        return self.indigo.loadMolecule(smiles).canonicalSmiles()

    def matches(self, smarts, smiles):
        matcher = self.indigo.substructureMatcher(self.indigo.loadMolecule(smiles))
        return matcher.match(self.indigo.loadSmarts(smarts)) is not None


class Chematic:
    def __init__(self):
        from importlib.metadata import version

        import chematic

        self.chematic, self.version = chematic, version("chematic")

    def key(self, smiles):
        return self.chematic.from_smiles(smiles).smiles

    def matches(self, smarts, smiles):
        mol = self.chematic.from_smiles(smiles)
        return bool(mol.find_matches(smarts, use_chirality=True))


TOOLKITS = {"rdkit": RDKit, "openbabel": OpenBabel, "indigo": Indigo, "chematic": Chematic}


def read_smiles(tool, text, forms):
    key = tool.key(text)
    first, second = (tool.key(form) for form in forms)
    if first == second or key not in (first, second):
        return "unspecified"
    return "form_1" if key == first else "form_2"


def read_smarts(tool, text, forms):
    hits = [tool.matches(text, form) for form in forms]
    return {
        (True, True): "both",
        (True, False): "form_1",
        (False, True): "form_2",
        (False, False): "neither",
    }[tuple(hits)]


def classify(tool, case):
    """The result for the input, checked against the input with @ and @@ swapped."""
    read = read_smiles if case["kind"] == "smiles" else read_smarts
    forms = (case["form_1"], case["form_2"])
    try:
        result = read(tool, case["input"], forms)
        swapped = read(tool, mirror(case["input"]), forms)
    except Exception:  # noqa: BLE001 - every toolkit raises its own types
        return "error"
    expected = {"form_1": "form_2", "form_2": "form_1"}.get(result, result)
    return result if swapped == expected else "inconsistent"


def main():
    tool = TOOLKITS[sys.argv[1]]()
    print(f"# {sys.argv[1]} {tool.version}", file=sys.stderr)
    here = Path(__file__).resolve().parent
    for case in read_table(here / "cases.tsv"):
        print(case["id"], classify(tool, case), sep="\t")
    for pair in read_table(here / "pairs.tsv"):
        try:
            hit = "match" if tool.matches(pair["smarts"], pair["smiles"]) else "no match"
        except Exception:  # noqa: BLE001
            hit = "error"
        print(pair["id"], hit, sep="\t")


if __name__ == "__main__":
    main()
