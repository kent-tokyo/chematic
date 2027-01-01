"""Run one toolkit per process. See README for pinned dependencies."""
import argparse
import json
from pathlib import Path
import re
import sys

from run import input_sha256


def rdkit(direct=False, raw=False):
    from rdkit import Chem, rdBase
    from rdkit.Chem import rdinchi
    print(rdBase.rdkitVersion, rdinchi.GetInchiVersion(), file=sys.stderr)

    def generate(mol):
        fn = rdinchi.MolBlockToInchi if direct else rdinchi.MolToInchi
        value, code, message, *_ = fn(mol)
        if code not in (0, 1):
            raise ValueError(message)
        return value, rdinchi.InchiToInchiKey(value)

    def parse(text):
        if direct:
            return text
        return Chem.MolFromMolBlock(text, sanitize=not raw, removeHs=not raw, strictParsing=True)

    return parse, generate


def babel():
    from openbabel import openbabel as ob
    print(ob.OBReleaseVersion(), file=sys.stderr)
    reader, writer, keys = (ob.OBConversion() for _ in range(3))
    if not (reader.SetInFormat("mol") and writer.SetOutFormat("inchi")
            and keys.SetOutFormat("inchikey")):
        raise RuntimeError("Open Babel format plugin missing")

    def parse(text):
        mol = ob.OBMol()
        if reader.ReadString(mol, text):
            return mol
        return None

    def generate(mol):
        return writer.WriteString(mol).strip(), keys.WriteString(mol).strip()

    return parse, generate


def cdk(jar, direct=False, kekule=False, aromatic=False):
    import jpype
    jpype.startJVM(classpath=[str(jar.resolve(strict=True))])
    cls = jpype.JClass
    reader = cls("org.openscience.cdk.io.MDLV2000Reader")
    container = cls("org.openscience.cdk.silent.AtomContainer")
    string = cls("java.io.StringReader")
    factory = cls("org.openscience.cdk.inchi.InChIGeneratorFactory").getInstance()
    if aromatic:
        factory.setIgnoreAromaticBonds(False)
    print(cls("org.openscience.cdk.CDK").getVersion(), file=sys.stderr)

    jna = cls("io.github.dan2097.jnainchi.JnaInchi")
    print(jna.getInchiLibraryVersion(), file=sys.stderr)

    def parse(text):
        if direct:
            return text
        r = reader(string(text))
        try:
            return r.read(container())
        finally:
            r.close()

    def generate(mol):
        if kekule and any(str(b.getOrder()) == "UNSET" for b in mol.bonds()):
            cls("org.openscience.cdk.aromaticity.Kekulization").kekulize(mol)
        gen = jna.molToInchi(mol) if direct else factory.getInChIGenerator(mol)
        if str(gen.getStatus()) not in ("SUCCESS", "WARNING"):
            raise ValueError(str(gen.getMessage()))
        value = gen.getInchi()
        if direct:
            return str(value), str(jna.inchiToInchiKey(value).getInchiKey())
        return str(value), str(gen.getInchiKey())

    return parse, generate


def convert(text, parse, generate):
    stage = "parse"
    try:
        mol = parse(text)
        if mol is None:
            raise ValueError("reader rejected input")
        stage = "generation"
        value, key = generate(mol)
        if not value or not value.startswith("InChI=1S/"):
            raise ValueError(f"missing or nonstandard InChI {value!r}")
        if not key or not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
            raise ValueError(f"invalid key {key!r}")
        return [value, key]
    except Exception as exc:
        return ["ERROR", f"{stage}: {str(exc)[:300]}"]


def evaluate(case, parse, generate):
    result = {k: v for k, v in case.items() if k != "mol"}
    result["input_sha256"] = input_sha256(case["mol"])
    result["pair"] = convert(case["mol"], parse, generate)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tool", choices=("rdkit", "babel", "cdk", "rdkit_direct", "cdk_direct", "cdk_kekule", "cdk_aromatic", "rdkit_raw"))
    parser.add_argument("--jar", type=Path, default=Path("cdk.jar"))
    parser.add_argument("--out", type=Path, default=Path("out"))
    args = parser.parse_args()
    adapter = {
        "rdkit": rdkit, "babel": babel, "cdk": lambda: cdk(args.jar),
        "rdkit_direct": lambda: rdkit(direct=True),
        "rdkit_raw": lambda: rdkit(raw=True),
        "cdk_aromatic": lambda: cdk(args.jar, aromatic=True),
        "cdk_kekule": lambda: cdk(args.jar, kekule=True),
        "cdk_direct": lambda: cdk(args.jar, direct=True),
    }[args.tool]()
    with (args.out / "cases.jsonl").open(encoding="utf8") as src, (
        args.out / (args.tool + ".jsonl")
    ).open("w", encoding="utf8") as dst:
        for line in src:
            print(json.dumps(evaluate(json.loads(line), *adapter)), file=dst, flush=True)


if __name__ == "__main__":
    main()
