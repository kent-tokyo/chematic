"""Replay the one-atom V2000 fixture. External tools are opt-in."""
import argparse
import csv
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
TOOLS = ("InChI", "RDKit", "OpenBabel", "CDK", "chematic", "chematic_2699")


def read(name):
    with (HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def require(ok, context):
    if not ok:
        raise ValueError(context)


def mol(symbol, delta, absolute):
    iso = f"M  ISO  1   1{absolute:4}\n" if absolute else ""
    return f"""test_{symbol}_{delta}_{absolute}
  test          2D

  1  0  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 {symbol:<3}{delta:2}  0  0  0  0  0  0  0  0  0  0  0
{iso}M  END
"""


def fixture():
    bases = {r["symbol"]: r for r in read("bases.csv")}
    rows = read("cases.csv")
    require(len(bases) == 118 and len(rows) == 1413, "fixture size")
    blocks = []
    for i, row in enumerate(rows, 1):
        s, d = row["symbol"], int(row["delta"])
        a = int(row["M_ISO"]) if row["M_ISO"] else None
        require(int(row["id"]) == i, i)
        blocks.append(mol(s, d, a))
        for tool in TOOLS:
            value = a or (int(bases[s][tool]) + d if d else 0)
            rejected = tool == "InChI" and s == "H" and d in (3, 4) and not a
            require(row[tool] == ("" if rejected else str(value)), (i, tool))
    require(len(set(blocks)) == len(rows), "duplicate input")
    for key in ("issue_InChI", "SciTegic", "MDL"):
        available = [r for r in bases.values() if r[key]]
        diff = [r["symbol"] for r in available if r[key] != r["InChI"]]
        print(key, len(available) - len(diff), "/", len(available), "differ:", *diff)
    return bases, rows, blocks


def sdf(blocks):
    return "".join(b + "$$$$\n" for b in blocks)


def inchi(binary, bases, rows, blocks):
    # Keep absolutes in the same run as the relative inputs. Compare full IDs
    # within a build because the two builds can use different InChI prefixes.
    controls = [mol(s, 0, int(r["InChI"]) + 1) for s, r in bases.items()]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "input.sdf").write_text(sdf(blocks + controls))
        for output, flag in [("ids", "-AuxNone"), ("out", "-OutputSDF")]:
            subprocess.run([str(binary.resolve()), "input.sdf", output, output + ".log",
                            output + ".err", flag], cwd=root, check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            log = (root / (output + ".log")).read_text()
            require("2 errors" in log and log.count("Unacceptable isotope of hydrogen") == 2,
                    log[-500:])
        ids = {int(i): v for i, v in re.findall(
            r"Structure: (\d+)\n(InChI=.+)", (root / "ids").read_text())}
        masses = {}
        for record in (root / "out").read_text().split("$$$$\n"):
            if not record.strip():
                continue
            i = int(record.splitlines()[0].split()[1])
            mass = re.search(r"M  ISO\s+1\s+1\s+(\d+)", record)
            masses[i] = mass[1] if mass else "0"
    expected = {i for i, r in enumerate(rows, 1) if r["InChI"]}
    expected.update(range(len(rows) + 1, len(rows) + len(controls) + 1))
    require(ids.keys() == masses.keys() == expected, "missing or unexpected IDs")
    for i, row in enumerate(rows, 1):
        require(masses.get(i, "") == row["InChI"], i)
    index = {b: i for i, b in enumerate(blocks, 1)}
    for i, (s, r) in enumerate(bases.items(), len(rows) + 1):
        relative = ids[index[mol(s, 1, None)]]
        issue = ids[index[mol(s, 0, int(r["issue_InChI"]) + 1)]]
        require(relative == ids[i], (s, "absolute control"))
        require((relative == issue) == (r["InChI"] == r["issue_InChI"]), s)
    print(binary, "passed all SDF records and 118 identifier comparisons per table")


def other(jar, rows, blocks):
    import jpype
    from openbabel import openbabel as ob
    from rdkit import Chem

    jpype.startJVM(classpath=[str(jar.resolve())])
    cdk = jpype.JPackage("org").openscience.cdk
    conv = ob.OBConversion()
    require(conv.SetInFormat("mol"), "Open Babel MOL plugin")
    for row, block in zip(rows, blocks, strict=True):
        rd = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
        babel = ob.OBMol()
        require(conv.ReadString(babel, block), row["id"])
        with cdk.io.MDLV2000Reader(jpype.java.io.StringReader(block)) as reader:
            atom = reader.read(cdk.silent.AtomContainer()).getAtom(0)
            values = (rd.GetAtomWithIdx(0).GetIsotope(), babel.GetAtom(1).GetIsotope(),
                      int(atom.getMassNumber() or 0))
        for name, value in zip(("RDKit", "OpenBabel", "CDK"), values, strict=True):
            require(str(value) == row[name], (name, row["id"]))
    print("RDKit, Open Babel and CDK passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--inchi", type=Path, action="append", default=[])
    parser.add_argument("--cdk", type=Path)
    parser.add_argument("--sdf", type=Path)
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--column", choices=TOOLS[-2:], default="chematic")
    args = parser.parse_args()
    bases, rows, blocks = fixture()
    if args.sdf:
        args.sdf.write_text(sdf(blocks))
    for binary in args.inchi:
        inchi(binary, bases, rows, blocks)
    if args.cdk:
        other(args.cdk, rows, blocks)
    if args.probe:
        result = subprocess.run([str(args.probe.resolve())], input=sdf(blocks), text=True,
                                stdout=subprocess.PIPE, check=True)
        for row, value in zip(rows, result.stdout.splitlines(), strict=True):
            require(row[args.column] == value, (args.column, row["id"], value))
        print(args.column, "passed")
