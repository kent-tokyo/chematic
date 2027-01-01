"""Secondary sanity check only. All labels come from the explicit path convention."""

from build_cases import rows
from rdkit import Chem


def key(s):
    m = Chem.MolFromSmiles(s)
    assert m is not None, s
    (bond,) = [b for b in m.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE]
    tag = {"STEREOE": "E", "STEREOZ": "Z", "STEREONONE": "U"}[str(bond.GetStereo())]
    return tag, Chem.MolToSmiles(m, isomericSmiles=False)


seen = set()
for row in rows:
    if not row["path"]:
        continue
    # RDKit rejects %01. Only normalize this alias in this auxiliary topology check.
    s = row["input"].replace("%01", "1")
    _, base = key(s)
    for label in "EZU":
        r = row["reference_" + label]
        assert key(r) == (label, base), (row["id"], r)
        seen.add(r)
assert len(seen) == 18
print("18 reference strings checked against all 70 path-bearing rows")
