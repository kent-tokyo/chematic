"""Two independent minimal examples. Requires only openbabel or epam.indigo."""

import sys

s = "C/C=C/C=CC(/F)=C/C"  # E U Z
if sys.argv[1] == "openbabel":
    from openbabel import openbabel as ob

    cv = ob.OBConversion()
    assert cv.SetInAndOutFormats("smi", "can")

    def write(text):
        m = ob.OBMol()
        assert cv.ReadString(m, text)
        return cv.WriteString(m).strip()

    other = "C/C=C/C=C/C(F)=C/C"  # E E Z
elif sys.argv[1] == "indigo":
    from indigo import Indigo

    ind = Indigo()

    def write(text):
        return ind.loadMolecule(text).canonicalSmiles()

    other = "CC=CC=CC(/F)=C/C"  # U U Z
else:
    raise SystemExit("Choose openbabel or indigo")
first = write(s)
second = write(other)
print(s, "->", first)
print(other, "->", second)
print("Same output:", first == second)
