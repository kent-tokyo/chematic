"""Generate the six-membered aromatic ring spellings used by the benchmark."""
import itertools
import sys

with open(sys.argv[1], "w") as output:
    for atoms in itertools.product("cnp", repeat=6):
        if all(atom == "c" for atom in atoms):
            continue
        for edge in range(6):
            smiles = atoms[0] + "1"
            for index in range(1, 6):
                smiles += ("-" if edge == index - 1 else "") + atoms[index]
            smiles += ("-" if edge == 5 else "") + "1"
            output.write(smiles + "\n")
