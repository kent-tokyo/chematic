"""RDKit reference for `ReactionTemplateSet` reactant-slot screening.

Writes one `molecule template slot` line for every reactant template of every
reaction SMARTS that matches a molecule, using RDKit's
`isMoleculeReactantOfReaction` reading: `HasSubstructMatch(mol, template,
rxn.GetSubstructParams())`. Compare (sorted) with the output of

    cargo run --release -p chematic-rxn --example template_set_corpus -- \
        templates.smirks molecules.smi rdkit

Usage: python reaction_template_set_rdkit.py templates.smirks molecules.smi out.txt

Shard large runs by blanking lines of the SMILES file (indices are line
numbers, so blank lines keep them aligned).
"""

import sys
import time

from rdkit import Chem, RDLogger
from rdkit.Chem import rdChemReactions

RDLogger.DisableLog("rdApp.*")


def main(templates_path: str, smiles_path: str, out_path: str) -> None:
    reactions = []
    for line in open(templates_path):
        rxn = rdChemReactions.ReactionFromSmarts(line.rstrip("\n"))
        rxn.Initialize()
        reactions.append(rxn)  # keep alive: templates are owned by the reaction
    slots = [
        [r.GetReactantTemplate(i) for i in range(r.GetNumReactantTemplates())] for r in reactions
    ]
    params = [r.GetSubstructParams() for r in reactions]
    smiles = [line.split()[0] if line.strip() else "" for line in open(smiles_path)]
    start = time.time()
    with open(out_path, "w") as out:
        for m, smi in enumerate(smiles):
            mol = Chem.MolFromSmiles(smi) if smi else None
            if mol is None:
                continue
            for t, queries in enumerate(slots):
                for s, query in enumerate(queries):
                    if mol.HasSubstructMatch(query, params[t]):
                        out.write(f"{m} {t} {s}\n")
    print(f"rdkit time {time.time() - start:.1f} s", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:4])
