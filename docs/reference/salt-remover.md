# Salt remover

`chematic.SaltRemover` (Rust `chematic_chem::salt_remover::SaltRemover`)
ports `rdkit.Chem.SaltRemover.SaltRemover` (RDKit 2026.09).

- Salts are SMARTS patterns, applied in definition order. Each pattern
  deletes every fragment it matches entirely, as
  `Chem.DeleteSubstructs(mol, salt, onlyFrags=True)` does, and is repeated
  until the atom count stops falling.
- The default list is RDKit's `Data/Salts.txt` (15 patterns). Custom lists
  use the same format: one SMARTS per line, `//` comments, and text after
  the first space or tab as a label.
- `dont_remove_everything=True` skips a pattern that would leave no atoms,
  and stops once one fragment remains. Identical last fragments
  (`Cl.Cl`) are kept together, as in RDKit.
- `use_chirality=True` is RDKit's `useChirality`.

```python
import chematic

remover = chematic.SaltRemover()
mol, deleted = remover.strip_mol_with_deleted(
    chematic.from_smiles("CN(C)C.Cl.Cl.[Na+].O")
)
# deleted == [
#   {"smarts": "[Cl,Br,I]", "label": "", "count": 2, "fragments": [("Cl", 2)]},
#   {"smarts": "[Li,Na,K,Ca,Mg]", "label": "", "count": 1, "fragments": [("[Na+]", 1)]},
#   {"smarts": "[O,N]", "label": "", "count": 1, "fragments": [("O", 1)]},
# ]
```

## Removed-fragment counts

RDKit's `StripMolWithDeleted` lists the patterns that removed something,
but not how many fragments each one removed or what they were
(rdkit/rdkit#5345, #8507). Each `deleted` entry here also has `count`
(fragments removed by that pattern) and `fragments` (distinct removed
fragments as canonical SMILES with multiplicities, sorted by SMILES). The
patterns are listed in the same order as RDKit's.

## Differences from RDKit

- The stripped molecule is not re-sanitized (no chematic edit is).
- Definitions are SMARTS only. RDKit also reads SMILES and mol files.

## Evidence

`scripts/validation/rdkit_salt_remover_differential.py` builds salt forms
from a corpus (0 to 4 counterion or solvent fragments from a fixed pool,
plus salt-only inputs) and compares the result with RDKit, with
`dontRemoveEverything` off and on. It checks the stripped graph, the
deleted pattern list, and the per-pattern counts (replayed from RDKit's
loop). On the rdkit-js 10k corpus (`--limit 3000`), 6,670 of 6,672
comparisons match RDKit 2026.09.2. The 2 that differ are not caused by
the salt remover: RDKit's SMILES parser rewrites `OCl(=O)(=O)=O` as
charge-separated `O[Cl+3]([O-])([O-])[O-]`.
