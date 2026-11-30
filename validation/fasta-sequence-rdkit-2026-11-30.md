# FASTA / one-letter sequences vs RDKit — 2026-11-30

Checks `chematic_mol::fasta::sequence_to_molecule` against RDKit's
`Chem.MolFromSequence` for all ten RDKit flavors (0 L-protein, 1 D-protein
for lower case, 2–5 RNA with 5′/3′ phosphate caps, 6–9 DNA with caps).

Command (source build, Linux x86-64):

```sh
cargo build --release -p chematic-mol --example fasta_sequence_probe
python3 scripts/validation/fasta_sequence_rdkit.py --per-flavor 2000 --max-length 120
```

Cases: every single letter of each flavor's alphabet (both cases) plus 2,000
random sequences per flavor of length 1–120, seed 20261130.

| Check | Result |
|---|---|
| Cases | 20,160 |
| Graph: RDKit canonical SMILES of chematic's SMILES = RDKit canonical SMILES of `MolFromSequence` | 20,160 / 20,160 |
| Atom order and labels: element, PDB atom name, residue name, residue number of every atom, in index order | 20,160 / 20,160 |
| `MolToSequence` text | 20,160 / 20,160 |
| chematic errors | 0 |

RDKit version: 2026.09.2 (PyPI wheel).

## RDKit behaviour chematic does not copy

Observed with the same RDKit build:

- `MolFromFASTA(">t1\nAC\n>t2\nGG\n")` (two records) ends the process with a
  segmentation fault. chematic returns two molecules.
- `MolFromFASTA(">x\nAC*\n")` also crashes. chematic accepts a trailing `*`.
- `MolFromFASTA(">x\nA C\n")` returns `C[C@H](N)C=O.N[C@@H](CS)C(=O)O`: the
  space splits the chain into an aldehyde and a free amino acid. chematic
  ignores whitespace inside sequence lines.
- `MolFromSequence("AXZ")` returns `None` without a reason. chematic refuses
  with the letter, line and column.

The residue templates are generated from RDKit by
`scripts/generators/gen_fasta_templates.py`, so this record checks the
assembly (linking, caps, termini, stereo transfer and atom order), not an
independent derivation of residue structures.
