# English name to structure: comparison with OPSIN, fixed before the port

Written 2026-12-25, before the OPSIN port was implemented. It fixes what is
measured, on which names, and what counts as beating OPSIN.

## Compared

- OPSIN 2.10.0 (`opsin-cli` jar, default configuration), through
  `scripts/validation/name_structure/OpsinBatch.java`.
- `chematic_chem::name_to_mol` (refuses ambiguous names) and, once it exists,
  `name_to_mol_report` (returns the structure with the warnings).

## Data

Development (may be read in any detail):

- PubChem names, Hugging Face `kjappelbaum/chemnlp_iupac_smiles`, shard
  `train-00020-of-00045`.
- SureChEMBL names (CC0, <https://zenodo.org/records/16755947>) with
  `fnv1a(name) % 2 == 0`.

Held out (not downloaded or read until the final measurement):

- PubChem shards `train-00007-of-00045` and `train-00033-of-00045`,
  10,000 molecules each, `sample-pubchem --seed 11`.
- SureChEMBL names with `fnv1a(name) % 8 == 1`, 100,000 names. This half was
  counted in earlier measurements (#2458, #2463) and two parser faults were
  read from it, so it is a secondary result only.

PubChem gives each molecule up to five names in different styles; the
reference structure is PubChem's and does not come from a name parser.
SureChEMBL's reference structures were produced with OPSIN, so they favour
OPSIN and cannot show that chematic is better than it.

## Scoring

`compare.py score` compares RDKit canonical isomeric SMILES. A name is
`same`, `stereo` (only the stereochemistry differs), `diff`, `invalid`
(RDKit cannot read the output) or `none` (not read). Names whose reference
RDKit cannot read are excluded for every tool.

- Correct rate: `same` over all names.
- Wrong rate: `diff` + `stereo` + `invalid` over names read.

## Pass criteria

1. PubChem: chematic's correct rate is above OPSIN's, with a two-sided sign
   test over molecules (difference in the number of correct names) at
   p < 0.01. Required for `name_to_mol` and for `name_to_mol_report`.
2. PubChem: chematic's wrong rate is not above OPSIN's.
3. SureChEMBL: `name_to_mol_report` reads a larger share of names than OPSIN.
4. Speed: one thread, names per second not below OPSIN after warm-up.

A criterion that is not met is reported as not met. Fixes are then made on the
development data and measured again on shards not used before.

## Baseline before the port (development data)

| Data | Names | OPSIN read / correct | chematic (#2463) read / correct |
|---|---:|---:|---:|
| PubChem | 39,457 | 96.85% / 96.24% | 13.56% / 13.55% |
| SureChEMBL | 46,236 | 96.40% / 95.13% | 14.84% / 14.83% |
