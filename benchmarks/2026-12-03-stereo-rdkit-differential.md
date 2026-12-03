# Stereochemistry differential against RDKit 2026.09.3 (2026-12-03)

Script: [`scripts/validation/rdkit_stereo_differential.py`](../scripts/validation/rdkit_stereo_differential.py).
Records: [published 1.2.12](../validation/results/stereo-rdkit-differential-v1.2.12-2026-12-03.json)
and [this change](../validation/results/stereo-rdkit-differential-2026-12-03.json)
(development wheel on main `65755ff8`). Host: Linux x86-64, CPython 3.13,
RDKit 2026.09.3 from PyPI.

Each molecule is read by `Chem.MolFromSmiles` and by
`chematic.from_smiles(s).rdkit_parsed()`. Corpora:

| Corpus | Rows | Source |
|---|---:|---|
| rdkit-js-10k | 10,000 | `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` |
| stress-v1 | 4,072 | `validation/cosmolkit_comparison/corpora/stress-v1.smi` |
| stereoisomers-v1 | 10,349 | up to three fully specified stereoisomers per molecule of the two corpora above, drawn by RDKit `EnumerateStereoisomers(maxIsomers=3, rand=Random(line))` |

## Molecules that differ from RDKit

`compared` counts molecules where the lane applies (for CIP: at least one
side reports a label).

| Lane | Corpus | Compared | 1.2.12 | This change |
|---|---|---:|---:|---:|
| CIP labels, default `cip_stereo()` vs `rdCIPLabeler` | rdkit-js-10k | 1,687 | 112 | **0** |
| | stress-v1 | 1,100 | 126 | **5** |
| | stereoisomers-v1 | 10,275 | 1,543 | **95** |
| `GetStereoisomerCount` | rdkit-js-10k | 10,000 | 50 | **0** |
| | stress-v1 | 4,058 | 43 | **1** |
| | stereoisomers-v1 | 10,349 | 69 | **0** |
| `FindMolChiralCenters` | all three | 24,407 | 1 | 1 |
| canonical isomeric SMILES | all three | 13,112 | 1 | 1 |
| `EnumerateStereoisomers` | all three | 24,218 | 26 | 26 |

### What remains

- **CIP, 95 + 5 molecules.** 28 are deliberate abstentions: a wildcard `*`
  next to (or reversing) the centre (`cip_stereo_unresolved()` reports
  `oracle_unstable`). 127 differences sit on dative-bond molecules from the
  stress corpus (`C->...` ring double bonds with E/Z labels, mostly). The
  rest are 2 E/Z bonds next to `As=N`, and 3 centres next to a `[3cH]`
  (mass number 3 on carbon, below natural carbon).
- **Isomer enumeration, 26.** 20 are RDKit spelling: its enumerator emits
  a SMILES that RDKit itself canonicalizes differently after a reparse; the
  reparsed strings equal chematic's. The others are radicals or atom-mapped
  ring stereo, `[H]/N=C(/N)N` (RDKit keeps the explicit `[H]`), and one
  `[N+2]` tetrazole chematic's RDKit reader refuses to kekulize.

## Changes measured here

- `cip_stereo()` now defaults to the accurate engine (`mode="legacy"` keeps
  the old one). The legacy engine differs from `rdCIPLabeler` on 15% of the
  fully specified stereoisomers.
- The accurate engine labels P and As centres with a hydrogen and a lone
  pair (`C[P@H]CC`, `C1CC[P@H]C1`), and acyclic P centres whose two ester
  branches are enantiomorphic (`r`/`s`). 366 random atom orders of 23 such
  centres, sulfoxides and selenoxides all match RDKit.
- `rdkit_stereoisomer_count` no longer counts cumulated double bonds
  (azides, allenes, cumulenes); RDKit's `getStereoInfo` drops them.
- `iupac_name_stereo` takes its R/S from the accurate engine and refuses
  names with an unresolved centre.

Not covered here: enhanced stereo (CXSMILES `o`/`&` groups), atropisomers,
and RDKit's non-legacy stereo perception.
