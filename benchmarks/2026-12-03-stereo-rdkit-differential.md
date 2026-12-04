# Stereochemistry differential against RDKit 2026.09.3 (2026-12-03)

Script: [`scripts/validation/rdkit_stereo_differential.py`](../scripts/validation/rdkit_stereo_differential.py).
Records: [published 1.2.12](../validation/results/stereo-rdkit-differential-v1.2.12-2026-12-03.json)
and [this change](../validation/results/stereo-rdkit-differential-2026-12-03.json)
(development wheels: the CIP and count fixes of #1468 on main `65755ff8`, enhanced stereo on main `bd7fd9a4`, and the dative-bond, `As=N` and isotope Rule 2 CIP fixes on main `e677c1d8`). Host: Linux x86-64, CPython 3.13,
RDKit 2026.09.3 from PyPI.

Each molecule is read by `Chem.MolFromSmiles` and by
`chematic.from_smiles(s).rdkit_parsed()`. Corpora:

| Corpus | Rows | Source |
|---|---:|---|
| rdkit-js-10k | 10,000 | `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` |
| stress-v1 | 4,072 | `validation/cosmolkit_comparison/corpora/stress-v1.smi` |
| stereoisomers-v1 | 10,349 | up to three fully specified stereoisomers per molecule of the two corpora above, drawn by RDKit `EnumerateStereoisomers(maxIsomers=3, rand=Random(line))` |
| enhanced-v1 | 8,670 | each stereoisomer with a chiral centre, as CXSMILES with random `a:`/`o<n>:`/`&<n>:` groups (`Random(line)`); read by `chematic.from_cxsmiles` |

## Molecules that differ from RDKit

`compared` counts molecules where the lane applies (for CIP: at least one
side reports a label).

| Lane | Corpus | Compared | 1.2.12 | This change |
|---|---|---:|---:|---:|
| CIP labels, default `cip_stereo()` vs `rdCIPLabeler` | rdkit-js-10k | 1,687 | 112 | **0** |
| | stress-v1 | 1,100 | 126 | **5** |
| | stereoisomers-v1 | 10,275 | 1,543 | **14** |
| `GetStereoisomerCount` | rdkit-js-10k | 10,000 | 50 | **0** |
| | stress-v1 | 4,058 | 43 | **1** |
| | stereoisomers-v1 | 10,349 | 69 | **0** |
| `FindMolChiralCenters` | all three | 24,407 | 1 | 1 |
| canonical isomeric SMILES | all three | 13,112 | 1 | 1 |
| `EnumerateStereoisomers` | all three | 24,218 | 26 | 26 |
| enhanced stereo: `rdkit_cx_smiles` vs `MolToCXSmiles` | enhanced-v1 | 8,670 | 8,670 | **0** |
| enhanced stereo: `GetStereoisomerCount` | enhanced-v1 | 8,670 | 7,284 | **0** |
| enhanced stereo: `EnumerateStereoisomers` | enhanced-v1 | 8,670 | 7,263 | **5** |

### What remains

- **CIP, 14 + 5 molecules.** All are deliberate abstentions: a wildcard
  `*` next to (or reversing) the centre (`cip_stereo_unresolved()` reports
  `oracle_unstable`). Fixed since 1.2.12:
  - Dative bonds (127 differences): a dative bond no longer closes a ring
    for the small-ring E/Z rule, and a tagged carbon with four heavy
    neighbours (one dative) and a hydrogen takes the heavy neighbours as its
    ligands, as RDKit's labeler does.
  - 2 E/Z bonds on `As=N`: the bond starts at an R/S arsenic, and the
    accurate Python/WASM output dropped its E/Z entry.
  - 3 centres next to a `[3cH]`: RDKit's Rule 2 gives a bond-order
    duplicate the same mass as a natural atom but less than any labelled
    isotope, so a light label (C-2, C-3, C-11, C-12) beside a duplicate
    wins although it is lighter than natural carbon. chematic now replays
    RDKit's shallow child order (its edge order and Kekulé structure) for
    isotope-labelled molecules. Check: 6,399 random isotope-labelled
    variants of the rdkit-js and stress molecules (C/N/O, mass numbers 2 to
    18) all label as RDKit 2026.09.3.
- **Isomer enumeration, 26.** 20 are RDKit spelling: its enumerator emits
  a SMILES that RDKit itself canonicalizes differently after a reparse; the
  reparsed strings equal chematic's. The others are radicals or atom-mapped
  ring stereo, `[H]/N=C(/N)N` (RDKit keeps the explicit `[H]`), and one
  `[N+2]` tetrazole chematic's RDKit reader refuses to kekulize.
- **Enhanced stereo, 5.** All RDKit spelling, as above.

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

- CXSMILES enhanced stereo groups (`a:`, `o<n>:`, `&<n>:`) are read;
  1.2.12 dropped them silently. `rdkit_cx_smiles` writes them in RDKit's
  canonical form (`canonicalizeEnhancedStereo` plus the stereo-group rank
  tie-break), and `rdkit_stereoisomer_count` / `rdkit_stereoisomer_smiles`
  flip OR/AND groups as RDKit's `_StereoGroupFlipper` does. Groups with
  bond members are refused rather than dropped.

Not covered here: atropisomers and RDKit's non-legacy stereo perception.
