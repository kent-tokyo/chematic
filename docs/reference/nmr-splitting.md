# First-order 1H splitting

`predict_h1_splitting` (Rust, Python and WASM) adds a multiplicity and coupling
information to each signal of `predict_nmr_shifts(mol, "1H")`. The method is
`rule-based-first-order-2`: it applies the n+1 rule to the molecular graph and
gives typical J ranges. Nothing is fitted, and no J value is predicted.

## What a signal carries

| Field | Meaning |
|---|---|
| `multiplicity` | `s d t q quint sext sept`, a combination such as `dt`, or `m` |
| `couplings` | partner carbons, partner hydrogens, kind, `j_min`, `j_max` (Hz) |
| `diastereotopic` | the two hydrogens of the CH2 group are not equivalent |
| `exchangeable_neighbor` | an OH, NH or SH sits next to the carbon; it is not counted |

## J ranges (Hz)

These are rounded textbook ranges, not measurements of the molecule at hand.

| Kind | Path | Range |
|---|---|---:|
| `vicinal` | sp3-sp3, chain | 6-8 |
| `vicinal_ring` | sp3-sp3, ring | 2-13 |
| `vicinal_sp2` | sp3-sp2 | 4-8 |
| `aldehyde_sp3` | CHO to sp3 | 1-3 |
| `aldehyde_sp2` | CHO to sp2 | 6-9 |
| `alkene_cis` / `alkene_trans` / `alkene_unspecified` | across C=C | 6-12 / 12-18 / 6-18 |
| `geminal` | terminal =CH2 | 0-3 |
| `diene` | sp2-sp2 single bond | 9-13 |
| `ortho` / `ortho_hetero` / `meta` | six-membered aromatic ring | 6-9 / 4-6 / 1-3 |
| `aromatic_five` | five-membered aromatic ring | 1.5-5.5 |

Para and longer-range couplings are not reported.

## When the answer is `m`

- the CH2 group, or a partner, is diastereotopic;
- an sp3 ring carbon couples to two or more ring neighbours;
- a partner's estimated shift is within 0.1 ppm (second-order territory);
- more than three kinds of coupling, or more than six partners of one kind.

`meta` couplings are listed but do not change the pattern, because measured
spectra mostly do not resolve them; a hydrogen whose only partner is one `meta`
hydrogen is the exception and is reported as `d`, as such signals mostly are. A
symmetric para-disubstituted ring, which is an AA'BB' system, is reported as `d`
by convention.

## Agreement with reported spectra

`scripts/validation/check_h1_splitting.py` compares the patterns with NMRexp
1H entries (CC BY 4.0). On 12,079 molecules where the signal count and the
hydrogen counts match (77,509 signals), 12,562 signals were predicted `m`. Of
the others, 8,079 were reported as `m`; of the remaining 56,868, the pattern
agreed for 80.9%.

| Predicted | Signals | Agreement |
|---|---:|---:|
| `s` | 22,215 | 91% |
| `d` | 23,619 | 73% |
| `t` | 7,496 | 78% |
| `q` | 1,868 | 93% |
| `dd` | 815 | 56% |

Most disagreements are aromatic hydrogens where a small coupling was resolved
(`d` reported as `dd`) or not. The full record is in
`validation/results/nmr_splitting-nmrexp-2.json`. Atom assignment is not part of
NMRexp, so signals are matched by shift order; this measures patterns on
matching molecules, not a blind benchmark, and the rules were adjusted while
looking at data from the same set. Better shifts also let more molecules match
than under the earlier model (10,587 molecules, 78.2%), so the two figures are
not on the same molecules.
