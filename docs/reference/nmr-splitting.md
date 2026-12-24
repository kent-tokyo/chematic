# First-order 1H splitting

`predict_h1_splitting` (Rust, Python and WASM) adds a multiplicity and coupling
information to each signal of `predict_nmr_shifts(mol, "1H")`. The method is
`rule-based-first-order-1`: it applies the n+1 rule to the molecular graph and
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
spectra mostly do not resolve them. A symmetric para-disubstituted ring, which
is an AA'BB' system, is reported as `d` by convention.

## Agreement with reported spectra

`scripts/validation/check_h1_splitting.py` compares the patterns with NMRexp
1H entries (CC BY 4.0). On 10,587 molecules where the signal count and the
hydrogen counts match (66,492 signals), 10,930 signals were predicted `m`. Of
the others, 6,830 were reported as `m`; of the remaining 48,732, the pattern
agreed for 78.2%.

| Predicted | Signals | Agreement |
|---|---:|---:|
| `s` | 21,505 | 83% |
| `d` | 17,737 | 73% |
| `t` | 6,435 | 77% |
| `q` | 1,622 | 92% |
| `dd` | 697 | 54% |

Most disagreements are aromatic hydrogens where a small coupling was resolved
(`d` reported as `dd`) or not (`s` reported as `d`). The full record is in
`validation/results/nmr_splitting-nmrexp-1.json`. Atom assignment is not part of
NMRexp, so signals are matched by shift order; this measures patterns on
matching molecules, not a blind benchmark, and the rules were adjusted while
looking at these numbers.
