# Tautomer canonicalization time, 2027-01-01

Published 1.4.2 wheel, Linux x86-64 cloud container, one thread, the first
1,000 rows of `scripts/fixtures/chembl_accuracy_corpus_4999.smi`.

| Call | mean | median | 99th percentile | slowest 10 molecules, share of total |
| --- | ---: | ---: | ---: | ---: |
| `canonical_tautomer` | 7.81 ms | 0.30 ms | 224 ms | 30 % |
| `native_canonical_tautomer` | 0.18 ms | 0.04 ms | 2.63 ms | 17 % |

The mean is set by a few slow molecules, so an optimization should start with
the 99th percentile. This is one run on one host, not a release claim.

## Same molecules with RDKit

RDKit 2026.9.3 `TautomerEnumerator().Canonicalize` on the same 1,000
molecules, same machine:

| per molecule | RDKit | chematic 1.4.2 |
|---|---|---|
| mean | 36.21 ms | 7.13 ms |
| median | 0.93 ms | 0.28 ms |
| p99 | 1034 ms | 208 ms |
| total | 36.2 s | 7.1 s |

The outputs were not compared here. A profile of one slow molecule (a
macrocyclic peptide) spends most of its time in the canonical ranker of
`chematic-perception`. That ranker also fixes the canonical output, so it was
not changed.
