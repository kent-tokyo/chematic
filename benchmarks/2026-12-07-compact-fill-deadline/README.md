# Compact fill: warmed one-second PDB comparison

This is an exploratory **wall-clock deadline** comparison using the same exposed datasets, source-built candidate and published RDKit wheel as [the unlimited run](../2026-12-07-compact-fill-geometry/README.md). The 19 scaffold-screened ligands and ten declared E/Z ligands have already been inspected; the one-second deadline and 0.5 Å fill threshold were chosen with prior results visible. This is not an unused holdout or a general superiority test.

For every molecule, seed (42 and 43) and arm, a fresh subprocess imports both libraries and warms RDKit, compact and compact-fill on ethanol, then signals readiness. The parent starts a one-second deadline before sending the request. Parsing SMILES, requesting 50 ETKDGv3 candidates, up to 500 MMFF94 iterations, post-minimization selection and serializing at most ten full-coordinate conformers are inside the deadline. Process startup, imports, warmup and parent-side scoring are outside it. A timed-out worker is killed and contributes no partial result. One worker runs at a time with one thread; arm order rotates per molecule/seed. This is elapsed time, not a CPU-time quota or a deadline for downstream conformer use.

| Dataset and seed | RDKit: returns / ≤1 Å | Primary: returns / ≤1 Å | Fill: returns / ≤1 Å |
| --- | ---: | ---: | ---: |
| Scaffold 19, 42 | 14 / 12 | 16 / 13 | 16 / 13 |
| Scaffold 19, 43 | 14 / 10 | 16 / 12 | 16 / 13 |
| E/Z 10, 42 | 7 / 5 | 10 / 5 | 10 / 7 |
| E/Z 10, 43 | 7 / 6 | 10 / 6 | 10 / 7 |

The denominator is all input molecules in the indicated group, including timeouts. No startup errors, force-field errors, or empty outputs occurred. Every completed output matched its corresponding unlimited-run conformers, coordinates, energies, status and order exactly. This paired check includes both primary and fill, but no general identity across environments or seeds is implied.

| Dataset and seed | All-input p95: RDKit / primary / fill |
| --- | ---: |
| Scaffold 19, 42 | ≥1.000 / ≥1.000 / ≥1.000 s |
| Scaffold 19, 43 | ≥1.000 / ≥1.000 / ≥1.000 s |
| E/Z 10, 42 | ≥1.000 / 0.939 / 0.940 s |
| E/Z 10, 43 | ≥1.000 / 0.957 / 0.959 s |

Nearest-rank p95 is right-censored at the deadline when too many runs time out; it is not the p95 of only successful runs. Successful-run-only medians and p95 values are separately labeled in the JSON summaries. Each arm was measured once per molecule and seed on an uncontrolled macOS arm64 machine. Times close to the deadline may change with scheduling or load; p95 on 10 or 19 samples is sensitive to individual cases. The arms expose somewhat different library boundaries, and extra downstream processing is excluded.

The parent-side RDKit-based screen found no declared-stereo contradictions, unevaluable declared stereo or flagged remote heavy-atom contacts among the returned conformers. It checks only the bounded conditions described in the unlimited-run report; it does not certify unspecified stereo, hydrogen contacts, full geometry or physical validity. Conformers from the same molecule and the two seeds are correlated. The within-1 Å result is a reference-based retrieval measure, not proof that the method can identify a crystal-like conformer on its own.

`scaffold19.jsonl.gz` and `ez10.jsonl.gz` retain every arm outcome, wall time and every returned coordinate and screen. Their SHA-256 values are `847dd41bee17dc7032f04f793a0700726344081a2cf732f209f2a240be4e097a` and `4622cd6455b04c0335634645a96b5fcc44bdb122e79ea5c351694d4c7414d688`. Input, script, verifier and loaded native-extension hashes are embedded in the metadata. The candidate wheel is the release-profile source build from #1687, and the RDKit wheel is the published 2026.09.3 wheel; exact wheel hashes and input provenance are recorded in the unlimited-run report.

The summary verifies source/binary provenance, every input/seed and arm, no partial output on failure, exact equality with the unlimited-run outputs, and recomputes each returned RMSD and stereo/contact screen. It reports all-input p95 as censored when needed. Three focused protocol tests cover complete frames, partial-frame timeout, EOF and a timed-out worker; additional negative checks reject missing rows, partial timeout output and changed coordinates.

```sh
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/validation/compact_fill_deadline_probe.py \
  benchmarks/2026-12-07-compact-fill-geometry/inputs/scaffold19.sdf.gz \
  --output /tmp/scaffold19-deadline.jsonl --deadline 1
python scripts/validation/summarize_compact_fill_deadline.py \
  benchmarks/2026-12-07-compact-fill-geometry/inputs/scaffold19.sdf.gz \
  /tmp/scaffold19-deadline.jsonl \
  benchmarks/2026-12-07-compact-fill-geometry/scaffold19.jsonl.gz
```

Use the corresponding `ez10` input and unlimited output for the second dataset. Install the source-built candidate wheel and RDKit 2026.09.3 first.
