# Checked MMFF94 selection from ETKDGv4 seeds

The experimental checked seed API generates one all-in-one ETKDGv4 result per
explicit seed, runs the existing checked MMFF94 optimizer on successful
embeddings, and returns each seed's outcome in input order. The best index is
the first lowest finite-energy candidate that converged and passed the
declared-stereo check. Exhausted, stereo-rejected, unfinished, retained-original
and MMFF-unavailable cases are visible but cannot be selected. Duplicate seeds
are retained. Unsupported enhanced, allene and non-tetrahedral atom stereo
raise an error. No RMS pruning is performed. A checked MMFF minimum is not a
guarantee of experimental-pose accuracy.

## Small paired comparison

On macOS 27.0.1 arm64, a local CPython 3.13.6 debug source build was compared
with the pinned RDKit 2026.09.3 CPython 3.12 wheel. Sixteen molecules were
selected using `random.Random(211)` from the earlier 492-case v3-success-gated
manifest, excluding 13 cases from the preceding seed experiments. This is a
development sample, **not a held-out chemistry benchmark**. Each tool used
independent seeds 42–45, up to five embedding attempts per seed, MMFF94 and up
to 500 minimizer iterations. The chematic path used the compatible gradient,
separate distance rounding and no repair iterations. The RDKit selection used
the same declared-stereo check, convergence status and 0.01 maximum gradient
component gate when choosing its best candidate. No runtime was measured.

| Measurement | Result |
| --- | ---: |
| Molecules with an eligible candidate in both | 15 / 16 |
| Neither has an eligible candidate | 1 / 16 |
| chematic best lower / within 0.01 / higher kcal/mol | 1 / 14 / 0 |
| chematic outcomes: converged / unfinished / embedding exhausted | 53 / 1 / 10 |
| RDKit outcomes: converged / embedding exhausted | 54 / 10 |
| Candidate energies independently checked by RDKit | 54 |
| Largest absolute energy difference at identical coordinates | 1.14e-13 kcal/mol |
| Candidate ranking or graph-check errors | 0 |
| Specified stereo mismatches on candidate geometries | 0 |

The one molecule without an eligible candidate exhausted all four embedding
attempt budgets in both tools. The sample specifies **three E/Z bonds and no
tetrahedral centers**; the stereo result must not be generalized to other
classes. Input atom order, atomic number and charge and raw bond table were
checked against the candidate V3000 readback, then the sanitized atom numbers,
charges, isotopes and indexed bond orders were compared to RDKit's input
molecule. The sample contains no isotope-labelled atoms, so it does not test
isotope preservation. Energies were independently recalculated at all 54
candidate coordinates with RDKit MMFF94. The outcomes compare this fixed
sample and budget only: they do not establish general superiority, conformer
coverage, speed, experimental accuracy, Linux behavior or published-wheel
performance.

The original checked optimizer now reports the input index for each retained
conformer. Tests cover rejected entries both before and after its 16-item
processing boundary, as well as the MMFF-unavailable fallback. Rust, Python,
Node and headless Chrome tests check seed order, ties, failure outcomes and
best-index eligibility.

## Reproduction and provenance

Build the source Python extension, then run in a CPython environment with it:

```sh
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-etkdg-v4-seeds-mmff/candidate.py /tmp/candidate.json
```

In a macOS arm64 CPython environment containing the pinned RDKit wheel:

```sh
python benchmarks/2026-12-06-etkdg-v4-seeds-mmff/compare.py /tmp/candidate.json /tmp/comparison.json
```

The reference script verifies five RDKit library hashes. Per-seed candidate
coordinates, input tables and V3000 blocks are in [candidate.json.gz](candidate.json.gz);
the independent checks, energies and per-seed outcomes are in
[comparison.json.gz](comparison.json.gz). Candidate rows were identical across
two local source builds; the reference checks agreed across two separate wheel
extractions. Hashes include:

- RDKit wheel SHA-256: `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`
- Local candidate extension SHA-256: `7b325e82bde995dc9bf8868673860a950a9b437891c2fe0ffb774e761200f6d0`
- Candidate JSON / gzip SHA-256: `ca2092747402788822b0ceafcbfa1a58acbd5b0adc803ae48c03c1bcdd7f5118` / `03e13098ee31fcfa5a77a00086eae28cfd5efaa63433331742823b41ca58ed54`
- Comparison JSON / gzip SHA-256: `3ff7767b39067cab70770ad1af44589d0a1db7dd950810dff9e376910deb4719` / `464aac631279b7f443ee8aed1a4323ac930216bd489868164b8c2b90593311cd`

For the browser smoke test, build the WASM crate with wasm-pack `--target web`,
copy `browser-test.html` into the output and serve it from localhost.
