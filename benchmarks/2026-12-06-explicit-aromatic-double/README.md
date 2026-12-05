# Explicit double bonds in aromatic carbon rings

A neutral aromatic carbon adjacent to an explicit double bond was treated as
having an exocyclic substituent during Kekulization, even when that bond was
part of a simple carbon ring. Consequently the remaining aromatic bond became
single and its newly inferred hydrogen changed the represented graph. For
example, standard InChI for `c1=cc=cc=c1` was `C6H6` instead of RDKit's `C6`.
The core matcher now keeps such atoms as double-bond candidates when the bond
is on a non-fused, neutral, carbon-only aromatic cycle and both endpoints have
only two graph bonds and no bracket hydrogen. It leaves exocyclic,
linked, fused and heteroatom cycles on the existing path. This is a core graph
change, not just an InChI writer change; it does not claim correct handling of
all mixed aromatic bond patterns.

## Differential comparison

All three engines ran on macOS arm64: local debug builds of the source baseline
and candidate through CPython 3.13, and RDKit 2026.09.3 through CPython 3.12.
Both chematic builds include native InChI and use the same toolchain and
source dependencies; neither is a released wheel. The scripts record loaded
library, source-file, input and script SHA-256 hashes. Timing was not measured.

| Input | Rows | RDKit InChIs | Baseline exact | Candidate exact | Matching rows regressed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Generated carbon ring spellings | 4,096 | 2,368 | 1,788 | 2,368 | 0 |
| Substituted and charged ring spellings | 7,290 | 2,661 | 2,301 | 2,545 | 0 |
| Stress corpus | 4,072 | 3,859 | 3,846 | 3,851 | 0 |
| Browser corpus | 10,000 | 9,999 | 9,999 | 9,999 | 0 |

The generated set exhaustively uses no bond symbol, `=`, `-` and `:` at each
of the six ring edges. Its 4,096 strings are variants, not 4,096 independent
molecules. The additional 7,290 spellings use ten substitutions or atom
variants and three bond-symbol choices at each edge; these also are not
independent compounds. An initial broader rule regressed 12 RDKit-matching
substituted or explicit-H spellings; the endpoint guard and tests address
those cases. On 672 other generated rows RDKit refused the input: baseline
produced an InChI and candidate now refuses it. Those are not included as
accuracy matches. The five changed stress rows are indices 142, 1642, 1646,
1890 and 2699; all changed from a different InChI to the RDKit output. All
other stress and browser results, including errors, were unchanged. The
corpora are exposed development data and do not establish general chemistry,
stereochemistry, other binding, 3D or performance parity.

The [run script](run.py) creates compressed per-engine records, preserving
input identities, all outputs, errors and provenance. The
[comparison script](compare.py) verifies matching input/script hashes and
row order and stores every changed output. The checked-in `*-rdkit`,
`*-baseline`, `*-candidate` and `*-compare` gzip files are the actual runs.
Supply the appropriate Python environment and build before each run:

```sh
python benchmarks/2026-12-06-explicit-aromatic-double/run.py --engine rdkit --kind stress --output /tmp/ref.json.gz
python benchmarks/2026-12-06-explicit-aromatic-double/run.py --engine chematic --kind stress --core-source /path/to/baseline/kekulization.rs --output /tmp/base.json.gz
python benchmarks/2026-12-06-explicit-aromatic-double/run.py --engine chematic --kind stress --core-source crates/chematic-core/src/kekulization.rs --output /tmp/candidate.json.gz
python benchmarks/2026-12-06-explicit-aromatic-double/compare.py /tmp/ref.json.gz /tmp/base.json.gz /tmp/candidate.json.gz /tmp/compare.json.gz
```

Repeat with `--kind browser`, `--kind generated` and `--kind substituted`. The reference script pins
the macOS arm64 RDKit GraphMol library; use the recorded source hash and loaded
extension hash to identify each source build. Core, native InChI, SMILES and
chemistry tests cover existing behavior; regression cases include a fused
heterocycle, exocyclic linkage, normal benzene and pyridine. A published wheel
or Linux result is not reported here.
