# Morgan fingerprint density for a ferrocene derivative

The RDKit descriptor list previously returned NaN for `FpDensityMorgan1`, `FpDensityMorgan2` and `FpDensityMorgan3` on `CN(C)C[C-]12C3=C4C5=C1[Fe++]23456789[C-]%10C6=C7C8=C9%10`. The list passed an already-prepared graph to the Morgan fingerprint path, which then applied its coordination guard again. The descriptor calculation now gives Morgan the original graph for its own preparation. It also accepts an already-sanitized carbon-to-iron dative bond when no additional organometallic rewrite is pending. The existing refusal remains for unhandled metal-first and partially sanitized graphs.

RDKit 2026.09.3 returns 16, 25 and 28 unique sparse Morgan identifiers for radii 1, 2 and 3 respectively, with 15 heavy atoms. The Rust test checks every identifier and count for both the input and RDKit canonical SMILES. The Python and Rust descriptor tests check all three density values. These are specific to this structure and do not establish general organometallic parity.

## Differential validation

On macOS 27.0.1 arm64 with CPython 3.12.13, a source-built wheel containing this change was compared with the published RDKit 2026.9.3 wheel using `scripts/validation/rdkit_descriptor_list_differential.py`. The corpus is `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`, SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`. Both raw and RDKit-canonicalized inputs produced 10,000 parsed rows, with zero differing rows across 217 descriptors. The script uses relative or absolute tolerance 1e-6 and considers paired NaNs equal. This is evidence for the fixed corpus, not arbitrary molecular graphs.

The local source wheel SHA-256 was `c24bd689521126f2644543f688cb370f562d903668597bfd609a945f3bb1b9ce`. It reports version 1.2.13 but is not the published 1.2.13 wheel. The published RDKit wheel SHA-256 was `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

```sh
python scripts/validation/rdkit_descriptor_list_differential.py --input raw
python scripts/validation/rdkit_descriptor_list_differential.py --input rdkit
```
