# Compact ensemble UFF parameter validation

The compact ensemble previously accepted a molecule after MMFF94 setup failed
without checking whether UFF could type every atom. For `C[Xe]`, an exposed
one-conformer macOS development test returned a converged UFF energy near
zero even though the Xe interactions had been omitted. The checked candidate
returns an error when neither MMFF94 nor UFF has complete atom parameters.

The [eight-case comparison](../2026-12-06-compact-uff-parameters/results.json)
uses a local macOS arm64 CPython 3.12.13 debug wheel and RDKit 2026.09.3.
For boric acid, dimethyl selenide, dimethylmercury and trimethylbismuth, both
implementations report complete UFF parameters. The candidate produces one
UFF-minimized conformer and RDKit recalculates its UFF energy at the same
coordinates within `1.1e-14` kcal/mol. For `C[Xe]`, `[Xe]`, `[Co]` and
`[Rn]`, both report incomplete UFF parameters and the candidate returns an
error. The harness checks indexed atomic numbers, formal charges and bond
orders; it does not assess other atom metadata, stereochemistry, geometry
quality or general UFF coverage.

The [comparison script](../2026-12-06-compact-uff-parameters/compare.py)
checks the loaded native extension against the supplied wheel and records its
hash, input cases, settings and per-case results. For example, with the local
wheel extracted into a Python path alongside the pinned RDKit environment:

```sh
python benchmarks/2026-12-06-compact-uff-parameters/compare.py \
  /path/to/chematic-candidate.whl /tmp/compact-uff-result.json
```

The wheel is an unpublished debug artifact. The four supported cases and
four unsupported cases are hand-selected development examples, not independent
or representative chemical data. WASM was checked separately using its Node.js
binding for boric acid, dimethyl selenide and `C[Xe]`.

The empty-ensemble change was additionally checked using a local CPython
3.12 arm64 debug wheel (SHA-256
`aba7931a0a7835b8f123ebad16874e1f8ceac3e03f13b8e430af8a8ed5dd3f26`)
and a Web-target WASM debug build (SHA-256
`99ffb617c6e3562966346db7213d09d8c6f1770a18a6aa5cacfe77e729e5b1dc`).
The Python compact-ensemble tests passed, and the Web-target binding executed
under Node.js rejected incomplete UFF and reported `NOT_EVALUATED` for an
empty iron-complex ensemble. This is not a browser or released-artifact test.
The new value replaces `MMFF94` for empty results, so callers that enumerate
the possible strings must accept it.

The same wheel's UFF availability check was also compared to RDKit on the
exposed [10,000-SMILES corpus](../../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi).
Of 9,998 inputs with matching indexed atomic numbers, formal charges and
connectivity, availability agreed in all 9,998. The candidate's MMFF atom
typing failed on 197 of these: UFF was available on 85 and unavailable on
112. Two inputs were excluded: one has isotope labels, and one has different
indexed atoms or formal charges. Bond orders and complete graph identity
were not independently checked in this screen, and MMFF type availability
alone does not prove complete MMFF force-field construction. The corpus was
already exposed during development. [Script](../2026-12-06-compact-uff-parameters/availability.py)
and [per-exclusion results](../2026-12-06-compact-uff-parameters/availability.json).

The atom-charge mismatch is the perchloric-acid component at corpus index
5867: RDKit's parser normalizes its charge and bond representation, whereas
the chematic core retains the original input. As a separate, weaker check,
both tools produced the same RDKit-style canonical SMILES and both reported
UFF parameters available. It remains excluded from the indexed comparison;
canonical equality is not proof of indexed graph identity.

The compact API itself was then exercised on 20 previously exposed corpus
inputs with unavailable MMFF atom types and at most 60 explicit-hydrogen
atoms. The [selection and measurement script](../2026-12-06-compact-uff-parameters/corpus_smoke.py)
chooses ten evenly spaced cases from each UFF availability group and records
all outcomes. With seed 42, one candidate and 20 minimization iterations,
nine UFF-supported cases returned a UFF conformer, nine unsupported cases
returned the missing-parameter error, and two did not embed and returned
`NOT_EVALUATED`. RDKit recalculation of the nine returned conformers' UFF
energies differed by at most `7.82e-14` kcal/mol. The screen checks indexed
atomic numbers, formal charges and connectivity, not bond order or all atom
metadata. It does not establish geometry quality or general coverage.
[Per-case results](../2026-12-06-compact-uff-parameters/corpus-smoke.json).

The now-exposed recent-PDB set has 300 inputs. On the same local wheel,
indexed atomic numbers, formal charges and connectivity matched RDKit and
UFF availability agreed for all 300. MMFF atom typing was available for 298.
Of the other two, boron-containing `9UEH_A1EO1` had complete UFF types and
returned a UFF conformer; aromatic-selenium `9U45_A1EN2` lacked UFF types in
both tools and was rejected after embedding. Thus the earlier compact API's
automatic fallback for this selenium input could construct an incomplete
UFF field. The earlier aggregate compared only the 298 ligands scored in
every arm, excluding these two; this check does not change those reported
counts. [Script](../2026-12-06-compact-uff-parameters/pdb_probe.py) and
[per-case output](../2026-12-06-compact-uff-parameters/pdb-probe.json.gz)
record seed 42, one candidate and a 20-iteration minimization limit. This
screen checks neither bond-order equivalence nor experimental pose quality.
