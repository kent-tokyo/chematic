# Follow-up on explicit aromatic double bonds

This follow-up checks the core Kekulization change in PR #1608 across additional
synthetic inputs and measures its effect on seeded 3D embedding. The source
baseline is `3e3095a3f5e1dac80a232dc0483c1ea7e3de9cfc`; the candidate is
`1939ca322e3dd63632197dbecc60648dbfaddb38`. Both chematic arms use local
macOS arm64 debug extensions with native InChI under CPython 3.13.6, not
published wheels. The baseline extension SHA-256 is
`913bc60a3850b0944f4ea081b8b34c00b5d0ae5a020aeddce63cdc06c53130ff`;
the candidate extension SHA-256 is
`35d79c291a15ee107175e009b23764b1ae953323194f5c4f02965d2973bbc54c`.
The reference InChIs use RDKit 2026.09.3 under CPython 3.12.13, GraphMol
library SHA-256 `02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce`.
These environments are not used to compare speed.

## Additional generated InChI inputs

| Generated input | Rows | RDKit InChIs | Baseline exact | Candidate exact | Former matches regressed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ring sizes 3–10, selected bond patterns and atom variants | 16,659 | 6,855 | 5,035 | 6,483 | 0 |
| Fixed-seed mixed ring atoms and bond patterns | 15,000 | 2,486 | 1,952 | 2,042 | 0 |

`multiring-probe.py` enumerates bond choices for small rings and samples 300
patterns for larger rings using Python seed 1939; nine variants modify the
first ring atom. `random-probe.py` uses seed 1939001 to vary every ring atom
and bond, including heteroatoms, charged and isotopic atoms, hydrogen and
substituents. These are generated spellings, not independent molecules or an
unbiased chemistry sample. Refused RDKit inputs are not counted as matches.
A graph's InChI agreement does not establish its physical validity.

The compressed per-engine rows and pairwise comparison output preserve every
input string and output; `compare-inchi.py` checks identities and counts.
Run each probe separately under the pinned RDKit and each chematic environment:

```sh
python benchmarks/2026-12-06-aromatic-double-3d/multiring-probe.py rdkit
python benchmarks/2026-12-06-aromatic-double-3d/multiring-probe.py baseline
python benchmarks/2026-12-06-aromatic-double-3d/multiring-probe.py candidate
python benchmarks/2026-12-06-aromatic-double-3d/compare-inchi.py /private/tmp/chematic-aromatic-multiring-rdkit.json /private/tmp/chematic-aromatic-multiring-baseline.json /private/tmp/chematic-aromatic-multiring-candidate.json /private/tmp/multiring-comparison.json
```

Repeat with `random-probe.py` and `random` filenames. Names `baseline` and
`candidate` select output files only; the caller must select the corresponding
extension through its Python environment. The generated result arrays do not
embed runtime metadata; binary hashes and platform above were recorded from
the environments used for the actual runs.

## Seeded 3D embeddings

On the pinned browser corpus, independently sample 500 SMILES with seed 7 and
another 500 with seed 19 after excluding the first sample's SMILES. This is an
exposed development corpus. Each source build parses the same 1,000 inputs,
adds hydrogens, and calls `rdkit_embed(random_seed=42)` with one Rayon thread.
The comparison verifies the exact input order, full atom and bond tables,
coordinate dimensions, finite values and per-case outcomes.

Both builds produced coordinates for 995/1,000 inputs and the same embedding
error for the remaining 5. On all 995 paired successes the indexed atom and
bond tables were equal and every coordinate compared numerically equal. This
is a paired regression check, not a comparison with RDKit, an RMSD or a
physical-geometry assessment; it does not establish identical behavior on
other molecules or platforms. Negative and positive zero compare equal.

The [baseline](3d-baseline.json.gz), [candidate](3d-candidate.json.gz) and
[comparison](3d-comparison.json.gz) preserve the per-case output, coordinates,
errors, input identity and raw JSON SHA-256. To reproduce, from the repository
root run the original probe in each appropriate Python environment:

```sh
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-aromatic-double-3d/probe.py baseline
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-aromatic-double-3d/probe.py candidate
python benchmarks/2026-12-06-aromatic-double-3d/compare.py /private/tmp/chematic-aromatic-3d-baseline.json /private/tmp/chematic-aromatic-3d-candidate.json /private/tmp/chematic-aromatic-3d-comparison.json
```

The original probe does not embed platform or binary hashes in its outputs;
the hashes above were recorded separately from the libraries used in the two
runs. Both complete outputs were independently checked against the corpus and
sample schedule by the comparator. No Linux, released-wheel or runtime result
is claimed.
