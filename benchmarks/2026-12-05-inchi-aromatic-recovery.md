# Guarded aromatic recovery for standard InChI

> This record describes the original #1568 scope. A later change copies safe Kekulé bond orders onto the source graph to retain supported stereochemistry; see [aromatic stereo recovery](2026-12-05-inchi-aromatic-stereo.md).

Some graphs cannot be Kekulized by chematic's core matcher even though its RDKit-compatible sanitized model can represent them. Previously standard InChI generation returned `KekulizationFailed` for these graphs. After that specific failure, the native InChI path now attempts the sanitized model only if it preserves the graph's atom and bond counts, indexed elements, charges, isotopes, explicit and implicit H counts, connectivity, and non-aromatic bond orders. It rejects explicit graph H, wildcard atoms, directional and unspecified bond stereo, atom chirality, allene stereo, atropisomers and stereo groups. The caller's graph is not modified. Aromatic bonds alone may change between aromatic, single and double; failure to prepare or validate the model retains the original error. This is not a general fallback for every unsupported structure, and does not change the pure Rust InChI generator.

Two targeted source tests recover exact RDKit 2026.09.3 InChIs for `CC[C]C(C)c1cbcc[se]1O` and `Cc1c[c]([Pt])c(Oc2ccc(O)cc2CC(=O)O)s(Cl)c1`, and assert source atom and bond data stay unchanged. Four other former failures remain errors because they contain stereo or the model changes a hydrogen count or non-aromatic bond. Unit tests also check the guard against removed bonds, changed charge or H, explicit H, and stereo metadata. These checks are not proof that every chemically significant feature of every unusual graph is represented by the compared fields.

## Same-source wheel comparison

On macOS arm64 / CPython 3.12.13, local release wheels were compared against RDKit 2026.09.3 on the same corpus rows. Baseline is #1567 commit `bb9df1ff6`, candidate is that source plus this patch. Both used `CARGO_PROFILE_RELEASE_LTO=false`. Baseline wheel SHA-256 `a577d7ff403dfce4ba0ead764bfc558202ae69cc16e79d79330db4984368322f`; candidate `d51786927f6acf885b21c5dfc7a3ce0add8ed4c52ee87b968386b59f3ad087a8`; RDKit wheel `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

| Corpus | Inputs | RDKit InChI outputs | Exact baseline → candidate | chematic refusals on RDKit outputs baseline → candidate |
| --- | ---: | ---: | ---: | ---: |
| Local stress corpus | 4,072 | 3,859 | 3,840 → 3,842 | 6 → 4 |
| Checked-in browser corpus | 10,000 | 9,999 | 9,999 → 9,999 | 0 → 0 |

Exactly two stress-corpus results changed: rows 1284 and 1686, the two molecules above. Both changed from Kekulization errors to the exact RDKit InChI. The other outputs and errors were identical, including all 10,000 browser-corpus results. The stress corpus is local, not included (SHA-256 `879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277`). The [checked-in corpus](../validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi) has SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`.

Use separately extracted source wheels and run `python scripts/validation/rdkit_inchi_boron_differential.py CORPUS OUTPUT.json` in each environment; compare `actual` and `error` by index and verify the RDKit values agree. This script is supplied by the parent PR. The native InChI suite and focused recovery tests passed. Results are limited to these corpora and do not validate all aromatic, metal, radical or stereo chemistry.
