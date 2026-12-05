# Experimental ETKDGv4 Python and WASM bindings

Python `Mol.etkdg_v4_aio_embed` and WASM
`MolHandle.etkdg_v4_aio_embed_json` expose the experimental seeded
all-in-one v4 path. They accept one explicit-hydrogen fragment and return one
conformer. Coordinate maps, internal constraints, disconnected fragments and
ensembles are unsupported. The existing sequential `rdkit_embed(et_version=4)`
and `etdg_v4_sequential_json` APIs are unchanged. The default base gradient is
the compatible mode; the corrected mode is optional.

The source Python extension was built in the dev profile on macOS 27.0.1 arm64
with CPython 3.13.6. Python binding tests passed. The WASM nodejs build ran on
Node 24.5.0, and the web build ran in headless Google Chrome 158.0.8127.108.
Four explicit-hydrogen molecules (`CCCCO`, `CC#CC`, `C[C@H](F)Cl`,
`F/C=C/F`) returned repeatable, finite coordinates in both targets. For these
four, Python versus Node/WASM maximum component differences ranged from
3.2e-15 to 1.14e-9 Å. This is a small binding smoke test, not a platform-wide
parity measurement.

## 492-case comparison

This uses the same 492 saved drug-like SMILES as the earlier 1.2.13 macOS
ETKDGv3 evaluation: 500 rows selected with `random.Random(7)` from the pinned
10k corpus, excluding the eight cases rejected by its one-fragment/RDKit v3
gate. `verify-manifest.py` checks the selection and saved exclusion indices;
the earlier v3 gate was not rerun for this measurement. Its recorded evidence
file has SHA-256 `4f3ba2ddbda8530d6b5f4ab2f85758d5c2b74cd868283672a195f086a9086ef8`.

Both current arms use **ETKDGv4**, seed 42, small-ring and macrocycle torsions,
and a limit of **five attempts** on explicit-hydrogen molecules. The reference
is the published RDKit 2026.09.3 cp312 macOS arm64 wheel under CPython 3.12.13;
the candidate is the local source Python extension under CPython 3.13.6. This
is a correctness experiment, not a speed comparison. The candidate is not a
published wheel. Results must not be compared numerically to the earlier
206/492 ETKDGv3 wheel result as an improvement: the algorithms, attempt limit
and candidate build differ.

| Measurement | Result |
| --- | ---: |
| RDKit conformer success | 436 / 492 |
| chematic conformer success | 435 / 492 |
| Both succeed / both fail | 435 / 56 |
| RDKit only / chematic only | 1 / 0 |
| Joint successes with all raw coordinate components differing by < 0.01 Å | 278 / 435 |
| Fixed-identity rigidly aligned all-atom RMSD, median / p95 / max | 0.000061 / 0.38249 / 2.95340 Å |
| Specified tetrahedral centers checked, RDKit / chematic mismatches | 65, 0 / 0 |
| Specified E/Z double bonds checked, RDKit / chematic mismatches | 26, 0 / 0 |

The raw-coordinate result uses no alignment. Alignment uses RDKit with the
identity atom map, including explicit hydrogens; symmetry permutations are
not considered. Atom numbers and indexed bond endpoints agree on all 435
joint successes, but bond order, charge and isotope equivalence were not
independently audited. Stereo is reassigned from each tool's 3D output by
RDKit and checked only at positions specified by the input; missing labels
count as mismatches. The single RDKit-only success is manifest index 278;
chematic fails within five attempts but succeeds when given ten. This is one
observation, not a general retry guarantee.

The 492-case selection is a v3-success-gated drug-like sample, not all
chemistry. It does not establish superior conformer quality or a general
stereo inversion rate, and it does not evaluate Linux wheels, MMFF strain,
symmetry-aligned RMSD or performance. All raw outputs and per-case analysis
are included in this directory.

## Reproduction

Use separate Python environments containing the pinned RDKit wheel and the
source-built chematic extension:

```sh
python benchmarks/2026-12-06-etkdg-v4-python-wasm/verify-manifest.py
# In the RDKit environment:
python benchmarks/2026-12-06-etkdg-v4-python-wasm/measure.py rdkit benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json /tmp/rdkit.json
# In the chematic environment:
python benchmarks/2026-12-06-etkdg-v4-python-wasm/measure.py chematic benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json /tmp/chematic.json
python benchmarks/2026-12-06-etkdg-v4-python-wasm/attach-connectivity.py benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json /tmp/chematic.json /tmp/connected.json
# In the RDKit environment:
python benchmarks/2026-12-06-etkdg-v4-python-wasm/analyze.py benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json /tmp/rdkit.json /tmp/connected.json /tmp/analysis.json
```

For the binding smoke test, build `crates/chematic-wasm` with wasm-pack
`--target nodejs`, run `python-reference.py /tmp/python.json` in the source
Python environment, then run the WASM test with `CHEMATIC_PY_REFERENCE_JSON`
and `CHEMATIC_WASM_JS` pointing to those artifacts. For Chrome, build with
`--target web`, copy `browser-test.html` into that build directory and serve it
from localhost. The page prints PASS or FAIL.

## Artifact provenance

- Corpus SHA-256: `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`
- 492-case manifest SHA-256: `a33d167bdf8843294a5c74b5a2bd86d6c3a631f5d2083fca60bec283176a2c7f`
- RDKit wheel SHA-256: `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`
- Candidate local Python extension SHA-256: `201e2a0129a412337c53c295af38abd8a9d50cee1c8cb938c2579806c8da5724`
- RDKit results SHA-256: `7d59c2debadb0a371825b2099718c1d5162ee38007a2ac1e64bd2c9140a61adf`
- chematic results SHA-256: `c44813ba3076e562d725d71e7cddaa16d658a1c48c79ee2b49c9879c9ca41824`
- Analysis SHA-256: `e19828267310a6ef56c9120ee89ac9653d7baf0f24d0f05b9b847187493da91b`

The candidate uses parent commit `bd2eb8d2` plus the binding changes in this
record. The measurement build predates a nonfunctional Clippy allowance added
to the Python method. A build hash identifies this measurement, not
reproducible binaries across toolchains.
