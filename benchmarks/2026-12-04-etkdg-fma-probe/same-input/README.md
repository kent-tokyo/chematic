# Distance-violation contribution with identical input

On macOS arm64, we compared RDKit 2026.09.3's published wheel with chematic's distance-violation field. This isolates that contribution; it does not include chiral-volume, fourth-dimensional or ETKDG torsion terms, the minimizer, or subsequent embedding attempts.

The input is the same 286-case plain-DG reference described in the parent README. We exclude the 41 cases with specified chiral centers, for which the first DG minimization uses four dimensions. For the other 245, RDKit `onlyInitialEmbedding=True` supplies the same three-dimensional coordinates to both paths, together with the same smoothed bounds and `basinThresh=5`. All 245 initial embeddings succeeded. Coordinates may come from an independently accepted attempt and this is not a comparison of complete embedding paths.

| Arithmetic for distance-violation contribution | Exact energy | Exact full gradient |
|---|---:|---:|
| Baseline | 131/245 | 0/245 |
| Fused squared-distance accumulation | 174/245 | 245/245 |
| Fused energy accumulation | 157/245 | 0/245 |
| Both fused | 245/245 | 245/245 |

Baseline maximum absolute energy and component gradient differences were `2.3283064365386963e-10` and `2.1827872842550278e-11` respectively. Fusing both matched the wheel exactly on these inputs, not necessarily on other inputs, targets or compiler versions. [Per-case results](same-input.json) include all four modes.

`wheel-probe.py` uses private C++ ABI layouts and raw pointers to call `DistViolationContribs` from the actual wheel. It is an experimental, version-specific harness, not a supported RDKit interface. Run it only in an isolated process: it rejects other platforms, RDKit versions and library hashes before calling the ABI, and checks a simple energy/gradient reference. The wheel SHA-256 is `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`; the library SHA-256 is `ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c`.

`shared-input-reference.rs` is a small standalone diagnostic of the four arithmetic modes. On all 245 inputs, mode 0's energy and every gradient component were verified against the actual production `DgField` in a release build using `production-diagnostic.patch` and `verify_production.py`. This validation is necessary because the diagnostic duplicates the calculation.

To reproduce, start from commit `7883331873aa416ce846ac5cca875ed9530ab8d4` and construct the `reference.jsonl` input using `rdkit_dg_gen.py` as described in the parent README. Its expected SHA-256 is `6bccfda54d41b97e51b7314693b4506ee841495f626b0c0f626358a8463140cb`.

```sh
python wheel-probe.py reference.jsonl initial.jsonl
rustc -C opt-level=3 shared-input-reference.rs -o shared-input-reference
python compare.py initial.jsonl ./shared-input-reference
# In a disposable checkout, apply production-diagnostic.patch first.
ETKDG_DG_INPUT="$PWD/initial.jsonl" cargo test --release -p chematic-3d --lib \
  temporary_compare_distance_energy_and_gradient -- --nocapture > production.txt
python verify_production.py initial.jsonl production.txt ./shared-input-reference
```

The generated `initial.jsonl` SHA-256 was `0d663c529c83c15abf50d04db97a7e15637f53ea0001d37ff21ab9ed0a105aff` in this environment. The commands above assume the probe scripts and the two JSONL files are in the working directory and the Cargo command is run with the checkout manifest available. Paths can instead be absolute.

A subsequent [line-search experiment](line-search/README.md) follows the same inputs for one and two minimization iterations and tests fused trial-coordinate arithmetic. It does not resolve the full ETKDG discrepancy.
