# Stereo depiction: exposed narrow-fork regression comparison

The PubChem set from the published [2026-12-09 holdout](2026-12-09-depiction-holdout/RESULTS.md) has been exposed; it was used to investigate and tune this change and is not an independent holdout. The corpus SHA-256 is `7910dc3e6065542571914370803e7b8f9ad1718b4bf4b1ff34ebe6dd7d9d0542`.

On macOS 27.2.1 arm64 with Python 3.13.6, the baseline was a local chematic 1.3.7 wheel (native extension SHA-256 `b742ded47a265910fd376b9266ee96c94f4bf4296e3dfa8e268b7c3b55bea9b1`); the candidate was a debug Rust build of this change on main `2e3d02073e68736f7d7631bc0066428521cb37cb`. RDKit 2025.09.3 and Indigo 1.46.0 supplied the baseline comparison inputs. An additional source-to-source comparison used the same debug profile for both `v1.3.7` and the candidate and produced the same counts. The raw baseline and candidate probe JSONL SHA-256 values were `30225f1ba39b97cbd92dc307b0d90e6c74d8b92c78b8c95be75bf3bee0c89d57` and `11797604268d9ce7c4fe5cbcde0dda61d6f2ad9f03c7c3b7068297da37d500b7` respectively. This is a geometric quality comparison, not a timing comparison between equivalent release artifacts.

| Metric | Baseline | Candidate |
| --- | ---: | ---: |
| Rows scored | 5,997 | 5,997 |
| Rows with a narrow fork | 32 | 21 |
| Rows with an atom clash | 21 | 21 |
| Rows with a bond crossing | 93 | 93 |

A separate local smoke measurement ran the same 6,000 input rows through the two debug probes, with JSON output discarded and three alternating runs per build. Median wall time was 2.251 s before and 2.295 s after (about 2% longer). This includes parsing and JSON serialization; three runs on one host do not establish a release-build performance result.

Eleven rows improved in narrow-fork count; no scored row worsened in narrow-fork, clash or crossing count, and no row newly crossed the 0.2 bond-length-spread threshold. The scored input excludes three rows unreadable by RDKit. The scorer checks atom-number sequence and undirected bond topology against RDKit, but those checks alone do not prove a unique atom mapping or stereo preservation.

For the 11 changed rows, RDKit 2025.09.3 read the same atom CIP labels and E/Z labels from baseline and candidate MOL blocks; both agreed with the input SMILES on those annotations. These are the exposed regression cases in `crates/chematic-mol/tests/fixtures/exposed_narrow_stereo_11.smi`, not a general stereo guarantee. Twenty-one rows with narrow forks remain, so the earlier target of five or fewer has not been met.

## Reproduction

Obtain the `depiction-holdout` artifact from [run 48384253391](https://github.com/kent-tokyo/chematic/actions/runs/48384253391) and verify the corpus digest above. In an environment with the baseline wheel, RDKit and Indigo installed:

```sh
python scripts/benchmarks/layout_2d_quality_three_engines.py \
  --corpus /path/to/pubchem-6000.smi --output /tmp/baseline-summary.json \
  --rows-output /tmp/baseline-rows.jsonl
cargo run -p chematic-mol --example stereo_layout_probe --offline -q \
  < /path/to/pubchem-6000.smi > /tmp/candidate-rows.jsonl
python scripts/benchmarks/compare_stereo_layout_probe.py \
  --baseline /tmp/baseline-rows.jsonl --candidate /tmp/candidate-rows.jsonl \
  --output /tmp/layout-comparison.json
cargo run -p chematic-mol --example stereo_layout_probe --offline -q -- --mol-block \
  < crates/chematic-mol/tests/fixtures/exposed_narrow_stereo_11.smi > /tmp/candidate-molblocks.jsonl
python scripts/benchmarks/compare_stereo_layout_molblocks.py /tmp/candidate-molblocks.jsonl
```

For a same-profile source-to-source comparison, use an isolated checkout at `v1.3.7`, copy this PR's `stereo_layout_probe.rs` example into that checkout, run it on the same corpus with the same Cargo profile, and compare the two raw probe files with `compare_stereo_layout_probe.py --baseline-probe`. The original artifact's scored-row comparison above is also reproducible directly from the baseline wheel.

The comparison tools record input hashes and package versions. Use the same corpus, package versions, thread settings and build configuration when comparing future runs; independent, previously unused data and additional stereo cases are still needed.
