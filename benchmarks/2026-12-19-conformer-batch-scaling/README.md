# Preliminary batch conformer scaling

This is a **debug-build diagnostic**, not a release-performance benchmark or
a comparison with sci-form or RDKit. An attempted optimized build on an
external volume failed after that volume became unavailable. No release result
was obtained. These measurements do not establish the roadmap's 8-core
release-performance target.

## Workload and provenance

The 128 inputs are the first 128 records from the previously exposed
[NCI-1000 comparison input](https://github.com/kent-tokyo/chematic/blob/1fb0708309f666dd7caea8d0868f8112e7f510a5/benchmarks/2026-12-18-sci-form-nci1000/README.md), whose
SHA-256 is `b5e6987b7f0dd3e009116a109c52188290c96149c3e6accf53151b0bd3bfa59b`.
The new `input.json` has SHA-256
`16ee44cbc738b51753f1b92f7d62f8e5b4e8c85fe0a1d0efd0913367ce5dfcc5`.
This is a first-in-file sample, not a random sample or a holdout. Its 128 rows
are retained so the exact measurement can be repeated without RDKit.

Each input is parsed and given explicit hydrogens inside the timed batch call.
The ensemble makes 10 embedding attempts with seed 42, force field `none`, no
RMSD pruning, no timeouts, and the safe pipeline's remaining defaults. This
does not measure optimization, geometry quality, or ensemble diversity. A
successful row below means at least one conformer, not necessarily all 10.
The timer includes construction of the thread pool and Python return values;
it excludes Python import, input loading, configuration and output hashing.

The test used Chematic 1.3.9 at commit
`f52fb80183d2890903cb73cffbb6bc0cefacc00e`, a CPython 3.13 macOS arm64 wheel
built with the **dev profile** using rustc 1.100.0 and maturin 1.13.3.
The wheel SHA-256 is
`41fd03af7d6d7f12dfedf932a86c3e78f69f564ca48ed845f28aecb64cb05ff7`.
The machine reported 10 logical CPUs; its core topology, frequency, system
load and CPU isolation were not controlled or recorded. OpenBLAS and OpenMP
thread counts were set to 1. Each measurement used a fresh child process;
order alternated 1/8, 8/1, 1/8. There was no separate warmup. Peak RSS is
the child process lifetime high-water mark, including imports and Python,
not allocation by the batch alone.

## Observations

| Threads | Times, seconds | Median | Process peak RSS range |
| ---: | --- | ---: | ---: |
| 1 | 44.871, 43.090, 43.355 | 43.355 s | 78.28–78.46 MB |
| 8 | 10.118, 9.608, 9.070 | 9.608 s | 80.27–80.58 MB |

The ratio of medians is **4.51×** for this specific debug run. All 128 inputs
returned at least one conformer on each run. The SHA-256 digest of all returned
coordinate arrays, atom-symbol arrays, termination values and per-input errors
matched across all six runs. Timing-related per-attempt diagnostics were not
included in the digest. This is reproducibility evidence only for this machine,
build and input; it is not a guarantee across architectures or builds.

The captured machine-readable observations are in `debug-results.json`.
The revision, wheel hash and build-profile fields were appended from the build
record after measurement; the numerical observations were not changed.

## Reproduction and remaining work

Install a wheel built from the intended revision in an isolated Python
environment, determine its SHA-256, then run:

```sh
python measure.py --rounds 3 --source-revision REVISION \
  --wheel-sha256 WHEEL_SHA256 --build-profile PROFILE > results.json
```

The script records those supplied provenance strings; it does not verify the
wheel hash or repository revision itself. Reproduction may yield different
times and environment paths. Build the final release profile and repeat with
controlled machine load and known physical-core topology before evaluating the
4× target. A comparable sci-form/RDKit speed comparison additionally requires
matched output, conformer counts, optimization and threading semantics, plus
independent geometry and failure checks. None is claimed here.
