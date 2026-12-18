# Preliminary batch conformer scaling

This record contains a debug-build diagnostic and a later release-build run.
Neither is a speed comparison with sci-form or RDKit. Both use the same exposed
128-input workload and report ratios for this machine and configuration, not
general performance guarantees.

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

The debug test used Chematic 1.3.9 at commit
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

## Debug observations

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

## Release observations

A separate CPython 3.13 wheel was built from clean commit
`b243b57ecf799895c2ed2be252cbf8a0a2cb1fcd` using the workspace release profile
(`opt-level=3`, LTO enabled, one codegen unit), rustc 1.100.0 and maturin
1.13.3. Its SHA-256 is
`ae8d061edccb8cde8ba5e63e6aa3542b934408e52f8fb8db84921abfdcdbf57e`.
The installed native extension's SHA-256 was checked against the wheel and
matched (`2b5513896b28ae3d9e963ef8d0c718c8156b8a2e659f2cec9242586720cd48cf`).
The version is still 1.3.9 with unreleased changes. The source code under
`crates/` is unchanged from the debug candidate `f52fb80183d2890903cb73cffbb6bc0cefacc00e`.

The machine was an Apple M4 with 16 GiB RAM and 10 physical/logical cores:
four performance and six efficiency cores, as reported by `sysctl`. No CPU
affinity, load isolation, frequency or per-core scheduling was controlled. The
1-minute system load averages immediately before and after the measurement
were 3.58 and 3.24. These readings do not establish that the machine was idle
or attribute load to the benchmark. The original workload, three alternating
1/8 and 8/1 process pairs, and no separate warmup were retained.

| Threads | Times, seconds | Median | Process peak RSS range |
| ---: | --- | ---: | ---: |
| 1 | 3.653, 4.070, 4.064 | 4.064 s | 67.08–67.29 MB |
| 8 | 0.664, 0.785, 0.678 | 0.678 s | 68.75–69.01 MB |

The ratio of medians was **6.00×** for this measured workload. Every input
returned at least one conformer in each run, and all six digests matched. The
digest includes coordinates, atom symbols, termination and per-input errors,
but excludes timing diagnostics. Peak RSS is the whole child process including
imports. The complete unrounded observations are in `release-results.json`.
This is evidence for the stated run, not a controlled general 8-core guarantee:
the heterogeneous cores and background load were not controlled. The task does
not include force-field optimization, RMSD pruning, output-quality validation or
a speed comparison with other libraries.

## Reproduction and remaining work

Install a wheel built from the intended revision in an isolated Python
environment, determine its SHA-256, then run:

```sh
python measure.py --rounds 3 --source-revision REVISION \
  --wheel-sha256 WHEEL_SHA256 --build-profile PROFILE > results.json
```

The script records those supplied provenance strings; it does not verify the
wheel hash or repository revision itself. Reproduction may yield different
times and environment paths. Repeat with controlled machine load and known
core scheduling before making a broader claim about the 4× target. A comparable
sci-form/RDKit speed comparison additionally requires
matched output, conformer counts, optimization and threading semantics, plus
independent geometry and failure checks. None is claimed here.
