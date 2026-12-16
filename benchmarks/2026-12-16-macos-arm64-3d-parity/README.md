# RDKit-compatible 3D on macOS arm64 (2026-12-16)

Question: on macOS arm64, do chematic's RDKit-compatible distance bounds,
seeded ETKDG coordinates and MMFF94 results match RDKit 2026.09.3's macOS
arm64 wheel bit for bit, as they already do on Linux and Windows x86-64?

## Result

`cross-platform-rdkit-parity.yml`, 3D step (`scripts/validation/rdkit_3d_platform_parity.py
--sample 500`: the rdkit-js 10k sample, 492 molecules, ETKDGv3 seed 42,
MMFF94 energy and optimization), macOS 26.7 arm64 runner, RDKit 2026.09.3
from PyPI. Counts are exact matches; `max_delta` is the largest absolute
difference in Å (coordinates) or kcal/mol (energies).

| Build | Bounds | ETKDG | MMFF energy | MMFF optimize |
| --- | --- | --- | --- | --- |
| main 35c641c6 (run 49369271361) | 8/492 | 206/492 | 492/492 (within 1e-6 rel.) | 469/479 |
| This change (run 49735599116) | 492/492, max 0.0 | 492/492, max 0.0 | 492/492, max 0.0 | 479/479, max 0.0 |

Linux x86-64 and Windows x86-64 in the same run are unchanged
(492/492/492/479, bit-identical), so the workflow now gates ETKDG and MMFF
optimization on macOS as well.

## Cause

RDKit's macOS arm64 wheel is built by clang with its default
`-ffp-contract=on`: a multiply feeding an add or subtract in the same
expression becomes one fused multiply-add (one rounding). The x86-64 wheels
have no FMA, and Rust never contracts. chematic now writes each such
expression in RDKit's 3D and MMFF code as `chematic_ff::rdkit_fp::fmadd`,
which is a fused multiply-add on aarch64 and a plain multiply-add elsewhere,
in the operand order clang chooses. The order was read from the wheel's
disassembly (`llvm-objdump`). Three loops are vectorized or unrolled by clang
without contraction, with only the leftover iterations fused, and are
reproduced that way: the `BFGSOpt::linearSearch` direction length and slope,
`Vector::normalize` inside `Vector::setToRandom` (power eigensolver start),
and the 4D distance-geometry `FourthDimContribs` energy.

Apple's libm differs from glibc in the last bit for some `acos`, `cos` and
`sin` inputs. On macOS, chematic calls the system libm as RDKit does, so no
change is needed there; the Linux-hosted check below replays Apple's results.

## How it was checked

- Linux, `RUSTFLAGS="--cfg rdkit_fma_sim"` selects the arm64 arithmetic on
  x86-64, with an interposed libm that returns values recorded from Apple's
  libm on a macOS runner. Against RDKit macOS output this reproduced the
  real macOS counts at each step, then located the remaining differences by
  comparing per-stage results (plain DG, KDG, ETDG) and `optimizerForceTol`
  sweeps from the macOS wheel.
- The real runner result above is the deciding measurement.

## Linux arm64

The same arithmetic applies to every aarch64 target. RDKit's Linux aarch64
wheel is built by GCC, whose default `-ffp-contract=fast` also fuses across
statements after optimization, so it is not reproduced exactly. The
`ubuntu-24.04-arm` lane (recorded, not gated) gives, bit-identical with
RDKit 2026.09.3:

| lane | clang rule (shipped) | separate rounding |
|---|---:|---:|
| bounds | 492/492 | 0/492 |
| ETKDG | 209/492 | 201/492 |
| MMFF energy (within tolerance) | 492/492 | 492/492 |
| MMFF optimize | 465/479 | 463/479 |

The clang rule is kept on all aarch64 because it matches Linux arm64 more
often than separate rounding does.
