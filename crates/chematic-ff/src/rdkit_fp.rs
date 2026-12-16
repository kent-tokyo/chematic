//! Floating-point contraction of RDKit's compiled arithmetic.
//!
//! RDKit's 3D code is plain C++ arithmetic, so whether `a * b + c` is rounded
//! once (a fused multiply-add) or twice depends on how the wheel was
//! compiled. The x86-64 wheels target the baseline ISA, which has no FMA
//! instruction: every product is rounded. The macOS arm64 wheels are built
//! with clang, whose default `-ffp-contract=on` fuses a multiply into an add
//! or subtract **within one expression**. Where both operands of the add are
//! products, clang fuses the left one: `a * b + c * d` becomes
//! `fma(a, b, c * d)`; `x - a * b` becomes `fma(-a, b, x)` and `a * b - c`
//! becomes `fma(a, b, -c)`. RDKit-compatible code that must reproduce the
//! arm64 wheels writes each such expression with [`fmadd`] in that shape.
//! A few sums of products are vectorized or unrolled by clang without being
//! contracted (multiplied, then added in order), with only the leftover
//! iterations fused; the code at those loops says so and tests
//! [`RDKIT_FMA`] directly.
//!
//! The choice applies to Apple `aarch64` targets. The Linux aarch64 wheels
//! are built with GCC, whose default contraction (`-ffp-contract=fast`)
//! fuses across statements after optimization; chematic does not reproduce
//! that, so Linux and Windows arm64 use separately rounded arithmetic and
//! match those wheels only within tolerance. Building with
//! `RUSTFLAGS="--cfg rdkit_fma_sim"` selects it on any target so the arm64
//! arithmetic can be checked on an x86-64 host (`f64::mul_add` is exact
//! there too, only slower).

/// Whether RDKit-compatible arithmetic fuses multiply-adds like clang's
/// `-ffp-contract=on` on arm64.
pub const RDKIT_FMA: bool = cfg!(any(
    all(target_arch = "aarch64", target_vendor = "apple"),
    rdkit_fma_sim
));

/// `a * b + c` as RDKit's wheel for this target computes it: one rounding
/// when [`RDKIT_FMA`] is set, two otherwise.
#[inline]
pub fn fmadd(a: f64, b: f64, c: f64) -> f64 {
    if RDKIT_FMA {
        a.mul_add(b, c)
    } else {
        a * b + c
    }
}
