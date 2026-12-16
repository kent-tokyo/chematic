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
//! The choice applies to every `aarch64` target. RDKit's Linux aarch64
//! wheels are built with GCC, whose default `-ffp-contract=fast` also fuses
//! across statements after optimization; this rule still reproduces their
//! bounds matrices bit for bit, but only some ETKDG conformers and MMFF
//! optimizations (209/492 and 465/479 on the platform sample; the Linux
//! arm64 lane records this and is not gated). Separate rounding matches
//! those wheels less often (0/492 bounds). Building with
//! `RUSTFLAGS="--cfg rdkit_fma_sim"` selects it on any target so the arm64
//! arithmetic can be checked on an x86-64 host (`f64::mul_add` is exact
//! there too, only slower).

/// Whether RDKit-compatible arithmetic fuses multiply-adds like clang's
/// `-ffp-contract=on` on arm64.
pub const RDKIT_FMA: bool = cfg!(any(target_arch = "aarch64", rdkit_fma_sim));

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

/// `MMFF::Utils::calcTorsionGrad` as RDKit's wheel for this target computes
/// it: adds `sin_term` times the torsion gradient to `grad` (flat `x, y, z`
/// per atom) for atoms `idx`. `r` are the bond vectors `p1 - p2`, `p3 - p2`,
/// `p2 - p3`, `p4 - p3`; `t` the normalized cross products and `d` their
/// lengths. On arm64, clang turns `p - c * q` into `fma(-c, q, p)`,
/// `a * b - c * d` into `fma(a, b, -(c * d))`, fuses each later product of a
/// sum into the running sum, and `g += s * v` into `fma(s, v, g)`.
#[doc(hidden)]
pub fn calc_torsion_grad(
    r: &[[f64; 3]; 4],
    t: &[[f64; 3]; 2],
    d: &[f64; 2],
    idx: [usize; 4],
    grad: &mut [f64],
    sin_term: f64,
    cos_phi: f64,
) {
    let dc: [f64; 6] = std::array::from_fn(|n| {
        let (a, b, c) = if n < 3 { (0, 1, n) } else { (1, 0, n - 3) };
        1.0 / d[a] * fmadd(-cos_phi, t[a][c], t[b][c])
    });
    let two = |a: f64, b: f64, c: f64, e: f64| fmadd(a, b, -(c * e));
    let four = |p: [f64; 8]| {
        let s = fmadd(p[0], p[1], p[2] * p[3]);
        fmadd(p[6], p[7], fmadd(p[4], p[5], s))
    };
    let (x, y, z) = (0, 1, 2);
    #[rustfmt::skip]
    let v = [
        two(dc[2], r[1][y], dc[1], r[1][z]),
        two(dc[0], r[1][z], dc[2], r[1][x]),
        two(dc[1], r[1][x], dc[0], r[1][y]),
        four([dc[1], r[1][z] - r[0][z], dc[2], r[0][y] - r[1][y], dc[4], -r[3][z], dc[5], r[3][y]]),
        four([dc[0], r[0][z] - r[1][z], dc[2], r[1][x] - r[0][x], dc[3], r[3][z], dc[5], -r[3][x]]),
        four([dc[0], r[1][y] - r[0][y], dc[1], r[0][x] - r[1][x], dc[3], -r[3][y], dc[4], r[3][x]]),
        four([dc[1], r[0][z], dc[2], -r[0][y], dc[4], r[3][z] - r[2][z], dc[5], r[2][y] - r[3][y]]),
        four([dc[0], -r[0][z], dc[2], r[0][x], dc[3], r[2][z] - r[3][z], dc[5], r[3][x] - r[2][x]]),
        four([dc[0], r[0][y], dc[1], -r[0][x], dc[3], r[3][y] - r[2][y], dc[4], r[2][x] - r[3][x]]),
        two(dc[4], r[2][z], dc[5], r[2][y]),
        two(dc[5], r[2][x], dc[3], r[2][z]),
        two(dc[3], r[2][y], dc[4], r[2][x]),
    ];
    for (n, value) in v.into_iter().enumerate() {
        let at = 3 * idx[n / 3] + n % 3;
        grad[at] = fmadd(sin_term, value, grad[at]);
    }
}
