//! Hot loops compiled a second time for AVX2, chosen when the program runs.
//!
//! Builds of this workspace target x86-64-v2, whose vectors hold two
//! 64-bit values.
//! Almost every x86-64 CPU since 2013 also has AVX2, whose vectors hold four,
//! but a build that required it would not start on the others. [`vectorize`]
//! runs a closure in a copy compiled for AVX2 when the CPU has it, and in the
//! ordinary copy otherwise.
//!
//! The source is the same for both copies, so both give the same result.

/// Run `f` with AVX2 code generation when the CPU supports it.
///
/// Only code inlined into `f` is affected: mark what it calls
/// `#[inline(always)]`.
#[inline(always)]
pub(crate) fn vectorize<R>(f: impl FnOnce() -> R) -> R {
    #[cfg(target_arch = "x86_64")]
    {
        use fearless_simd::{Level, Simd};
        static AVX2: std::sync::LazyLock<Option<fearless_simd::x86::Avx2>> =
            std::sync::LazyLock::new(|| Level::new().as_avx2());
        if let Some(avx2) = *AVX2 {
            return avx2.vectorize(f);
        }
    }
    f()
}
