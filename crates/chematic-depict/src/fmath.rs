//! Transcendental functions from the pure-Rust `libm` crate instead of the
//! platform C library, as in `chematic-3d`.
//!
//! `f64::sin` and friends call the host libm, whose last-bit results differ
//! between glibc, Apple and MSVC. The layout ranks candidate directions and
//! compares distances against thresholds, so one ULP can pick a different
//! branch direction: the same SMILES of paclitaxel drew a crossing bond on
//! Linux and none on Windows. `libm` is what `wasm32` already uses, so native
//! and WASM builds now lay out the same coordinates.

pub(crate) trait DetMath: Sized {
    fn dsin(self) -> Self;
    fn dcos(self) -> Self;
    fn dsin_cos(self) -> (Self, Self);
    fn datan2(self, x: Self) -> Self;
    fn dhypot(self, other: Self) -> Self;
}

impl DetMath for f64 {
    fn dsin(self) -> f64 {
        libm::sin(self)
    }
    fn dcos(self) -> f64 {
        libm::cos(self)
    }
    fn dsin_cos(self) -> (f64, f64) {
        libm::sincos(self)
    }
    fn datan2(self, x: f64) -> f64 {
        libm::atan2(self, x)
    }
    fn dhypot(self, other: f64) -> f64 {
        libm::hypot(self, other)
    }
}
