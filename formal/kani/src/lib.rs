//! Kani harnesses for `crates/chematic-fp/src/bitvec.rs`. See ../README.md.
//!
//! The file under test is compiled here as it is, so nothing in the shipped
//! crate mentions Kani.

#[allow(dead_code)]
#[path = "../../../crates/chematic-fp/src/bitvec.rs"]
mod bitvec;

#[cfg(kani)]
mod proofs;
