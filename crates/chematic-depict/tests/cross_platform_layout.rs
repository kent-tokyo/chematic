//! `compute_layout` gives bit-identical coordinates on every platform.
//!
//! The layout used `f64::sin`, `cos`, `sin_cos`, `atan2` and `hypot`, which
//! call the platform C library. Their last bits differ between glibc, Apple
//! and MSVC, and the layout ranks tied candidate directions by those bits, so
//! paclitaxel drew a crossing bond on Linux and none on Windows. The hashes
//! below were computed with the pure-Rust `libm` crate; any platform that
//! still uses its own libm lays out at least one of these differently.

use chematic_depict::{compute_layout, detect_crossings};
use chematic_smiles::parse;

/// Paclitaxel (PubChem CID 36314), with alternating bonds in the phenyl rings.
const PACLITAXEL: &str = "CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C";
/// The same molecule with an aromatic benzoate ring.
const PACLITAXEL_AROMATIC: &str = "CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)C6=CC=CC=C6)O)O)OC(=O)c7ccccc7)(CO4)OC(=O)C)O)C)OC(=O)C";
/// Reserpine (PubChem CID 5770): fused rings with several ester and ether substituents.
const RESERPINE: &str = "CO[C@H]1[C@@H](C[C@@H]2CN3CCC4=C([C@H]3C[C@@H]2[C@@H]1C(=O)OC)NC5=C4C=CC(=C5)OC)OC(=O)C6=CC(=C(C(=C6)OC)OC)OC";

/// FNV-1a over the bit patterns of the coordinates, in atom order.
fn fingerprint(smiles: &str) -> u64 {
    let mol = parse(smiles).expect("valid SMILES");
    let layout = compute_layout(&mol);
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for p in &layout.coords {
        for bits in [p.x.to_bits(), p.y.to_bits()] {
            for byte in bits.to_le_bytes() {
                hash ^= u64::from(byte);
                hash = hash.wrapping_mul(0x0100_0000_01b3);
            }
        }
    }
    hash
}

#[test]
fn layouts_are_bit_identical_on_every_platform() {
    let actual: Vec<(&str, String)> = [("paclitaxel", PACLITAXEL), ("reserpine", RESERPINE)]
        .into_iter()
        .map(|(name, smiles)| (name, format!("{:016x}", fingerprint(smiles))))
        .collect();
    let expected = [
        ("paclitaxel", "11982f8aaa43a88e"),
        ("reserpine", "12b5a7fda566bb17"),
    ];
    let expected: Vec<(&str, String)> = expected
        .into_iter()
        .map(|(name, hash)| (name, hash.to_string()))
        .collect();
    assert_eq!(
        actual,
        expected,
        "layout differs on {}",
        std::env::consts::OS
    );
}

#[test]
fn paclitaxel_has_no_crossing_bond() {
    for smiles in [PACLITAXEL, PACLITAXEL_AROMATIC] {
        let mol = parse(smiles).expect("valid SMILES");
        let layout = compute_layout(&mol);
        assert_eq!(detect_crossings(&layout, &mol), Vec::new());
    }
}
