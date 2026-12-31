//! Guard the declared CHFPIDX2 algorithm epoch against silent changes.
//!
//! The input corpus and expected raw-bit hashes were generated with the public
//! macOS arm64 CPython 3.13 chematic 1.3.9 wheel using
//! scripts/release/compare_legacy_fingerprint_bytes.py. This is a small guard,
//! not proof of equality for every possible molecule. If output changes, review
//! compatibility and assign a new epoch instead of simply replacing hashes.
use chematic_fp::search::{FpType, PreparedFingerprintIndex, inspect_snapshot_header};
use sha2::{Digest, Sha256};

#[test]
fn snapshot_epoch_profiles_match_public_139_fingerprint_bits() {
    let molecules: Vec<_> = include_str!("fixtures/snapshot_epoch_139.smi")
        .lines()
        .map(|smiles| chematic_smiles::parse(smiles).unwrap())
        .collect();
    assert_eq!(molecules.len(), 20);
    // Epoch 1.4.1: Kekulé rings in the input are perceived as aromatic first.
    // Maccs and RdkitEcfp4 already did that and keep the 1.3.9 epoch.
    let profiles = [
        (
            FpType::Ecfp4,
            "f2979e17bcef668b32fdf9a01b6220fb0106606c8bd154139538566351f52bd3",
        ),
        (
            FpType::Ecfp6,
            "d5ef81cd0c399f4eb052dc6ea7386301ac8ce73598517657295ada96b187a850",
        ),
        (
            FpType::Ecfp4Chiral,
            "afcfc9e8a15d9a0d03eea7d040aae4e75800c0890cfac6870bd913d7a0bf487e",
        ),
        (
            FpType::Fcfp4,
            "c4d0aa98dd1d1415fb57b53c1302fd1c024d40f4ca0431ae441aa0cf34485870",
        ),
        (
            FpType::Maccs,
            "21fbf11ed166a3cf1b601d626643b0aa49a931ccccf41bb80a80511fe4e25da1",
        ),
        (
            FpType::TopoPath,
            "018393ef6ca15736e93cd68031abc96072ad7b7bd0548ae2124e2496c97ef808",
        ),
        (
            FpType::RdkitEcfp4,
            "ffd843b5a7426fef479e798fc2c033116d98062f615145770109b4b122f0e2d7",
        ),
    ];
    for (profile, expected) in profiles {
        let index = PreparedFingerprintIndex::try_new(&molecules, profile).unwrap();
        let mut legacy = Vec::new();
        index.write_snapshot(&mut legacy).unwrap();
        let start = 9 + legacy[8] as usize + 1 + 8;
        let bits = &legacy[start..legacy.len() - 32];
        assert_eq!(bits.len(), 20 * 256);
        assert_eq!(
            Sha256::digest(bits)
                .iter()
                .map(|byte| format!("{byte:02x}"))
                .collect::<String>(),
            expected,
            "profile {profile:?} changed under the existing epoch"
        );
        let mut portable = Vec::new();
        index.write_portable_snapshot(&mut portable).unwrap();
        assert_eq!(
            inspect_snapshot_header(portable.as_slice())
                .unwrap()
                .algorithm_epoch,
            Some(if matches!(profile, FpType::Maccs | FpType::RdkitEcfp4) {
                0x0001_0309
            } else {
                0x0001_0401
            })
        );
    }
}
