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
    let profiles = [
        (
            FpType::Ecfp4,
            "4c644a957273678a691101cf8099720e48027bc77a1d7f39680159199e766053",
        ),
        (
            FpType::Ecfp6,
            "68a89fba72ced66347ceb0dacf2dbe0af6502a9d85693598064600cd8cfca471",
        ),
        (
            FpType::Ecfp4Chiral,
            // Epoch 1.3.16: the stereo code no longer depends on the atom order.
            "06110710c93a347adcab6ed0c7fb1ccce17d37393da8ad1cde34695d7e42fd22",
        ),
        (
            FpType::Fcfp4,
            "e674137dadd1a2963ca1f60fabac774f923182aeb63aef6b000c3c5f08c05c36",
        ),
        (
            FpType::Maccs,
            "21fbf11ed166a3cf1b601d626643b0aa49a931ccccf41bb80a80511fe4e25da1",
        ),
        (
            FpType::TopoPath,
            "8edb7a62aab57cb77f6de301815fe07ad8ddf814364f23bad0e9bec33097a490",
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
            Some(if profile == FpType::Ecfp4Chiral {
                0x0001_0310
            } else {
                0x0001_0309
            })
        );
    }
}
