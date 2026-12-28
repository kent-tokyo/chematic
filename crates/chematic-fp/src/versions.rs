//! Which generation of a fingerprint's bits this release produces.
//!
//! Store the number next to saved fingerprints and compare it before comparing
//! them with new ones. It changes whenever the bits of some molecule change.

/// Bits unchanged since 1.3.9.
pub(crate) const V_1_3_9: u32 = 0x0001_0309;
/// Bits changed in 1.3.16.
pub(crate) const V_1_3_16: u32 = 0x0001_0310;

/// Fingerprint names and their current versions. The names are those of the
/// Python `Mol` methods.
pub const FINGERPRINT_VERSIONS: &[(&str, u32)] = &[
    ("ecfp4", V_1_3_9),
    ("ecfp6", V_1_3_9),
    ("ecfp4_chiral", V_1_3_16),
    ("fcfp4", V_1_3_9),
    ("maccs", V_1_3_9),
    ("topo_path", V_1_3_9),
    ("rdkit_ecfp4", V_1_3_9),
    ("mhfp", V_1_3_16),
    ("layered_fp", V_1_3_16),
    ("erg", V_1_3_16),
];

/// The current version of the named fingerprint, or `None` for a name that is
/// not listed in [`FINGERPRINT_VERSIONS`].
pub fn fingerprint_version(name: &str) -> Option<u32> {
    FINGERPRINT_VERSIONS
        .iter()
        .find(|(known, _)| *known == name)
        .map(|&(_, version)| version)
}
