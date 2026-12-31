//! A fingerprint whose bits change must get a new version. These digests pin
//! the bits of a few molecules for each listed name.
use chematic_fp::*;

const MOLECULES: &[&str] = &[
    "CC(=O)Oc1ccccc1C(=O)O",
    "C[C@H](N)C(=O)O",
    "F/C=C/c1ccncc1",
    "O=C1CC[C@@]2(C)[C@H](CC[C@@H]3[C@@H]2CC=C2C[C@@H](O)CC[C@]23C)C1",
    "c1ccc2c(c1)[nH]c1ccccc12",
    "[NH4+].[O-]C(=O)c1ccccc1",
];

fn bits(name: &str, smiles: &str) -> String {
    let mol = chematic_smiles::parse(smiles).unwrap();
    match name {
        "ecfp4" => format!("{:?}", ecfp4(&mol)),
        "ecfp6" => format!("{:?}", ecfp6(&mol)),
        "ecfp4_chiral" => format!(
            "{:?}",
            ecfp(
                &mol,
                &EcfpConfig {
                    use_chirality: true,
                    ..EcfpConfig::default()
                }
            )
        ),
        "fcfp4" => format!("{:?}", fcfp4(&mol)),
        "maccs" => format!("{:?}", maccs(&mol)),
        "topo_path" => format!("{:?}", topo_path(&mol, &TopoPathConfig::default())),
        "rdkit_ecfp4" => format!("{:?}", rdkit_morgan_ecfp4_bitvec(&mol).unwrap()),
        "mhfp" => format!("{:?}", mhfp(&mol)),
        "layered_fp" => format!("{:?}", layered_fp(&mol)),
        "erg" => format!("{:?}", erg(&mol)),
        other => panic!("no digest for {other}"),
    }
}

fn digest(name: &str) -> u64 {
    MOLECULES
        .iter()
        .flat_map(|smiles| bits(name, smiles).into_bytes())
        .fold(0xcbf2_9ce4_8422_2325, |hash, byte| {
            (hash ^ u64::from(byte)).wrapping_mul(0x100_0000_01b3)
        })
}

/// `(name, version, digest)`. When a digest changes, give the name a new
/// version in `src/versions.rs`, record it in
/// `docs/reference/fingerprint-compatibility.md`, then update both here.
const PINNED: &[(&str, u32, u64)] = &[
    ("ecfp4", 0x0001_0401, 0x6e22ea79fefff46b),
    ("ecfp6", 0x0001_0401, 0x8d55393a497fddf2),
    ("ecfp4_chiral", 0x0001_0401, 0xc24c8d102d7aed35),
    ("fcfp4", 0x0001_0401, 0x4e4dd9586cacace0),
    ("maccs", 0x0001_0309, 0xd19c51064c94f364),
    ("topo_path", 0x0001_0401, 0x259ce8536d607def),
    ("rdkit_ecfp4", 0x0001_0309, 0xd1cf5683b0e5d2f7),
    ("mhfp", 0x0001_0401, 0x1137ac77a5284823),
    ("layered_fp", 0x0001_0401, 0x7b422d175de6e9f5),
    ("erg", 0x0001_0401, 0x630b0c9a306606d8),
];

#[test]
fn every_listed_fingerprint_keeps_the_bits_of_its_version() {
    let now: Vec<_> = FINGERPRINT_VERSIONS
        .iter()
        .map(|&(name, version)| (name, version, digest(name)))
        .collect();
    assert_eq!(now, PINNED, "fingerprint bits or versions changed");
    assert_eq!(fingerprint_version("nope"), None);
}
