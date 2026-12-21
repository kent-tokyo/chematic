//! Edges of the pure-Rust InChI approximation (not standard InChI): hydrogen
//! only molecules, explicit hydrogen atoms, charge layers, short InChIKey
//! inputs and reaction InChI blocks.
use chematic_inchi::{approximate_inchi, approximate_inchi_key, reaction_inchi};

fn parse(s: &str) -> chematic_core::Molecule {
    chematic_smiles::parse(s).unwrap()
}

#[test]
fn hydrogen_only_and_explicit_hydrogen_molecules_have_no_h_layer() {
    let h2 = approximate_inchi(&parse("[H][H]"));
    assert!(h2.starts_with("InChI=1/H2") && !h2.contains("/c"), "{h2}");
    let explicit = approximate_inchi(&chematic_chem::add_hydrogens(&parse("C1CC1O")));
    assert!(
        explicit.contains("/c") && !explicit.contains("/h"),
        "{explicit}"
    );
    let cf4 = approximate_inchi(&parse("FC(F)(F)F"));
    assert!(!cf4.contains("/h"), "{cf4}");
}

#[test]
fn charged_molecules_get_a_charge_layer() {
    assert!(approximate_inchi(&parse("[NH4+]")).ends_with("/q+1"));
    assert!(approximate_inchi(&parse("[O-]C(=O)C")).ends_with("/q-1"));
}

#[test]
fn inchi_keys_accept_short_inputs() {
    for input in ["abc", "InChI=1S/CH4", "InChI=1S/CH4/h1H4", ""] {
        let key = approximate_inchi_key(input);
        assert_eq!(key.len(), 27, "{input:?}");
        assert!(key.ends_with("-N"), "{input:?}");
    }
    assert_ne!(
        approximate_inchi_key("InChI=1S/CH4"),
        approximate_inchi_key("InChI=1S/CH4/h1H4")
    );
}

#[test]
fn reaction_inchi_blocks_follow_component_roles() {
    let rinchi = |s| reaction_inchi(&chematic_rxn::parse_reaction(s).unwrap());
    let full = rinchi("CC>O>CO");
    assert!(full.contains("/d+!") && full.contains("/d-!") && full.ends_with("/d="));
    let no_reactants = rinchi(">O>C");
    assert!(
        no_reactants.starts_with("RInChI=1.00.1S/d+!"),
        "{no_reactants}"
    );
    let no_products = rinchi("CC>>");
    assert!(no_products.ends_with("/d+") && !no_products.contains('!'));
}

/// The migration rule in `docs/reference/inchi-migration.md`: an identifier
/// stored from a release before 1.3.5 maps to the current one by swapping the
/// prefix and the last two characters of the key's second block; the rest is
/// unchanged because the hashes never read the prefix.
#[test]
fn pre_1_3_5_pure_rust_identifiers_map_to_current_ones() {
    for smiles in [
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "C[C@H](N)C(=O)O",
        "OC(=O)/C=C/C(=O)O",
        "[NH4+].[Cl-]",
    ] {
        let current = chematic_inchi::approximate_inchi(&parse(smiles));
        let body = current
            .strip_prefix("InChI=1/")
            .expect("non-standard marker");
        let stored = format!("InChI=1S/{body}");
        assert_eq!(stored.replacen("InChI=1S/", "InChI=1/", 1), current);
        let key = chematic_inchi::approximate_inchi_key(&current);
        assert_eq!(
            chematic_inchi::approximate_inchi_key(&stored),
            key,
            "prefix does not enter the hashes"
        );
        assert_eq!(&key[23..25], "NA");
        // A pre-1.3.5 key had two more hash characters where `NA` now stands.
        let old_shaped = format!("{}ZZ-N", &key[..23]);
        assert_eq!(format!("{}NA{}", &old_shaped[..23], &old_shaped[25..]), key);
    }
}
