//! Round trips that other toolkits' issue trackers report as broken, run
//! against chematic's readers and writers.

use chematic_mol::{HubOptions, hub_convert};
use chematic_smiles::{canonical_smiles, parse};

fn canonical(text: &str, from: &str) -> String {
    let out = hub_convert(text, from, "smi", &HubOptions::default())
        .unwrap_or_else(|e| panic!("{from}: {e}\n{text}"));
    let smiles = out.split_whitespace().next().unwrap_or("");
    canonical_smiles(&parse(smiles).unwrap_or_else(|e| panic!("{from}: {e}: {smiles}")))
}

#[track_caller]
fn keeps(smiles: &str, formats: &[&str]) {
    let want = canonical(smiles, "smi");
    for format in formats {
        let written = hub_convert(smiles, "smi", format, &HubOptions::default())
            .unwrap_or_else(|e| panic!("{smiles} -> {format}: {e}"));
        assert_eq!(
            canonical(&written, format),
            want,
            "{smiles} through {format}\n{written}"
        );
    }
}

const DRAWN: [&str; 5] = ["mol", "mrv", "ket", "cml", "cdxml"];

#[test]
fn ring_sulfoxide_gains_no_stereo() {
    keeps("CC1COCC[S@]1=O", &DRAWN);
    keeps("C[C@@H]1CC[S@]1=O", &DRAWN);
}

#[test]
fn ring_lone_pair_centres_are_not_inverted() {
    keeps("C[C@@H]1CC[P@]1C(C)(C)C", &DRAWN);
    keeps(
        "C=C[C@H]1C[N@@]2CC[C@H]1C[C@H]2[C@@H](O)c1ccnc2ccc(OC)cc12",
        &DRAWN,
    );
}

#[test]
fn substituents_that_differ_in_charge_or_hydrogens_keep_e_z() {
    for smiles in [
        r"C/C=C(C)\[CH2-]",
        r"C/C(N)=C(/C(=O)O)C(=O)[O-]",
        "C/C=C(C)/[CH2]",
    ] {
        keeps(smiles, &["mol", "mrv", "ket", "cdxml"]);
    }
    // Equal aryl groups still give no E/Z, whatever their Kekulé forms.
    keeps("[NH3+]CCC=C1c2ccccc2CCc2ccccc21", &DRAWN);
}

#[test]
fn sulfilimines_and_sulfur_ylides_keep_stereo() {
    keeps("C[S@](=NC)CC", &["mol", "mrv", "ket", "cdxml"]);
    keeps("CC[S@@](C)=CC", &["mol", "mrv", "ket", "cdxml"]);
}

#[test]
fn hydrogen_counts_and_radicals_survive() {
    for smiles in [
        "C[SiH3]",
        "O[PH2]=O",
        "C[S]",
        "c1cc[c]cc1",
        "[c]1ccccn1",
        "c1cc[nH]c1",
        "C[N]C",
        "[NaH]",
        "[PH5]",
        "C[CH2]",
    ] {
        keeps(smiles, &["mol", "mrv", "ket"]);
    }
}

#[test]
fn coordination_bonds_stay_coordination_bonds() {
    for smiles in ["N->[Zn]", "N->[Pt](<-N)(Cl)Cl"] {
        keeps(smiles, &["mol", "ket", "cml"]);
        let error = hub_convert(smiles, "smi", "mrv", &HubOptions::default()).unwrap_err();
        assert!(error.to_string().contains("Dative"), "{error}");
    }
}

#[test]
fn quadruple_cml_and_benzyne_round_trip() {
    keeps("C$C", &["cml"]);
    keeps("[Re]$[Re]", &["cml"]);
    // Benzyne is read back as the Kekulé form, not as a diradical.
    for format in DRAWN {
        let written = hub_convert("c1ccccc#1", "smi", format, &HubOptions::default()).unwrap();
        assert_eq!(
            canonical(&written, format),
            canonical("C#1C=CC=CC#1", "smi"),
            "{format}\n{written}"
        );
    }
}

/// `CC=CF` with a wavy single bond on each side of the double bond in turn.
#[test]
fn a_wavy_bond_leaves_the_double_bond_unspecified() {
    let mol = "\n\n\n  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0
    0.8660    0.5000    0.0000 C   0  0
    1.7321    0.0000    0.0000 C   0  0
    2.5981    0.5000    0.0000 F   0  0
  2  1  1  4
  2  3  2  0
  3  4  1  0
M  END
";
    assert_eq!(canonical(mol, "mol"), canonical("CC=CF", "smi"));
    let ket = r#"{"root":{"nodes":[{"$ref":"mol0"}]},"mol0":{"type":"molecule",
        "atoms":[{"label":"C","location":[0,0,0]},{"label":"C","location":[0.866,0.5,0]},
                 {"label":"C","location":[1.732,0,0]},{"label":"F","location":[2.598,0.5,0]}],
        "bonds":[{"type":1,"atoms":[1,0],"stereo":4},{"type":2,"atoms":[1,2]},
                 {"type":1,"atoms":[2,3]}]}}"#;
    assert_eq!(canonical(ket, "ket"), canonical("CC=CF", "smi"));
}

/// Only O, N and C make a three-coordinate S=X sulfur a stereocentre.
#[test]
fn a_thiosulfinate_like_double_bond_reads_without_an_error() {
    keeps("CS(=S)CC", &["mol", "ket", "cml"]);
}

#[test]
fn mrv_total_valence_counts_the_bonds_that_take_valence() {
    let read = |bonds: &str| {
        let mrv = format!(
            r#"<cml><MDocument><MChemicalStruct><molecule><atomArray>
<atom id="a1" elementType="N" mrvValence="3"/><atom id="a2" elementType="Zn"/>
</atomArray><bondArray>{bonds}</bondArray></molecule></MChemicalStruct></MDocument></cml>"#
        );
        canonical(&mrv, "mrv")
    };
    // A donated pair takes no valence, so the nitrogen keeps three H.
    assert_eq!(
        read(r#"<bond atomRefs2="a1 a2" convention="cxn:coord"/>"#),
        canonical("[NH3]->[Zn]", "smi")
    );
    // With an aromatic bond the total does not say how many H there are.
    let aromatic = r#"<cml><MDocument><MChemicalStruct><molecule><atomArray>
<atom id="a1" elementType="C" mrvValence="4"/><atom id="a2" elementType="C"/>
</atomArray><bondArray><bond atomRefs2="a1 a2" order="A"/></bondArray>
</molecule></MChemicalStruct></MDocument></cml>"#;
    assert!(hub_convert(aromatic, "mrv", "smi", &HubOptions::default()).is_ok());
}
