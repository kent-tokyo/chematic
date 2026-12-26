//! Stereo through the 2D drawing formats (CML, MRV, KET). Our own molecules.

use super::*;

fn o() -> HubOptions {
    HubOptions::default()
}

fn can_of(id: &str, text: &str) -> String {
    let s = hub_read(id, text, &o()).unwrap_or_else(|e| panic!("{id}: {e}\n{text}"));
    hub_write("can", &s, &o())
        .unwrap()
        .split('\t')
        .next()
        .unwrap()
        .trim()
        .to_string()
}

fn round_trip(id: &str, smiles: &str) -> (String, String) {
    let s = hub_read("smi", &format!("{smiles} x\n"), &o()).unwrap();
    let text = hub_write(id, &s, &o()).unwrap();
    (can_of(id, &text), text)
}

const STEREO: [&str; 11] = [
    "C[C@H](N)C(=O)O",
    "C[C@@H](N)C(=O)O",
    "F[C@](Cl)(Br)I",
    "[C@@H](F)(Cl)Br",
    "C/C=C/C",
    r"C/C=C\C",
    r"F/C=C/C=C\F",
    "C1CC[C@H]2CCCC[C@@H]2C1",
    "C[S@](=O)CC",
    "C[S@@](=O)c1ccccc1",
    "C[S@+]([O-])CC",
];

#[test]
fn drawing_formats_keep_tetrahedral_and_double_bond_stereo() {
    for id in ["cml", "mrv", "ket"] {
        for smiles in STEREO {
            let want = can_of("smi", &format!("{smiles}\n"));
            let (got, text) = round_trip(id, smiles);
            assert_eq!(got, want, "{id} {smiles}\n{text}");
        }
    }
}

#[test]
fn undeclared_double_bonds_are_written_either() {
    let (got, text) = round_trip("mrv", "CC=CC");
    assert!(text.contains(r#"conventionValue="3""#), "{text}");
    assert_eq!(got, "C(=CC)C");
    let (got, text) = round_trip("ket", "CC=CC");
    assert!(text.contains(r#""stereo":3"#), "{text}");
    assert_eq!(got, "C(=CC)C");
    // KET in a document root, as Ketcher saves it.
    let root = format!(
        r#"{{"root":{{"nodes":[{{"$ref":"mol0"}}]}},"mol0":{}}}"#,
        text.trim()
    );
    let wrapped = hub_read("ket", &root, &o());
    if let Ok(v) = wrapped {
        assert!(
            v[0].molecule
                .as_ref()
                .unwrap()
                .bond_stereo_is_unspecified(chematic_core::BondIdx(1))
        );
    }
}

#[test]
fn cml_stereo_follows_open_babel() {
    let (_, text) = round_trip("cml", "C[C@@H](N)C(=O)O");
    assert!(
        text.contains(r#"<atomParity atomRefs4="a1 a2 a3 a4">1</atomParity>"#),
        "{text}"
    );
    // SMILES has no coordinates: none are written, the parity carries it.
    assert!(!text.contains("x2="), "{text}");
    // A drawing keeps its coordinates and gets a wedge as well.
    let drawn = hub_convert("C[C@@H](N)C(=O)O\n", "smi", "sdf", &o()).unwrap();
    let text = hub_convert(&drawn, "sdf", "cml", &o()).unwrap();
    assert!(
        text.contains("<bondStereo>") && text.contains("atomParity"),
        "wedge for a drawing:\n{text}"
    );
    let (_, text) = round_trip("cml", r"C/C=C\C");
    assert!(
        text.contains(r#"<bondStereo atomRefs4="a1 a2 a3 a4">C</bondStereo>"#),
        "{text}"
    );
    // 3D: parity, no wedges.
    let xyz = "5\nCHFClBr\nC 0 0 0\nH 0 0 1.09\nF 1.03 0 -0.36\nCl -0.52 0.89 -0.36\nBr -0.52 -0.89 -0.36\n";
    let s = hub_read("xyz", xyz, &o()).unwrap();
    let text = hub_write("cml", &s, &o()).unwrap();
    assert!(
        text.contains("atomParity") && !text.contains("<bondStereo>"),
        "{text}"
    );
}

#[test]
fn cml_stereo_marks_that_do_not_fit_are_ignored() {
    let doc = |body: &str| {
        format!(
            r#"<molecule xmlns="http://www.xml-cml.org/schema"><atomArray>
<atom id="a1" elementType="C" hydrogenCount="3"/>
<atom id="a2" elementType="C" hydrogenCount="1">{body}</atom>
<atom id="a3" elementType="N" hydrogenCount="2"/>
<atom id="a4" elementType="C" hydrogenCount="3"/>
<atom id="a5" elementType="C" hydrogenCount="1"/>
<atom id="a6" elementType="C" hydrogenCount="3"/>
</atomArray><bondArray>
<bond atomRefs2="a1 a2" order="1"/><bond atomRefs2="a2 a3" order="1"/>
<bond atomRefs2="a2 a4" order="1"/><bond atomRefs2="a4 a5" order="2"/>
<bond atomRefs2="a5 a6" order="1"><bondStereo atomRefs4="a2 a4 a5 a6">T</bondStereo></bond>
</bondArray></molecule>"#
        )
    };
    let good = can_of(
        "cml",
        &doc(r#"<atomParity atomRefs4="a1 a2 a3 a4">-1</atomParity>"#),
    );
    assert!(good.contains('@') && good.contains('/'), "{good}");
    for bad in [
        r#"<atomParity atomRefs4="a1 a2 a3 a4">0</atomParity>"#,
        r#"<atomParity atomRefs4="a1 a2 a3 a5">1</atomParity>"#,
        r#"<atomParity atomRefs4="a1 a2 a3 zz">1</atomParity>"#,
        r#"<atomParity atomRefs4="a1 a2 a3">1</atomParity>"#,
        r#"<atomParity atomRefs4="a1 a1 a3 a4">1</atomParity>"#,
        r#"<atomParity atomRefs4='a1 a2 a3 a4'>x</atomParity>"#,
    ] {
        let got = can_of("cml", &doc(bad));
        assert!(!got.contains('@'), "{bad}: {got}");
    }
    // C/T on a bond that is not double, or between atoms that are not bonded.
    let ct = |refs: &str| {
        can_of(
            "cml",
            &format!(
                r#"<molecule><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="C"/><atom id="a3" elementType="C"/><atom id="a4" elementType="C"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/><bond atomRefs2="a2 a3" order="1"><bondStereo atomRefs4="{refs}">C</bondStereo></bond><bond atomRefs2="a3 a4" order="1"/></bondArray></molecule>"#
            ),
        )
    };
    assert!(!ct("a1 a2 a3 a4").contains('/'));
    assert!(!ct("a1 a3 a2 a4").contains('/'));
}

#[test]
fn cml_stereo_from_frames_drawings_and_lone_pairs() {
    use chematic_core::{Atom, Chirality, Element, MoleculeBuilder};
    // A centre with no stored neighbour order (a builder molecule).
    let mut b = MoleculeBuilder::new();
    let mut c = Atom::new(Element::C);
    c.hydrogen_count = Some(1);
    c.chirality = Chirality::Clockwise;
    let c = b.add_atom(c);
    for e in [Element::F, Element::CL, Element::BR] {
        let x = b.add_atom(Atom::new(e));
        b.add_bond(c, x, chematic_core::BondOrder::Single).unwrap();
    }
    let s = HubStructure::from_molecule(b.build(), None, String::new());
    let text = hub_write("cml", &[s], &o()).unwrap();
    assert!(text.contains(r#"atomRefs4="a1 a2 a3 a4">1<"#), "{text}");
    // Allene axial stereo has no CML atom parity.
    let (_, text) = round_trip("cml", "CC=[C@]=CC");
    assert!(!text.contains("atomParity"), "{text}");
    // Wedges for 2D coordinates read from a file are added, the
    // coordinates kept.
    let sdf = hub_write(
        "sdf",
        &hub_read("smi", "C[C@@H](N)O\n", &o()).unwrap(),
        &o(),
    )
    .unwrap();
    let s = hub_read("sdf", &sdf, &o()).unwrap();
    let text = hub_write("cml", &s, &o()).unwrap();
    assert!(
        text.contains("<bondStereo>") && text.contains("atomParity"),
        "{text}"
    );
    assert_eq!(can_of("cml", &text), can_of("smi", "C[C@@H](N)O\n"));
    // A lone pair given first, as the centre's own id.
    let sulfoxide = |refs: &str| {
        can_of(
            "cml",
            &format!(
                r#"<molecule><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="S" hydrogenCount="0"><atomParity atomRefs4="{refs}">1</atomParity></atom><atom id="a3" elementType="O"/><atom id="a4" elementType="C"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/><bond atomRefs2="a2 a3" order="2"/><bond atomRefs2="a2 a4" order="1"/></bondArray></molecule>"#
            ),
        )
    };
    // (S, C, O, C') clockwise is (C, S, C', O) clockwise.
    assert_eq!(sulfoxide("a2 a1 a3 a4"), sulfoxide("a1 a2 a4 a3"));
    assert!(sulfoxide("a2 a1 a3 a4").contains('@'));
}

#[test]
fn cml_conjugated_cis_trans_in_any_order_and_odd_attributes() {
    // The second double bond's mark comes first in the file.
    let doc = r#"<molecule><atomArray><atom id="a1" elementType="F"/><atom id="a2" elementType="C"/><atom id="a3" elementType="C"/><atom id="a4" elementType="C"/><atom id="a5" elementType="C"/><atom id="a6" elementType="F"/></atomArray><bondArray>
<bond atomRefs2="a4 a5" order="2"><bondStereo atomRefs4="a3 a4 a5 a6">C</bondStereo></bond>
<bond atomRefs2="a1 a2" order="1"/>
<bond atomRefs2="a2 a3" order="2"><bondStereo atomRefs4="a1 a2 a3 a4">T</bondStereo></bond>
<bond atomRefs2="a3 a4" order="1"/><bond atomRefs2="a5 a6" order="1"/></bondArray></molecule>"#;
    assert_eq!(can_of("cml", doc), can_of("smi", "F/C=C/C=C\\F\n"));
    for tag in [
        r#"<atomParity xatomRefs4="a1 a2 a3 a4">1</atomParity>"#,
        r#"<atomParity atomRefs4 x="a1 a2 a3 a4">1</atomParity>"#,
        "<atomParity atomRefs4=a1>1</atomParity>",
    ] {
        let text = format!(
            r#"<molecule><atomArray><atom id="a1" elementType="C"/><atom id="a2" elementType="C" hydrogenCount="1">{tag}</atom><atom id="a3" elementType="N"/><atom id="a4" elementType="O"/></atomArray><bondArray><bond atomRefs2="a1 a2" order="1"/><bond atomRefs2="a2 a3" order="1"/><bond atomRefs2="a2 a4" order="1"/></bondArray></molecule>"#
        );
        assert!(!can_of("cml", &text).contains('@'), "{tag}");
    }
}

/// A 3D molfile with every hydrogen states E/Z on an H bond as often as on a
/// heavy one; the marker has to survive hydrogen removal, also beside a wedge.
#[test]
fn removing_hydrogens_keeps_the_e_z_of_a_3d_molfile() {
    for (molfile, smiles) in [
        (
            include_str!("../../tests/data/hub/explicit_h_alkene_3d.mol"),
            "C/C=C/[C@](C)(O)[C@H](O)C",
        ),
        (
            include_str!("../../tests/data/hub/spiro_explicit_h_alkene_3d.mol"),
            "C/C=C/[C@]12NCN[C@@]1(C)CCN2C",
        ),
    ] {
        let want = can_of("smi", smiles);
        for to in ["mol", "cdxml"] {
            let text = hub_convert(molfile, "mol", to, &o()).unwrap();
            assert_eq!(can_of(to, &text), want, "{to}");
        }
        assert_eq!(can_of("mol", molfile), want);
    }
}

/// Bond tables without charges and without hydrogen atoms: valence gives the
/// hydrogens, the onium and anion charges come back.
#[test]
fn bond_tables_without_charges_or_hydrogens_read_the_molecule() {
    for smiles in [
        "Cc1ccc([N+](=O)[O-])cc1",
        "CC(=O)Nc1ccccc1O",
        "C[Si](C)(C)c1ccccc1",
        "[C-]#[N+]c1ccccc1",
        "C/C=C/c1ccccc1",
    ] {
        let want = can_of("smi", smiles);
        let drawing = hub_convert(smiles, "smi", "mol", &o()).unwrap();
        for to in ["alc", "hin", "gpr", "crk3d", "pcm", "mmd", "bgf", "cdjson"] {
            let text = hub_convert(&drawing, "mol", to, &o()).unwrap();
            assert_eq!(can_of(to, &text), want, "{to} {smiles}");
        }
    }
    let amide = "CC([SiH](C)C)[N-][S+](c1ccccc1)c1ccccc1";
    let want = can_of("smi", amide);
    let drawing = hub_convert(amide, "smi", "mol", &o()).unwrap();
    let text = hub_convert(&drawing, "mol", "cjson", &o()).unwrap();
    assert_eq!(can_of("cjson", &text), want);
}

/// Coordinate-only formats keep the stereocentres of a cage, as the molfile
/// reader does.
#[test]
fn coordinate_formats_keep_cage_stereocentres() {
    let molfile = include_str!("../../tests/data/hub/cage_3d.mol");
    let want = can_of("mol", molfile);
    assert!(want.contains('@'), "{want}");
    for to in ["xyz", "cif", "gjf"] {
        let text = hub_convert(molfile, "mol", to, &o()).unwrap();
        assert_eq!(can_of(to, &text), want, "{to}");
    }
}
