//! CML reactions, ChemDraw CT, GROMOS96 and SVG. Our own molecules; the
//! Open Babel files are ours written by Open Babel 3.1.0.

use super::*;

fn o() -> HubOptions {
    HubOptions::default()
}

fn roles(v: &[HubStructure]) -> Vec<&str> {
    v.iter()
        .map(|s| s.property("reaction_role").unwrap())
        .collect()
}

#[test]
fn cml_reactions_from_open_babel_and_inline_molecules() {
    let ob = include_str!("../../tests/data/hub/ester.ob.cmlr");
    let v = hub_read("cmlr", ob, &o()).unwrap();
    assert_eq!(roles(&v), ["reactant", "reactant", "product"]);
    assert_eq!(v[0].property("reaction_title"), Some("ester"));
    assert_eq!(
        hub_write("rsmi", &v, &o()).unwrap(),
        "CC(=O)O.OCC>>CC(=O)OCC\tester\n"
    );
    assert_eq!(hub_detect_format(None, ob), Some("cmlr"));
    // Inline molecules, a spectator, a title attribute.
    let inline = r#"<cml xmlns="http://www.xml-cml.org/schema">
<reaction title="two steps"><reactantList><reactant>
<molecule id="x"><atomArray><atom id="a1" elementType="O"/></atomArray></molecule>
</reactant></reactantList>
<spectatorList><spectator><molecule><atomArray><atom id="a1" elementType="Na" formalCharge="1"/></atomArray></molecule></spectator></spectatorList>
<productList><product><molecule ref="x"/></product></productList>
</reaction></cml>"#;
    let v = hub_read("cmlr", inline, &o()).unwrap();
    assert_eq!(roles(&v), ["reactant", "agent", "product"]);
    assert_eq!(
        hub_write("rsmi", &v, &o()).unwrap(),
        "O>[Na+]>O\ttwo steps\n"
    );
    for bad in [
        "<cml><molecule id=\"m\"/></cml>",
        "<cml><reaction><reactantList><reactant><molecule ref=\"nope\"/></reactant></reactantList></reaction></cml>",
    ] {
        assert!(hub_read("cmlr", bad, &o()).is_err(), "{bad}");
    }
}

#[test]
fn cml_reactions_round_trip_with_maps_agents_and_stereo() {
    let rsmi = "[CH3:1]/[CH:2]=[CH:3]/[C:4](=[O:5])[OH:6].[OH:7][CH3:8]>[H+]>[CH3:1]/[CH:2]=[CH:3]/[C:4](=[O:5])[O:7][CH3:8] two words\nCC=O>>CCO\n";
    let v = hub_read("rsmi", rsmi, &o()).unwrap();
    let cmlr = hub_write("cmlr", &v, &o()).unwrap();
    assert!(cmlr.contains("mrvMap=\"1\""), "{cmlr}");
    assert!(
        cmlr.contains("<reaction id=\"r1\" title=\"two words\">"),
        "{cmlr}"
    );
    assert!(cmlr.contains("<spectatorList>"), "{cmlr}");
    // No coordinates in, none out: an undeclared C=C stays undeclared.
    assert!(!cmlr.contains("x2="), "{cmlr}");
    let back = hub_read("cmlr", &cmlr, &o()).unwrap();
    assert_eq!(roles(&back), roles(&v));
    assert_eq!(back[0].property("reaction_title"), Some("two words"));
    assert_eq!(back[5].property("reaction_title"), None);
    assert_eq!(
        hub_write("can", &back, &o()).unwrap(),
        hub_write("can", &v, &o()).unwrap()
    );
    assert!(hub_write("cmlr", &hub_read("smi", "C\n", &o()).unwrap(), &o()).is_err());
}

#[test]
fn cml_cis_trans_on_conjugated_double_bonds() {
    // Two double bonds joined by a single bond whose marks both depend on.
    for smiles in ["C/C(F)=C(C)/C=C/C", "C/C(F)=C(C)\\C=C\\C", "F/C=C/C=C\\Cl"] {
        let v = hub_read("smi", &format!("{smiles}\n"), &o()).unwrap();
        let cml = hub_write("cml", &v, &o()).unwrap();
        let back = hub_read("cml", &cml, &o()).unwrap();
        assert_eq!(
            hub_write("can", &back, &o()).unwrap(),
            hub_write("can", &v, &o()).unwrap(),
            "{smiles}\n{cml}"
        );
    }
}

#[test]
fn chemdraw_connection_tables() {
    let v = hub_read("smi", "C[N+](=O)[O-].C/C=C/C\n", &o()).unwrap();
    let ct = hub_write("ct", &v, &o()).unwrap();
    let back = hub_read("ct", &ct, &o()).unwrap();
    // The table has no charges: a nitro group's are implied by its bonds.
    assert_eq!(
        hub_write("can", &back, &o()).unwrap(),
        hub_write("can", &v, &o()).unwrap()
    );
    assert!(back[0].two_dimensional);
    // Sulfoxides, N-oxides and azides likewise.
    let charged = "C[S+]([O-])C.C[N+](C)(C)[O-].CN=[N+]=[N-]\n";
    let v = hub_read("smi", charged, &o()).unwrap();
    let back = hub_read("ct", &hub_write("ct", &v, &o()).unwrap(), &o()).unwrap();
    assert_eq!(
        hub_write("can", &back, &o()).unwrap(),
        hub_write("can", &v, &o()).unwrap()
    );
    // Atom numbers past 99 run into each other in 3-character columns.
    let mut big = String::from("chain\n101100\n");
    for k in 0..101 {
        big.push_str(&format!(
            "{:10.4}{:10.4}{:10.4} C\n",
            k as f64 * 1.5,
            0.0,
            0.0
        ));
    }
    for k in 1..=100 {
        big.push_str(&format!("{k:3}{:3}  1  1\n", k + 1));
    }
    let chain = hub_read("ct", &big, &o()).unwrap();
    assert_eq!(chain[0].molecule.as_ref().unwrap().bond_count(), 100);
    for bad in [
        "",
        "t\n",
        "t\nx 0\n",
        "t\n1 0\n",
        "t\n1 0\n0 0 0\n",
        "t\n1 0\n0 0 0 Qq\n",
        "t\n1 0\nx 0 0 C\n",
        "t\n2 1\n0 0 0 C\n1 0 0 C\n",
        "t\n2 1\n0 0 0 C\n1 0 0 C\n1 3 1 1\n",
        "t\n2 1\n0 0 0 C\n1 0 0 C\n1 2 7 7\n",
        "t\n1 1\n0 0 0 C\n1 1 1 1\n",
        "t\n2 2\n0 0 0 C\n1 0 0 C\n1 2 1 1\n2 1 1 1\n",
    ] {
        assert!(hub_read("ct", bad, &o()).is_err(), "{bad:?}");
    }
    // A triple bond in 3D: no drawing, so no E/Z from the geometry.
    let v = hub_read(
        "ct",
        "hcn\n3 2\n0 0 0 H\n1.06 0 0.1 C\n2.2 0 0.2 N\n1 2 1 1\n2 3 3 3\n",
        &o(),
    )
    .unwrap();
    assert!(!v[0].two_dimensional);
    assert_eq!(
        hub_write("smi", &v, &o())
            .unwrap()
            .split_whitespace()
            .next(),
        Some("C#N")
    );
}

#[test]
fn gromos96_in_nanometres() {
    let sdf = include_str!("../../tests/data/hub/ma.sdf");
    let mut v = hub_read("sdf", sdf, &o()).unwrap();
    v[0].cell = Some([[30.0, 0.0, 0.0], [0.0, 31.0, 0.0], [0.0, 0.0, 32.0]]);
    let g96 = hub_write("gr96", &v, &o()).unwrap();
    assert!(g96.contains("    0.102920000"), "{g96}");
    assert!(g96.contains("BOX\n    3.000000000    3.100000000    3.200000000\nEND"));
    let back = hub_read("gr96", &g96, &o()).unwrap();
    assert_eq!(back[0].title, "methyl acrylate");
    assert_eq!(back[0].cell.unwrap()[1][1], 31.0);
    let (p, q) = (
        v[0].positions.as_ref().unwrap(),
        back[0].positions.as_ref().unwrap(),
    );
    assert!(
        p.iter()
            .zip(q)
            .all(|(a, b)| (0..3).all(|k| (a[k] - b[k]).abs() < 1e-6))
    );
    assert_eq!(hub_format("g96").map(|f| f.id), Some("gr96"));
    // Two frames, GROMACS-style names, comments.
    let frames = "TITLE\nwater\nEND\nPOSITION\n# c\n    1 SOL   OW         1    0.1 0.2 0.3\n    1 SOL   HW1        2    0.2 0.2 0.3\nEND\nPOSITION\n    1 SOL   OW         1    0.1 0.2 0.3\n    1 SOL   HW1        2    0.2 0.2 0.3\nEND\n";
    let w = hub_read("gr96", frames, &o()).unwrap();
    assert_eq!(w.len(), 2);
    assert_eq!(w[1].atomic_numbers, [8, 1]);
    for bad in [
        "TITLE\nx\nEND\n",
        "POSITION\n 1 A\nEND\n",
        "POSITION\n 1 A Qq 1 0 0 0\nEND\n",
        "POSITION\n 1 A C 1 0 x 0\nEND\n",
        "POSITION\n 1 A C 1 0 0 0\nEND\nBOX\nx\nEND\n",
    ] {
        assert!(hub_read("gr96", bad, &o()).is_err(), "{bad:?}");
    }
}

#[test]
fn svg_depictions() {
    let one = hub_read("smi", "C[C@H](N)C(=O)O\n", &o()).unwrap();
    let svg = hub_write("svg", &one, &o()).unwrap();
    assert!(svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>"));
    let many = hub_read("smi", "CCO\nc1ccccc1\nC/C=C/C\n", &o()).unwrap();
    let grid = hub_write("svg", &many, &o()).unwrap();
    assert!(grid.matches("<svg").count() >= 1, "{grid}");
    let reaction = hub_read("rsmi", "CC(=O)O.OCC>>CC(=O)OCC\n", &o()).unwrap();
    let scheme = hub_write("svg", &reaction, &o()).unwrap();
    assert!(scheme.contains("arrowhead"), "{scheme}");
    // A drawing keeps its own coordinates; a 3D structure is laid out.
    let sdf = include_str!("../../tests/data/hub/ma.sdf");
    assert!(
        hub_convert(sdf, "sdf", "svg", &o())
            .unwrap()
            .starts_with("<svg")
    );
    let drawn = hub_convert("CC(O)C\n", "smi", "sdf", &o()).unwrap();
    assert!(
        hub_convert(&drawn, "sdf", "svg", &o())
            .unwrap()
            .starts_with("<svg")
    );
}

#[test]
fn cml_reaction_attributes_nesting_and_titles() {
    // `xid=` and `idx` are not the `id` attribute; the title comes from the
    // later single-quoted id. A molecule outside the role lists is ignored.
    let text = r#"<cml xmlns="http://www.xml-cml.org/schema">
<reaction idx xid="no" id='r9'>
<molecule><atomArray><atom id="a1" elementType="N"/></atomArray></molecule>
<reactantList><reactant><molecule><atomArray><atom id="a1" elementType="O"/></atomArray></molecule></reactant></reactantList>
<productList><product><molecule><atomArray><atom id="a1" elementType="S"/></atomArray></molecule></product></productList>
</reaction></cml>"#;
    let v = hub_read("cmlr", text, &o()).unwrap();
    assert_eq!(roles(&v), ["reactant", "product"]);
    assert_eq!(v[0].property("reaction_title"), Some("r9"));
    // An unquoted id gives no title.
    let unquoted = text.replace("idx xid=\"no\" id='r9'", "id=r9");
    let v = hub_read("cmlr", &unquoted, &o()).unwrap();
    assert_ne!(v[0].property("reaction_title"), Some("r9"));
    // A component molecule holding two molecules is refused.
    let nested = r#"<cml xmlns="http://www.xml-cml.org/schema">
<reaction><reactantList><reactant><molecule id="outer">
<molecule><atomArray><atom id="a1" elementType="O"/></atomArray></molecule>
<molecule><atomArray><atom id="a1" elementType="N"/></atomArray></molecule>
</molecule></reactant></reactantList></reaction></cml>"#;
    assert!(hub_read("cmlr", nested, &o()).is_err());
    // A title that is a valid XML name is written as the id.
    let v = hub_read("rsmi", "CC>>CC step_1\n", &o()).unwrap();
    let cmlr = hub_write("cmlr", &v, &o()).unwrap();
    assert!(cmlr.contains("<reaction id=\"step_1\">"), "{cmlr}");
}
