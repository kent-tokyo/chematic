//! ZINDO input, InChI comparison, surfaces and depictions.

use chematic_core::Element;

use super::*;

fn water() -> HubStructure {
    HubStructure::from_atoms(
        &[Element::O, Element::H, Element::H],
        vec![[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
        "water",
    )
}

fn write(id: &str, all: &[HubStructure]) -> String {
    hub_write(id, all, &HubOptions::default()).expect(id)
}

fn smiles(s: &str) -> Vec<HubStructure> {
    hub_read("smi", s, &HubOptions::default()).unwrap()
}

#[test]
fn zindo_deck_counts_valence_electrons() {
    let deck = write("zin", &[water()]);
    assert!(deck.contains(" SCFTYP       ROHF"), "{deck}");
    assert!(deck.contains(" FOP(1) =   7  1.000000"), "{deck}");
    assert!(
        deck.contains("NEL           8   MULT           1"),
        "{deck}"
    );
    assert!(deck.contains(" DYNAL(1) =     0    2    1    0    0 1200   29"));
    assert!(deck.contains("  0.000000  0.000000  0.000000    8\n"));
    assert!(deck.contains("    1    4    4    5\n\n $END"), "{deck}");

    // Iron counts its 3d and 4s electrons, iodine and lead their s and p.
    let metals = HubStructure::from_atoms(
        &[
            Element::FE,
            Element::I,
            Element::PB,
            Element::HG,
            Element::U,
        ],
        vec![
            [0.0; 3],
            [3.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
            [9.0, 0.0, 0.0],
            [12.0, 0.0, 0.0],
        ],
        "",
    );
    let deck = write("zin", &[metals]);
    assert!(deck.contains("NEL          37"), "{deck}");
    assert!(deck.contains("   chematic\n"));
    assert!(deck.contains("   21   10   19   19   29\n"), "{deck}");
}

#[test]
fn zindo_deck_writes_a_closed_shell_ion_as_rhf() {
    let mut ion = HubStructure::from_atoms(
        &[Element::N, Element::H, Element::H, Element::H, Element::H],
        vec![
            [0.0; 3],
            [1.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0],
        ],
        "ammonium",
    );
    ion.charge = Some(1);
    let deck = write("zin", &[ion]);
    assert!(deck.contains(" SCFTYP        RHF"), "{deck}");
    assert!(!deck.contains("NOP"));
    assert!(
        deck.contains("    1    4    4\n   21    1    4    5   14\n"),
        "{deck}"
    );
}

#[test]
fn inchi_comparison_names_the_first_differing_layer() {
    use super::inchi::difference;
    let ethanol = "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3";
    assert_eq!(difference(ethanol, ethanol), "are identical");
    assert_eq!(
        difference(ethanol, "InChI=1S/C2H6O/c1-3-2/h1-2H3"),
        "have different connection tables"
    );
    assert_eq!(
        difference(ethanol, "InChI=1S/CH4O/c1-2/h2H,1H3"),
        "are different"
    );
    let cases = [
        (
            "InChI=1S/C3H6O/c1-3(2)4/h1-2H3",
            "InChI=1S/C3H6O/c1-3(2)4/h4H,1H2,2H3",
            "bond orders",
        ),
        (
            "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H",
            "InChI=1S/C6H6O/c7-6-4-2-1-3-5-6/h1-5,7H/p-1",
            "attached protons",
        ),
        (
            "InChI=1S/C4H12N/c1-5(2,3)4/h1-4H3/q+1",
            "InChI=1S/C4H12N/c1-5(2,3)4/h1-4H3",
            "charges",
        ),
        (
            "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+",
            "InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3-",
            "double bond",
        ),
        (
            "InChI=1S/C2H7NO/c1-2(3)4/h2,4H,3H2,1H3/t2-/m0/s1",
            "InChI=1S/C2H7NO/c1-2(3)4/h2,4H,3H2,1H3/t2-/m1/s1",
            "sp3",
        ),
        ("InChI=1S/CH4/h1H4/i1+1", "InChI=1S/CH4/h1H4", "isotopic"),
        ("InChI=1S/CH4/h1H4", "InChI=1S/CH4/h1H4/f", "are different"),
    ];
    for (a, b, words) in cases {
        assert!(difference(a, b).contains(words), "{a} {b}");
    }
}

#[test]
fn k_lists_inchis_and_compares_them_with_the_first() {
    let all = smiles("CCO a\nOCC b\nCOC c\n");
    match hub_write("k", &all, &HubOptions::default()) {
        Ok(text) => {
            let lines: Vec<&str> = text.lines().collect();
            assert!(lines[0].ends_with(" a"));
            assert_eq!(lines[2], "Molecules a and b  are identical");
            assert_eq!(
                lines[4],
                "Molecules a and c  have different connection tables"
            );
        }
        Err(e) => assert!(e.to_string().contains("native-inchi"), "{e}"),
    }
}

#[test]
fn pointcloud_points_lie_on_the_exposed_surface() {
    let text = write("pointcloud", &[water()]);
    let w = water();
    let centres = w.positions.as_ref().unwrap();
    let radii = [1.52, 1.1, 1.1];
    let points: Vec<[f64; 3]> = text
        .lines()
        .map(|l| {
            let v: Vec<f64> = l.split('\t').map(|x| x.parse().unwrap()).collect();
            [v[0], v[1], v[2]]
        })
        .collect();
    // Each sphere gets about one point per Å² before buried ones go.
    assert!(
        points.len() > 30 && points.len() < 29 + 15 + 15,
        "{}",
        points.len()
    );
    for p in points {
        let gaps: Vec<f64> = centres
            .iter()
            .zip(radii)
            .map(|(c, r)| {
                ((p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2)).sqrt() - r
            })
            .collect();
        assert!(gaps.iter().all(|g| *g > -1e-4));
        assert!(gaps.iter().any(|g| g.abs() < 1e-4));
    }
    let flat = smiles("CCO");
    assert!(hub_write("pointcloud", &flat, &HubOptions::default()).is_err());
}

#[test]
fn stl_meshes_every_atom_sphere() {
    let bytes = hub_write_bytes("stl", &[water()], &HubOptions::default()).unwrap();
    let count = u32::from_le_bytes(bytes[80..84].try_into().unwrap()) as usize;
    assert_eq!(count, 3 * 1280);
    assert_eq!(bytes.len(), 84 + 50 * count);
    assert!(bytes.starts_with(b"chematic STL"));
    let f = |k: usize| f32::from_le_bytes(bytes[k..k + 4].try_into().unwrap());
    // First facet: on the oxygen sphere, normal pointing outward.
    let (n, v) = ([f(84), f(88), f(92)], [f(96), f(100), f(104)]);
    let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    assert!((r - 1.52).abs() < 1e-5);
    assert!(n[0] * v[0] + n[1] * v[1] + n[2] * v[2] > 0.0);
    // The text API carries it as base64.
    assert!(write("stl", &[water()]).starts_with("Y2hlbWF0aWMgU1RM"));
    assert!(hub_read_bytes("stl", &bytes, &HubOptions::default()).is_err());
}

#[test]
fn png_and_paint_draw_the_depiction() {
    // Its centre is drawn with a solid wedge (a polygon).
    let one = smiles("C[C@H](N)C(=O)[O-] alanine");
    let png = hub_write_bytes("png", &one, &HubOptions::default()).unwrap();
    assert!(png.starts_with(b"\x89PNG\r\n\x1a\n"));
    let two = smiles("C\nCC\n");
    assert!(hub_write("png", &two, &HubOptions::default()).is_err());

    let paint = write("paint", &one);
    assert!(paint.starts_with("NewCanvas "), "{paint}");
    for command in [
        "DrawLine ",
        "DrawPolygon ",
        "DrawText ",
        "SetPenColor ",
        "SetFontSize ",
    ] {
        assert!(paint.contains(command), "{command}\n{paint}");
    }
    assert!(paint.contains("\"-\""), "{paint}");
    // A colour is set only when it changes.
    let lines: Vec<&str> = paint.lines().collect();
    assert!(
        lines
            .windows(2)
            .all(|w| w[0] != w[1] || !w[0].starts_with("SetPenColor"))
    );
    let converted = hub_convert_bytes(b"CCO", "smi", "png", &HubOptions::default()).unwrap();
    assert!(converted.starts_with(b"\x89PNG"));
}

#[test]
fn rinchi_orders_the_sides_and_marks_the_direction() {
    let o = HubOptions::default();
    let forward = hub_read("rsmi", "CCO.CC(=O)O>OS(=O)(=O)O>CCOC(C)=O.O", &o).unwrap();
    let back = hub_read("rsmi", "CCOC(C)=O.O>>CCO.CC(=O)O", &o).unwrap();
    match (
        hub_write("rinchi", &forward, &o),
        hub_write("rinchi", &back, &o),
    ) {
        (Ok(f), Ok(b)) => {
            assert_eq!(
                f,
                "RInChI=1.00.1S/C2H4O2/c1-2(3)4/h1H3,(H,3,4)!C2H6O/c1-2-3/h3H,2H2,1H3\
                 <>C4H8O2/c1-3-6-4(2)5/h3H2,1-2H3!H2O/h1H2<>H2O4S/c1-5(2,3)4/h(H2,1,2,3,4)/d+\n"
            );
            assert!(b.ends_with("H2O/h1H2/d-\n"), "{b}");
            assert!(!b.contains("H2O4S"));
        }
        (f, _) => assert!(f.unwrap_err().to_string().contains("native-inchi")),
    }
    assert!(hub_write("rinchi", &smiles("CCO"), &o).is_err());
}

#[test]
fn pov_scene_needs_no_include_file() {
    let scene = write("pov", &[water()]);
    assert!(!scene.contains("#include"));
    assert_eq!(scene.matches("  sphere {").count(), 3);
    // Two half-bonds per bond, each in its atom's colour.
    assert_eq!(scene.matches("  cylinder {").count(), 4);
    assert!(
        scene.contains("sphere { <0.0000, 0.0000, -0.0000>, 0.380"),
        "{scene}"
    );
    assert!(scene.contains("color rgb <1.000, 1.000, 1.000>"));
    let flat = write("pov", &smiles("C#CC=C"));
    assert!(flat.contains("1.8*BondRadius") && flat.contains("1.4*BondRadius"));
}

#[test]
fn pointcloud_buries_points_across_distant_grid_cells() {
    // A zigzag carbon chain much longer than one neighbour-search cell,
    // on both sides of the origin.
    let centres: Vec<[f64; 3]> = (0..40)
        .map(|i| {
            [
                1.25 * f64::from(i) - 25.0,
                0.9 * f64::from(i % 2),
                -0.3 * f64::from(i % 3),
            ]
        })
        .collect();
    let chain = HubStructure::from_atoms(&[Element::C; 40], centres.clone(), "chain");
    let text = write("pointcloud", &[chain]);
    assert!(text.lines().count() > 40);
    for line in text.lines() {
        let p: Vec<f64> = line.split('\t').map(|x| x.parse().unwrap()).collect();
        for c in &centres {
            let d = (0..3).map(|k| (p[k] - c[k]).powi(2)).sum::<f64>().sqrt();
            assert!(d > 1.7 - 1e-3, "buried point {line}");
        }
    }
}
