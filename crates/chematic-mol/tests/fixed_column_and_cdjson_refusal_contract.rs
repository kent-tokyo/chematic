//! Field refusals in GRO, GROMOS96 and ChemDraw JSON readers and writers:
//! malformed decimals, exponents, separators, identity prefixes, field
//! counts, TIMESTEP/frame sequencing and unrepresentable graphs.

use chematic_mol::{
    Gromos96LengthUnit, Gromos96ParseLimits, parse_gro, parse_gromos96, parse_gromos96_with_limits,
};

fn gro(numbers: &str) -> String {
    format!(
        "t\n1\n{:5}{:<5}{:>5}{:5}{numbers}\n1 1 1\n",
        1, "SOL", "OW", 1
    )
}

#[test]
fn malformed_gro_coordinates_are_refused() {
    for numbers in [
        "   0126   1.624   1.679",
        "  -x.126   1.624   1.679",
        "   0.126   1.624   1.679  0.1000  0.2000 -0.3000",
        "   0.126   1.624   1.679  0.1000  0.2000  0300000",
    ] {
        let text = gro(numbers);
        let result = parse_gro(&text);
        if numbers.contains("-0.3000") {
            assert!(result.is_ok(), "{numbers}: {result:?}");
        } else {
            assert!(result.is_err(), "{numbers}");
        }
    }
}

fn g96(block: &str, rows: &[&str]) -> String {
    format!(
        "TITLE\nt\nEND\n{block}\n{}\nEND\nBOX\n              2              4              8\nEND\n",
        rows.join("\n")
    )
}

fn refused(text: &str, expected: &str) {
    let err = parse_gromos96(text).expect_err(expected).to_string();
    assert!(err.contains(expected), "{expected}: {err}");
}

#[test]
fn malformed_gromos96_fields_are_refused() {
    refused(
        &g96(
            "POSITIONRED",
            &["          1.0e+            .25             .5"],
        ),
        "invalid exponent",
    );
    refused(
        &g96(
            "POSITION",
            &["    1XMOL   C          1           .125            .25             .5"],
        ),
        "identity prefix",
    );
    refused(
        &g96(
            "POSITIONRED",
            &["x           .125            .25              .5 "],
        ),
        "separator",
    );
    let non_ascii_box = "TITLE\nt\nEND\nPOSITIONRED\n           .125            .25             .5\nEND\nBOX\n            é2              4              8\nEND\n";
    refused(non_ascii_box, "15-column");
}

#[test]
fn gromos96_timestep_and_frame_sequencing_is_checked() {
    let step = "TIMESTEP\n              1           0.01\nEND\n";
    let pos = "POSITIONRED\n           .125            .25             .5\nEND\n";
    refused(
        &format!("TITLE\nt\nEND\n{step}{step}{pos}"),
        "TIMESTEP without positions",
    );
    let limits = Gromos96ParseLimits {
        max_frames: 1,
        ..Default::default()
    };
    let err = parse_gromos96_with_limits(
        &format!("TITLE\nt\nEND\n{pos}{pos}"),
        Gromos96LengthUnit::Nm,
        &limits,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("frame limit"), "{err}");
}

#[test]
fn malformed_cdjson_documents_are_refused() {
    use chematic_mol::parse_cdjson;
    for doc in [
        r#"{"m":[{"a":{"x":0},"b":[]}]}"#,
        r#"{"m":[{"a":[{"x":0,"y":0,"i":""}],"b":[]}]}"#,
        r#"{"m":[{"a":[{"x":0,"y":0,"l":6}],"b":[]}]}"#,
        r#"{"m":[{"a":[{"x":0,"y":0},{"x":1,"y":0}],"b":[{"b":0,"e":1,"s":"wedge"}]}]}"#,
    ] {
        assert!(parse_cdjson(doc).is_err(), "{doc}");
    }
}

#[test]
fn cdjson_graph_writer_refuses_unrepresentable_graphs() {
    use chematic_mol::write_cdjson_graph;
    let write = |smiles: &str| {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let coords = vec![[0.0; 3]; mol.atom_count()];
        write_cdjson_graph(&mol, &coords)
    };
    assert!(write("[0C]").is_err());
    assert!(write("F/C=C/F").is_err());
    let triple = write("C#C").unwrap();
    assert!(triple.contains(r#""o":3"#), "{triple}");
}
