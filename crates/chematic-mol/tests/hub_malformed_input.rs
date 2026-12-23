//! Malformed hub input is returned as a value or an error.

use chematic_mol::hub::{HubOptions, hub_read_bytes};

fn is_err(format: &str, text: &str) -> bool {
    hub_read_bytes(format, text.as_bytes(), &HubOptions::default()).is_err()
}

#[test]
fn declared_counts_beyond_the_file_are_errors() {
    let vasp = "t\n1.0\n10 0 0\n0 10 0\n0 0 10\nC\n999999999999\nDirect\n0 0 0\n";
    assert!(is_err("vasp", vasp));
    let vasp = "t\n1.0\n10 0 0\n0 10 0\n0 0 10\nC O\n18446744073709551615 2\nDirect\n0 0 0\n";
    assert!(is_err("vasp", vasp));
    assert!(is_err("ct", "t\n 99999999999999 0 1 extra\n"));
    for body in [
        "natom 100000000\n znucl 1",
        "ndtset 900000000000\n natom 1\n znucl 1",
        "natom 1\n znucl 1\n typat 900000000000*1",
    ] {
        let text = format!(" -outvars: echo values of preprocessed input variables\n  {body}\n");
        assert!(is_err("abinit", &text), "{body}");
    }
}

#[test]
fn cut_characters_and_unexpected_shapes_do_not_panic() {
    for (format, text) in [
        ("ins", "TITL t\nabc\u{3042}def 1 2 3\n"),
        ("cdjson", "18446744073709551615"),
        ("cdjson", "[1]"),
        ("cdjson", r#"{"m":[1]}"#),
        (
            "orcainp",
            "%pal nprocs 4\u{2028}end\n* xyz 0 1\nH 0 0 0\n*\n",
        ),
        (
            "nwo",
            "Northwest Computational Chemistry Package (NWChem) 7.0.0\n\
             open shells     =     4294967295\n",
        ),
    ] {
        let _ = hub_read_bytes(format, text.as_bytes(), &HubOptions::default());
    }
    let _ = chematic_mol::nwchem_tag_element("a\u{3042}");
}
