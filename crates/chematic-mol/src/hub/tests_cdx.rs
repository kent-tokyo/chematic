//! ChemDraw CDX through the hub.

use super::*;

fn smiles(s: &HubStructure) -> String {
    let can = hub_write("can", std::slice::from_ref(s), &HubOptions::default()).expect("can");
    can.split_whitespace()
        .next()
        .unwrap_or_default()
        .to_string()
}

fn read_smi(text: &str) -> Vec<HubStructure> {
    hub_read("smi", text, &HubOptions::default()).expect("smiles")
}

#[test]
fn cdx_round_trips_through_bytes() {
    let o = HubOptions::default();
    for smi in [
        "C[C@H](N)C(=O)[O-].[NH4+]",
        "C/C=C/c1ccccc1",
        "[13CH3]C#N",
        "O=C1CC[C@@H](C)CC1",
    ] {
        let s = read_smi(smi);
        let bytes = hub_write_bytes("cdx", &s, &o).expect("write cdx");
        assert!(bytes.starts_with(b"VjCD0100"));
        let back = hub_read_bytes("cdx", &bytes, &o).expect("read cdx");
        assert_eq!(back.len(), 1, "{smi}");
        assert_eq!(smiles(&back[0]), smiles(&s[0]), "{smi}");
        // The text API carries the same bytes as base64.
        let text = hub_write("cdx", &s, &o).expect("base64");
        assert_eq!(cdx::base64_decode(&text).expect("decode"), bytes);
        assert_eq!(
            smiles(&hub_read("cdx", &text, &o).expect("text")[0]),
            smiles(&s[0])
        );
        let converted = hub_convert_bytes(&bytes, "cdx", "smi", &o).expect("convert");
        assert!(!converted.is_empty());
    }
}

/// A CDX file built by hand, the way ChemDraw writes one.
struct Cdx(Vec<u8>);

impl Cdx {
    /// Old-style header: the document object is implicit.
    fn new() -> Self {
        let mut b = b"VjCD0100".to_vec();
        b.extend_from_slice(&[4, 3, 2, 1]);
        b.extend_from_slice(&[0; 16]);
        Cdx(b)
    }
    fn obj(mut self, tag: u16, id: u32) -> Self {
        self.0.extend_from_slice(&tag.to_le_bytes());
        self.0.extend_from_slice(&id.to_le_bytes());
        self
    }
    fn prop(mut self, tag: u16, data: &[u8]) -> Self {
        self.0.extend_from_slice(&tag.to_le_bytes());
        self.0.extend_from_slice(&(data.len() as u16).to_le_bytes());
        self.0.extend_from_slice(data);
        self
    }
    /// A property with the long (u32) length form.
    fn long_prop(mut self, tag: u16, data: &[u8]) -> Self {
        self.0.extend_from_slice(&tag.to_le_bytes());
        self.0.extend_from_slice(&0xFFFFu16.to_le_bytes());
        self.0.extend_from_slice(&(data.len() as u32).to_le_bytes());
        self.0.extend_from_slice(data);
        self
    }
    fn end(mut self) -> Self {
        self.0.extend_from_slice(&[0, 0]);
        self
    }
    fn node(self, id: u32, x: i32, y: i32) -> Self {
        let p = [(y << 16).to_le_bytes(), (x << 16).to_le_bytes()].concat();
        self.obj(0x8004, id).prop(0x0200, &p)
    }
    fn bond(self, id: u32, b: u32, e: u32, order: u16) -> Self {
        self.obj(0x8005, id)
            .prop(0x0604, &b.to_le_bytes())
            .prop(0x0605, &e.to_le_bytes())
            .prop(0x0600, &order.to_le_bytes())
    }
}

fn label(text: &str) -> Vec<u8> {
    // One style run (10 bytes), then the characters.
    let mut v = 1u16.to_le_bytes().to_vec();
    v.extend_from_slice(&[0; 10]);
    v.extend_from_slice(text.as_bytes());
    v
}

/// Acetate with a 13C methyl, drawn with a text label and a graphic,
/// written as ChemDraw does.
fn acetate() -> Vec<u8> {
    Cdx::new()
        .prop(0x0003, &label("ChemDraw"))
        .obj(0x8001, 1) // page
        .obj(0x8007, 90) // graphic: skipped with its children
        .prop(0x0204, &[0; 16])
        .obj(0x8004, 91)
        .end()
        .end()
        .obj(0x8003, 2) // fragment
        .node(3, 10, 10)
        .prop(0x0402, &6u16.to_le_bytes())
        .prop(0x0420, &13i16.to_le_bytes())
        .prop(0x042b, &3u16.to_le_bytes())
        .end()
        .node(4, 24, 10)
        .end()
        .node(5, 31, 0)
        .prop(0x0402, &8u16.to_le_bytes())
        .end()
        .node(6, 31, 20)
        .prop(0x0400, &1u16.to_le_bytes())
        .prop(0x0402, &8u16.to_le_bytes())
        .prop(0x0421, &[0xFF])
        .long_prop(0x0437, &[1])
        .obj(0x8006, 7)
        .prop(0x0200, &[0; 8])
        .prop(0x0700, &label("O-"))
        .end()
        .end()
        .bond(8, 3, 4, 1)
        .prop(0x0601, &0u16.to_le_bytes())
        .end()
        .bond(9, 4, 5, 2)
        .end()
        .bond(10, 4, 6, 1)
        .end()
        .end()
        .end()
        .end()
        .0
}

#[test]
fn reads_a_chemdraw_cdx() {
    let o = HubOptions::default();
    let s = hub_read_bytes("cdx", &acetate(), &o).expect("read");
    assert_eq!(s.len(), 1);
    assert_eq!(smiles(&s[0]), smiles(&read_smi("[13CH3]C(=O)[O-]")[0]));
    let cdxml = cdx_to_cdxml(&acetate()).expect("cdxml");
    assert!(cdxml.contains("<t id=\"7\" p=\"0 0\"><s>O-</s>"), "{cdxml}");
    assert!(cdxml.contains("Display=\"Solid\""), "{cdxml}");
    assert!(
        !cdxml.contains("id=\"91\""),
        "graphic children kept: {cdxml}"
    );
    // The newer header, with the document's object tag written into it.
    let mut newer = acetate();
    newer[22..24].copy_from_slice(&0x8000u16.to_le_bytes());
    assert_eq!(
        smiles(&hub_read_bytes("cdx", &newer, &o).unwrap()[0]),
        smiles(&s[0])
    );
}

#[test]
fn cdx_node_and_bond_attributes() {
    let b = Cdx::new()
        .obj(0x8001, 1)
        .obj(0x8003, 2)
        .node(3, 0, 0)
        .prop(0x0400, &7u16.to_le_bytes())
        .prop(0x0433, &[0, 0, b'R', b'1'])
        .prop(0x0431, &[8, 0, 0, 0, 9, 0, 0, 0])
        .end()
        .node(4, 14, 0)
        .prop(0x0421, &(-2i32).to_le_bytes())
        .prop(0x0402, &[7])
        .prop(0x0420, &[1, 2, 3])
        .prop(0x042b, &[1, 2, 3])
        .obj(0x8006, 40)
        .prop(0x0700, &label("N"))
        .end()
        // After a child object: not part of the start tag.
        .prop(0x042b, &1u16.to_le_bytes())
        .end()
        .bond(5, 3, 4, 0x0081)
        .prop(0x0601, &8u16.to_le_bytes())
        .end()
        .bond(6, 3, 4, 0xFFFF)
        .prop(0x0601, &99u16.to_le_bytes())
        .end()
        .end()
        .end()
        .end()
        .0;
    let x = cdx_to_cdxml(&b).expect("cdxml");
    for want in [
        "NodeType=\"GenericNickname\"",
        "GenericNickname=\"R1\"",
        "BondOrdering=\"8 9\"",
        "Charge=\"-2\" Element=\"7\">",
        "Order=\"1 1.5\"",
        "Display=\"Wavy\"",
        "Order=\"any\"",
    ] {
        assert!(x.contains(want), "{want} missing: {x}");
    }
    assert!(!x.contains("Isotope") && !x.contains("NumHydrogens"), "{x}");
    // An out-of-range display is left out rather than guessed.
    assert_eq!(x.matches("Display=").count(), 1, "{x}");
    // And back: the attributes survive CDXML -> CDX -> CDXML.
    let again = cdx_to_cdxml(&cdxml_to_cdx(&x).expect("cdx")).expect("cdxml");
    for want in [
        "GenericNickname=\"R1\"",
        "Charge=\"-2\"",
        "Order=\"1 1.5\"",
        "Order=\"any\"",
        "Display=\"Wavy\"",
    ] {
        assert!(again.contains(want), "{want} lost: {again}");
    }
}

#[test]
fn cdx_refusals() {
    let o = HubOptions::default();
    let err = |b: &[u8]| hub_read_bytes("cdx", b, &o).unwrap_err().to_string();
    assert!(err(b"VjCD").contains("VjCD0100"));
    assert!(err(b"not a chemdraw file at all, no").contains("VjCD0100"));
    // Truncated in an object id, a property length, and before the end tag.
    let whole = acetate();
    for cut in [31, 50, whole.len() - 2] {
        assert!(err(&whole[..cut]).contains("ends inside"), "cut {cut}");
    }
    // A property past the document's end tag.
    let mut extra = Cdx::new().end().0;
    extra.extend_from_slice(&[0x00, 0x02, 0, 0]);
    assert!(cdx_to_cdxml(&extra).is_ok());
    // No structure.
    let empty = Cdx::new().obj(0x8001, 1).end().end().0;
    assert!(matches!(
        hub_read_bytes("cdx", &empty, &o),
        Err(HubError::Empty { .. })
    ));
    let small = HubOptions {
        max_input_bytes: 10,
        ..HubOptions::default()
    };
    assert!(matches!(
        hub_read_bytes("cdx", &whole, &small),
        Err(HubError::TooLarge { .. })
    ));
    // The text API wants base64.
    let e = hub_read("cdx", "VjCD-0100!", &o).unwrap_err().to_string();
    assert!(e.contains("base64"), "{e}");
    // Text formats through the byte API.
    assert!(hub_read_bytes("smi", &[0xFF, 0xFE], &o).is_err());
    assert!(hub_convert_bytes(&[0xFF], "smi", "sdf", &o).is_err());
    assert!(hub_convert_bytes(b"CCO\n", "smi", "can", &o).is_ok());
    assert!(hub_convert_bytes(&whole, "cdx", "nope", &o).is_err());
    assert!(hub_convert_bytes(&whole, "cdx", "abinit", &o).is_err());
    assert!(hub_write_bytes("can", &read_smi("CCO"), &o).is_ok());
    assert_eq!(hub_read_bytes("smi", b"CCO\n", &o).unwrap().len(), 1);
}

#[test]
fn cdxml_to_cdx_edge_cases() {
    // Elements the CDX writer does not know are dropped with their content;
    // objects without an id get fresh ones; text becomes a label.
    let x = "<?xml version=\"1.0\"?>\n<!DOCTYPE CDXML>\n<CDXML><colortable><color r=\"1\"/></colortable>\
             <page><fragment><n p=\"1 2\" Element=\"8\" Isotope=\"18\" NodeType=\"Fragment\">\
             <t><s>OH</s></t></n><n id=\"7\" p=\"x\"/><b B=\"7\" E=\"8\"/></fragment></page></CDXML>";
    let b = cdxml_to_cdx(x).expect("cdx");
    let back = cdx_to_cdxml(&b).expect("cdxml");
    assert!(!back.contains("color"), "{back}");
    assert!(
        back.contains("<n id=\"10\" p=\"1 2\" NodeType=\"Fragment\" Element=\"8\" Isotope=\"18\">"),
        "{back}"
    );
    assert!(back.contains("<s>OH</s>"), "{back}");
    assert!(
        back.contains("<b id=\"12\" Order=\"1\" B=\"7\" E=\"8\""),
        "{back}"
    );
    assert!(cdxml_to_cdx("<CDXML><page>").is_err());
    assert!(cdxml_to_cdx("<CDXML><page").is_err());
    assert!(cdx::base64_decode("!!!").is_err());
    assert_eq!(
        cdx::base64_decode(&cdx::base64_encode(b"ab")).unwrap(),
        b"ab"
    );
    // Long strings take the u32 length form.
    let long = format!(
        "<CDXML><page><t><s>{}</s></t></page></CDXML>",
        "x".repeat(70_000)
    );
    let b = cdxml_to_cdx(&long).expect("cdx");
    assert!(
        cdx_to_cdxml(&b)
            .expect("cdxml")
            .contains(&"x".repeat(70_000))
    );
}

#[test]
fn chemdraw_output_is_drawn_as_chemdraw_draws() {
    let o = HubOptions::default();
    let s = read_smi("S/C(N)=N/c1ccccc1");
    let x = hub_write("cdxml", &s, &o).expect("cdxml");
    // SMILES bond directions are not wedges; rings are Kekulé; labelled
    // atoms carry their hydrogen counts.
    assert!(!x.contains("Display="), "{x}");
    assert!(!x.contains("Order=\"1.5\""), "{x}");
    assert!(x.contains("Element=\"16\" NumHydrogens=\"1\""), "{x}");
    assert!(x.contains("Element=\"7\" NumHydrogens=\"2\""), "{x}");
    let back = hub_read("cdxml", &x, &o).expect("read");
    assert_eq!(smiles(&back[0]), smiles(&s[0]));
}

/// A nitrogen stereocentre read from a drawing (CDX, CDXML, MOL) stores its
/// lone pair as an explicit fourth neighbour. Writing that structure to a
/// drawing again (CDX -> CDXML in the hub) found no wedge for it and dropped
/// the nitrogen's configuration (1.3.2: 0/4 bridgehead examples).
#[test]
fn drawn_nitrogen_stereo_survives_rewriting_between_drawing_formats() {
    let o = HubOptions::default();
    for smi in [
        "CN1C=C(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)C2=CC=CC=C21",
        "CN1C=C(C2=NC[C@@]3(C[N@]4CC[C@@H]3C4)O2)C2=CC=CC=C21",
        "C[C@@]2(C[N@@]3CC[C@@H]2C3)O",
        "C[C@@]2(C[N@]3CC[C@@H]2C3)O",
        "CC1=CC2=C(C=C1)[N@]1CC3=C(C=CC(C)=C3)[N@@](C1)C2",
        "CC1=CC2=C(C=C1)[N@@]1CC3=C(C=CC(C)=C3)[N@](C1)C2",
        // Drawing-format holdout (2025H2 PDB components A1CCE, R3U): a
        // bridged nitrogen whose bonds read back exactly opposite, and a
        // ring-fusion centre at the wide end of a neighbour's wedge.
        "O=C1NC[C@@H]2CN(c3ncc(-c4ccc5nc6n(c5n4)[C@@H]4C[N@](Cc5ccccc54)C6)cn3)CCN12",
        // Holdout v2 (A1EB6): an iminium whose nitrogen carries two
        // mirror-image bridgeheads has no declared E/Z.
        "CC1(C)C2=CC(=[N+]3[C@@H]4CC[C@H]3COC4)C=CC2=C(c2cc(C(=O)NCCOCCOCCCCCCCl)ccc2C(=O)O)c2ccc(N3[C@@H]4CC[C@H]3COC4)cc21",
        "CC[C@H]1[C@@H](O)[C@H]2[C@H]3CC[C@H]([C@H](C)CCC(=O)NS(=O)(=O)c4ccc(OC(F)(F)F)cc4)[C@@]3(C)CC[C@@H]2[C@@]2(C)CC[C@@H](O)[C@H](F)[C@@H]12",
    ] {
        let s = read_smi(smi);
        let want = smiles(&s[0]);
        let cdx = hub_write_bytes("cdx", &s, &o).expect("cdx");
        for (from, to) in [
            ("cdx", "cdxml"),
            ("cdx", "cdx"),
            ("cdx", "mol"),
            ("cdx", "sdf"),
        ] {
            let out = hub_convert_bytes(&cdx, from, to, &o).expect("convert");
            let back = hub_read_bytes(to, &out, &o).expect("read back");
            assert_eq!(smiles(&back[0]), want, "{smi}: {from} -> {to}");
        }
        for format in ["cdxml", "cdx", "mol"] {
            let text = hub_write(format, &s, &o).expect("write");
            for to in ["cdxml", "cdx", "mol"] {
                let again = hub_convert(&text, format, to, &o).expect("convert");
                let back = hub_read(to, &again, &o).expect("read back");
                assert_eq!(smiles(&back[0]), want, "{smi}: {format} -> {to}");
            }
        }
    }
}
