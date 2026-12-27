//! BinaryCIF, CHARMM CARD and LAMMPS dump. The inputs are our own.

use super::*;

fn read(format: &str, text: &str) -> Vec<HubStructure> {
    let o = HubOptions {
        frames: HubFrames::All,
        ..HubOptions::default()
    };
    hub_read(format, text, &o).unwrap_or_else(|e| panic!("{format}: {e}"))
}

fn fails(format: &str, text: &str, part: &str) {
    let e = hub_read(format, text, &HubOptions::default())
        .err()
        .unwrap_or_else(|| panic!("{format} accepted {text:?}"))
        .to_string();
    assert!(e.contains(part), "{format} {text:?}: {e}");
}

fn pos(s: &HubStructure) -> &[[f64; 3]] {
    s.positions.as_deref().unwrap()
}

// -------------------------------------------------- a MessagePack writer

enum V {
    N,
    I(i64),
    F(f64),
    S(&'static str),
    B(Vec<u8>),
    A(Vec<V>),
    M(Vec<(&'static str, V)>),
}

fn pack(v: &V, out: &mut Vec<u8>) {
    let header = |out: &mut Vec<u8>, tag: u8, n: usize| {
        out.push(tag);
        out.extend((n as u32).to_be_bytes());
    };
    match v {
        V::N => out.push(0xc0),
        V::I(i) => {
            out.push(0xd3);
            out.extend(i.to_be_bytes());
        }
        V::F(f) => {
            out.push(0xcb);
            out.extend(f.to_be_bytes());
        }
        V::S(s) => {
            header(out, 0xdb, s.len());
            out.extend(s.bytes());
        }
        V::B(b) => {
            header(out, 0xc6, b.len());
            out.extend(b);
        }
        V::A(a) => {
            header(out, 0xdd, a.len());
            a.iter().for_each(|x| pack(x, out));
        }
        V::M(m) => {
            header(out, 0xdf, m.len());
            for (k, x) in m {
                pack(&V::S(k), out);
                pack(x, out);
            }
        }
    }
}

fn bytes_of(code: i64, values: &[i64]) -> Vec<u8> {
    let width = match code {
        1 | 4 => 1,
        2 | 5 => 2,
        _ => 4,
    };
    values
        .iter()
        .flat_map(|&v| v.to_le_bytes()[..width].to_vec())
        .collect()
}

fn byte_array(code: i64) -> V {
    V::M(vec![("kind", V::S("ByteArray")), ("type", V::I(code))])
}

fn data(data: Vec<u8>, encoding: Vec<V>) -> V {
    V::M(vec![("data", V::B(data)), ("encoding", V::A(encoding))])
}

fn column(name: &'static str, data: V, mask: V) -> V {
    V::M(vec![("name", V::S(name)), ("data", data), ("mask", mask)])
}

fn ints(name: &'static str, code: i64, values: &[i64]) -> V {
    column(
        name,
        data(bytes_of(code, values), vec![byte_array(code)]),
        V::N,
    )
}

/// A string column; `strings` are indexed by `indices` (-1 is absent).
fn strings(name: &'static str, all: &'static str, ends: &[i64], indices: &[i64]) -> V {
    let encoding = V::M(vec![
        ("kind", V::S("StringArray")),
        ("stringData", V::S(all)),
        ("dataEncoding", V::A(vec![byte_array(1)])),
        ("offsetEncoding", V::A(vec![byte_array(3)])),
        ("offsets", V::B(bytes_of(3, ends))),
    ]);
    column(name, data(bytes_of(1, indices), vec![encoding]), V::N)
}

fn file(categories: Vec<V>) -> Vec<u8> {
    let root = V::M(vec![(
        "dataBlocks",
        V::A(vec![V::M(vec![
            ("header", V::S("x")),
            ("categories", V::A(categories)),
        ])]),
    )]);
    let mut out = Vec::new();
    pack(&root, &mut out);
    out
}

fn category(name: &'static str, rows: i64, columns: Vec<V>) -> V {
    V::M(vec![
        ("name", V::S(name)),
        ("rowCount", V::I(rows)),
        ("columns", V::A(columns)),
    ])
}

/// Two atoms, using every numeric encoding.
fn water_like() -> Vec<u8> {
    let fixed = data(
        bytes_of(3, &[1500, -2500]),
        vec![
            V::M(vec![("kind", V::S("FixedPoint")), ("factor", V::I(1000))]),
            byte_array(3),
        ],
    );
    let quantized = data(
        bytes_of(4, &[0, 4]),
        vec![
            V::M(vec![
                ("kind", V::S("IntervalQuantization")),
                ("min", V::F(1.0)),
                ("max", V::F(3.0)),
                ("numSteps", V::I(5)),
            ]),
            byte_array(4),
        ],
    );
    // z = [200, 300]: delta from 200, run-length, then packed into i8.
    let z = data(
        bytes_of(1, &[0, 1, 100, 1]),
        vec![
            V::M(vec![("kind", V::S("Delta")), ("origin", V::I(200))]),
            V::M(vec![("kind", V::S("RunLength"))]),
            byte_array(1),
        ],
    );
    let packed = data(
        bytes_of(1, &[127, 0, 5]),
        vec![
            V::M(vec![
                ("kind", V::S("IntegerPacking")),
                ("byteCount", V::I(1)),
                ("isUnsigned", V::I(0)),
            ]),
            byte_array(1),
        ],
    );
    let masked = column(
        "label_alt_id",
        data(bytes_of(1, &[0, 0]), vec![byte_array(1)]),
        data(bytes_of(4, &[1, 2]), vec![byte_array(4)]),
    );
    let atoms = category(
        "_atom_site",
        2,
        vec![
            strings("group_PDB", "ATOM", &[0, 4], &[0, 0]),
            ints("id", 2, &[1, 2]),
            strings("type_symbol", "OH", &[0, 1, 2], &[0, 1]),
            strings("label_atom_id", "O1'HW", &[0, 3, 5], &[0, 1]),
            strings("label_comp_id", "HOH", &[0, 3], &[0, 0]),
            strings("label_asym_id", "A", &[0, 1], &[0, 0]),
            column("label_seq_id", packed, V::N),
            column("Cartn_x", fixed, V::N),
            column("Cartn_y", quantized, V::N),
            column("Cartn_z", z, V::N),
            masked,
        ],
    );
    let cell = category(
        "_cell",
        1,
        vec![
            ints("length_a", 3, &[10]),
            ints("length_b", 3, &[10]),
            ints("length_c", 3, &[10]),
            ints("angle_alpha", 3, &[90]),
            ints("angle_beta", 3, &[90]),
            ints("angle_gamma", 3, &[90]),
        ],
    );
    let other = category("_entity", 1, vec![]);
    file(vec![cell, atoms, other])
}

#[test]
fn bcif_decodes_every_encoding() {
    let bytes = water_like();
    let o = HubOptions::default();
    let s = hub_read_bytes("bcif", &bytes, &o).unwrap().remove(0);
    assert_eq!(s.atomic_numbers, [8, 1]);
    assert_eq!(pos(&s)[0], [1.5, 1.0, 200.0]);
    assert_eq!(pos(&s)[1], [-2.5, 3.0, 300.0]);
    assert!(s.cell.is_some());
    let text = cdx::base64_encode(&bytes);
    assert_eq!(read("bcif", &text)[0].atomic_numbers, [8, 1]);
    let xyz = hub_convert_bytes(&bytes, "bcif", "xyz", &o).unwrap();
    assert!(String::from_utf8(xyz).unwrap().starts_with("2\n"));
}

#[test]
fn bcif_refuses_broken_input() {
    let o = HubOptions::default();
    let refused = |bytes: &[u8], part: &str| {
        let e = hub_read_bytes("bcif", bytes, &o).unwrap_err().to_string();
        assert!(e.contains(part), "{e}");
    };
    let good = water_like();
    refused(&good[..good.len() / 2], "truncated");
    refused(&[0x91; 100], "too deeply");
    refused(&[0xc1], "MessagePack type");
    refused(&[0x81, 0x01, 0x01], "map key");
    refused(&[0xa1, 0xff], "UTF-8");
    refused(&[0x80], "dataBlocks");
    refused(&file(vec![]), "no atom_site");
    let atoms = |c: V| file(vec![category("_atom_site", 2, vec![c])]);
    let encoded = |kind: V, raw: Vec<u8>| column("id", data(raw, vec![kind]), V::N);
    refused(&atoms(encoded(byte_array(9), vec![0])), "ByteArray type");
    refused(&atoms(encoded(byte_array(3), vec![0])), "ByteArray length");
    refused(&atoms(ints("id", 1, &[1])), "rowCount");
    refused(
        &atoms(encoded(V::M(vec![("kind", V::S("Nope"))]), vec![])),
        "cannot end",
    );
    let chain = |first: V, raw: Vec<u8>| column("id", data(raw, vec![first, byte_array(1)]), V::N);
    refused(
        &atoms(chain(V::M(vec![("kind", V::S("Nope"))]), vec![1, 2])),
        "unknown encoding",
    );
    refused(
        &atoms(chain(V::M(vec![("kind", V::S("RunLength"))]), vec![1, 255])),
        "run length",
    );
    let packing = V::M(vec![
        ("kind", V::S("IntegerPacking")),
        ("byteCount", V::I(4)),
        ("isUnsigned", V::I(1)),
    ]);
    refused(&atoms(chain(packing, vec![1])), "IntegerPacking");
    refused(
        &atoms(strings("id", "ab", &[0, 9], &[0, 0])),
        "string offsets",
    );
    refused(&file(vec![category("_atom_site", -1, vec![])]), "rowCount");
}

const CRD: &str = concat!(
    "* water and ions\n",
    "*\n",
    "    5\n",
    "    1    1 TIP3 OH2    0.00000   0.00000   0.11700 W    1      0.00000\n",
    "    2    1 TIP3 H1     0.00000   0.75700  -0.46700 W    1      0.00000\n",
    "    3    1 TIP3 H2     0.00000  -0.75700  -0.46700 W    1      0.00000\n",
    "    4    2 SOD  SOD    5.00000   0.00000   0.00000 ION  2      0.00000\n",
    "    5    3 CLA  CLA -999.00000-999.00000-999.00000 ION  3      0.00000\n"
);

#[test]
fn crd_reads_ions_touching_fields_and_writes_back() {
    let s = &read("crd", CRD)[0];
    assert_eq!(s.title, "water and ions");
    assert_eq!(s.atomic_numbers, [8, 1, 1, 11, 17]);
    assert_eq!(pos(s)[4], [-999.0; 3]);
    let out = hub_write("crd", std::slice::from_ref(s), &HubOptions::default()).unwrap();
    let back = &read("crd", &out)[0];
    assert_eq!(back.atomic_numbers, s.atomic_numbers);
    assert_eq!(pos(back), pos(s));
}

#[test]
fn crd_writes_extended_when_names_are_long() {
    let mut s =
        HubStructure::from_atoms(&[chematic_core::Element::C], vec![[1.0, 2.0, 3.0]], "one");
    let out = hub_write("crd", std::slice::from_ref(&s), &HubOptions::default()).unwrap();
    assert!(out.contains("    1\n") && out.contains("LIG"), "{out}");
    s.residues = Some(vec![HubResidueAtom {
        atom_name: " CA ".into(),
        residue_name: "LONGNAME".into(),
        residue_number: 7,
        chain: String::new(),
        hetero: false,
    }]);
    let out = hub_write("crd", std::slice::from_ref(&s), &HubOptions::default()).unwrap();
    assert!(out.contains("EXT"), "{out}");
    let back = &read("crd", &out)[0];
    assert_eq!(back.residues.as_ref().unwrap()[0].residue_number, 7);
}

#[test]
fn crd_refuses_broken_input() {
    fails("crd", "* t\n", "no atom count");
    fails("crd", "x\n", "bad atom count");
    fails("crd", "2\n", "declared");
    fails("crd", "1\n1 1 A C x y z S 1 0\n", "bad atom line");
    fails("crd", "1\n1 1 A Qq 0 0 0 S 1 0\n", "no element");
}

const DUMP: &str = "ITEM: UNITS\nreal\nITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n\
ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\nITEM: ATOMS id type mass x y z q\n\
2 2 15.999 1 2 3 -0.5\n1 1 1.008 4 5 6 0.5\nITEM: TIMESTEP\n100\n\
ITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS xy xz yz pp pp pp\n0 12 2\n0 10 0\n0 10 0\n\
ITEM: ATOMS element xsu ysu zsu\nNa 0.5 0.5 0.5\n";

#[test]
fn dump_frames_masses_charges_and_tilted_boxes() {
    let frames = read("lammpstrj", DUMP);
    assert_eq!(frames.len(), 2);
    assert_eq!(frames[0].atomic_numbers, [1, 8]);
    assert_eq!(frames[0].partial_charges, Some(vec![0.5, -0.5]));
    assert_eq!(pos(&frames[0])[0], [4.0, 5.0, 6.0]);
    assert_eq!(frames[1].title, "timestep 100");
    assert_eq!(frames[1].atomic_numbers, [11]);
    assert_eq!(pos(&frames[1])[0], [6.0, 5.0, 5.0]);
    let last = hub_read("lammpstrj", DUMP, &HubOptions::default()).unwrap();
    assert_eq!(last.len(), 1);
    assert_eq!(
        hub_detect_format(None, "ITEM: TIMESTEP\n"),
        Some("lammpstrj")
    );
    assert_eq!(hub_detect_format(Some("a.dump"), ""), Some("lammpstrj"));
    assert_eq!(hub_detect_format(Some("a.cor"), ""), Some("crd"));
}

#[test]
fn dump_refuses_broken_input() {
    let head = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\n\
                ITEM: BOX BOUNDS pp pp pp\n0 1\n0 1\n0 1\n";
    let atoms = |columns: &str, row: &str| format!("{head}ITEM: ATOMS {columns}\n{row}\n");
    fails("lammpstrj", "", "no atoms");
    fails("lammpstrj", "junk\n", "unexpected line");
    fails("lammpstrj", "ITEM: ATOMS x y z\n", "before their count");
    fails("lammpstrj", &atoms("type x y z", "1 0 0 0"), "unknown");
    fails("lammpstrj", &atoms("element x y", "C 0 0"), "columns");
    fails(
        "lammpstrj",
        &atoms("element x y z", "C 0 0"),
        "bad atom line",
    );
    fails(
        "lammpstrj",
        &atoms("element x y z", "C 0 n 0"),
        "bad number",
    );
    fails(
        "lammpstrj",
        &atoms("element x y z", "Qq 0 0 0"),
        "no element",
    );
    fails(
        "lammpstrj",
        &format!("{head}ITEM: ATOMS element x y z\n"),
        "truncated",
    );
    let bounds = |b: &str| format!("ITEM: BOX BOUNDS {b}");
    fails("lammpstrj", &bounds("abc origin\n"), "triclinic");
    fails("lammpstrj", &bounds("pp pp pp\n0 1\n"), "truncated");
    fails("lammpstrj", &bounds("pp pp pp\n0\n0 1\n0 1\n"), "bad box");
    fails(
        "lammpstrj",
        &bounds("pp pp pp\n1 0\n0 1\n0 1\n"),
        "reversed",
    );
}

#[test]
fn bcif_reads_every_messagepack_type() {
    // fixmap {"a": [...], "dataBlocks": []} with each scalar and container.
    let mut b = vec![0x82, 0xa1, b'a', 0xdc, 0, 16, 0xc0, 0xc2, 0xc3, 0x05, 0xff];
    b.extend([0xca, 0x3f, 0x80, 0, 0]);
    b.extend([
        0xcc, 1, 0xcd, 0, 1, 0xce, 0, 0, 0, 1, 0xcf, 0, 0, 0, 0, 0, 0, 0, 1,
    ]);
    b.extend([0xd0, 1, 0xd1, 0, 1, 0xd2, 0, 0, 0, 1]);
    b.extend([0xd9, 1, b'x', 0xc4, 1, 7, 0x91, 0x01]);
    b.extend([0xaa]);
    b.extend(b"dataBlocks");
    b.extend([0x90]);
    let e = hub_read_bytes("bcif", &b, &HubOptions::default()).unwrap_err();
    assert!(e.to_string().contains("no atom_site"), "{e}");
    let mut huge = vec![0xcf];
    huge.extend([0xff; 8]);
    let e = hub_read_bytes("bcif", &huge, &HubOptions::default()).unwrap_err();
    assert!(e.to_string().contains("too large"), "{e}");
}

#[test]
fn bcif_checks_value_types_and_wider_encodings() {
    let o = HubOptions::default();
    let refused = |bytes: Vec<u8>, part: &str| {
        let e = hub_read_bytes("bcif", &bytes, &o).unwrap_err().to_string();
        assert!(e.contains(part), "{e}");
    };
    let block = |categories: V| {
        let mut out = Vec::new();
        pack(
            &V::M(vec![(
                "dataBlocks",
                V::A(vec![V::M(vec![("categories", categories)])]),
            )]),
            &mut out,
        );
        out
    };
    refused(block(V::I(1)), "no atom_site");
    let atoms = |rows: V, columns: V| {
        block(V::A(vec![V::M(vec![
            ("name", V::S("_atom_site")),
            ("rowCount", rows),
            ("columns", columns),
        ])]))
    };
    refused(atoms(V::S("2"), V::A(vec![])), "not an integer");
    refused(atoms(V::I(1), V::I(1)), "not an array");
    refused(
        atoms(V::I(1), V::A(vec![V::M(vec![("name", V::I(1))])])),
        "not a string",
    );
    let one = |data: V| V::A(vec![column("id", data, V::N)]);
    refused(
        atoms(
            V::I(1),
            one(V::M(vec![("data", V::I(1)), ("encoding", V::A(vec![]))])),
        ),
        "not binary",
    );
    refused(atoms(V::I(1), one(data(vec![], vec![]))), "no encoding");
    let factor = V::M(vec![("kind", V::S("FixedPoint")), ("factor", V::S("x"))]);
    refused(
        atoms(V::F(1.0), one(data(vec![0], vec![factor, byte_array(1)]))),
        "not a number",
    );
    let delta = V::M(vec![("kind", V::S("Delta")), ("origin", V::I(0))]);
    refused(
        atoms(V::I(1), one(data(vec![0; 4], vec![delta, byte_array(32)]))),
        "non-integers",
    );
    // Floats of both widths and two-byte and unsigned packing decode.
    let float = |code: i64, raw: Vec<u8>| data(raw, vec![byte_array(code)]);
    let packed = |code: i64, width: i64, unsigned: bool, raw: Vec<u8>| {
        let kind = V::M(vec![
            ("kind", V::S("IntegerPacking")),
            ("byteCount", V::I(width)),
            ("isUnsigned", V::F(f64::from(u8::from(unsigned)))),
        ]);
        data(raw, vec![kind, byte_array(code)])
    };
    let rows = vec![category(
        "_atom_site",
        1,
        vec![
            strings("type_symbol", "C", &[0, 1], &[0]),
            strings("label_atom_id", "C \"1\" ", &[0, 6], &[0]),
            strings("label_comp_id", "a'b c", &[0, 5], &[0]),
            column("Cartn_x", float(32, 1.5f32.to_le_bytes().to_vec()), V::N),
            column("Cartn_y", float(33, 2.5f64.to_le_bytes().to_vec()), V::N),
            column("Cartn_z", packed(2, 2, false, vec![3, 0]), V::N),
            column("id", packed(4, 1, true, vec![7]), V::N),
            column("label_seq_id", packed(5, 2, true, vec![1, 0]), V::N),
        ],
    )];
    let s = hub_read_bytes("bcif", &file(rows), &o).unwrap().remove(0);
    assert_eq!(pos(&s)[0], [1.5, 2.5, 3.0]);
}

#[test]
fn crd_names_ions_and_reads_extended_columns() {
    let names = [
        "POT", "CAL", "MG", "ZNC", "CES", "BAR", "LIT", "RUB", "1HG", "TI1",
    ];
    let mut text = format!("{}\n", names.len());
    for (k, n) in names.iter().enumerate() {
        text.push_str(&format!("{} 1 X {n} 0 0 {k} S 1 0\n", k + 1));
    }
    let s = &read("crd", &text)[0];
    assert_eq!(s.atomic_numbers, [19, 20, 12, 30, 55, 56, 3, 37, 1, 22]);
    // Extended fixed columns with touching fields.
    let line = format!(
        "{:>10}{:>10}  {:<8}  {:<8}{:>20.10}{:>20.10}{:>20.10}  {:<8}  {:<8}{:>20.10}",
        1, 1, "ALA", "CA", -12345678.0, -12345678.0, -12345678.0, "A", 1, 0.0
    );
    let s = &read("crd", &format!("1 EXT\n{line}\n"))[0];
    assert_eq!(pos(s)[0], [-12345678.0; 3]);
}
