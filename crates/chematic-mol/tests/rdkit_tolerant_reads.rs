//! CTfile spellings that RDKit 2026.09.3 reads and chematic used to refuse.
//! Each case comes from a file in the RDKit or Indigo test-data trees
//! (`validation/annotated-io-real-files-2026-11-30.md`).

use chematic_mol::MolFormat;
use chematic_mol::annotated_io::{
    ATOM_LIST_PROPERTY, V3000_ATTRIBUTES_PROPERTY, read_annotated_mol, write_annotated_mol,
};
use chematic_mol::{read_mol_v3000_with_diagnostics, read_mol_with_diagnostics};

fn smiles(mol: &chematic_core::Molecule) -> String {
    chematic_smiles::canonical_smiles(mol)
}

fn v2000(atoms: &[&str], bonds: &[&str], counts_tail: &str) -> String {
    let mut out = format!(
        "\n  test\n\n{:3}{:3}  0  0  0  0{counts_tail}\n",
        atoms.len(),
        bonds.len()
    );
    for symbol in atoms {
        out.push_str(&format!(
            "    0.0000    0.0000    0.0000 {symbol:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n"
        ));
    }
    for bond in bonds {
        out.push_str(bond);
        out.push('\n');
    }
    out.push_str("M  END\n");
    out
}

#[test]
fn deuterium_tritium_and_upper_case_symbols() {
    // RDKit test_data D_in_CTAB.mol, T_in_CTAB.mol and github741.mol.
    let text = v2000(
        &["C", "D", "T", "BR"],
        &["  1  2  1  0", "  1  3  1  0", "  1  4  1  0"],
        "            999 V2000",
    );
    let mol = read_mol_with_diagnostics(&text).unwrap().mol;
    let expected = chematic_smiles::parse("[2H]C([3H])Br").unwrap();
    assert_eq!(smiles(&mol), smiles(&expected));
}

#[test]
fn counts_line_without_version_tag_is_v2000() {
    // RDKit test_data issue148.mol (MACCS-II) and unsanitary2.mol.
    let text = v2000(&["C", "O"], &["  1  2  1  0"], "  0  0  0  0  0  1");
    let mol = read_mol_with_diagnostics(&text).unwrap().mol;
    assert_eq!(smiles(&mol), smiles(&chematic_smiles::parse("CO").unwrap()));
}

const V3000_HEAD: &str = "\n  test\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\n";

#[test]
fn continuation_inside_a_token_joins_literally() {
    // Indigo sgroups-V3000.mol splits `16` as `1-` / `6`.
    let text = format!(
        "{V3000_HEAD}M  V30 COUNTS 3 2 1 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 C 1 0 0 0\nM  V30 3 O 2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 2 1 2 3\nM  V30 END BOND\nM  V30 BEGIN SGROUP\nM  V30 1 GEN 0 ATOMS=(2 1 2) LABEL=ab-\nM  V30 c\nM  V30 END SGROUP\nM  V30 END CTAB\nM  END\n"
    );
    let read = read_mol_v3000_with_diagnostics(&text).unwrap();
    assert!(
        read.metadata.v3000_sgroups[0].contains("LABEL=abc"),
        "{:?}",
        read.metadata.v3000_sgroups
    );
    let doc = read_annotated_mol(&text, 0).unwrap();
    assert!(
        doc.sgroups()[0]
            .fields
            .iter()
            .any(|(k, v)| k == "LABEL" && v == "abc")
    );
}

#[test]
fn sgroup_defaults_and_bond_free_ctab() {
    // Indigo v3000-default-line.mol (DEFAULT line) and
    // nine-components-nine-copolymers-v3000.mol (no BOND block, no bonds).
    let text = format!(
        "{V3000_HEAD}M  V30 COUNTS 2 0 1 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 O 2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN SGROUP\nM  V30 DEFAULT CLASS=AA\nM  V30 1 GEN 0 ATOMS=(2 1 2)\nM  V30 END SGROUP\nM  V30 END CTAB\nM  END\n"
    );
    let read = read_mol_v3000_with_diagnostics(&text).unwrap();
    assert_eq!(read.mol.atom_count(), 2);
    assert_eq!(read.metadata.v3000_sgroups.len(), 1);
    assert!(read.metadata.v3000_sgroups[0].contains("CLASS=AA"));
    let doc = read_annotated_mol(&text, 0).unwrap();
    assert_eq!(doc.sgroups().len(), 1);
    assert!(
        doc.sgroups()[0]
            .fields
            .iter()
            .any(|(k, v)| k == "CLASS" && v == "AA")
    );
}

#[test]
fn sgroup_without_atoms_has_none() {
    // Indigo sgroups-V3000.mol: a DAT S-group that only names its parent.
    let text = format!(
        "{V3000_HEAD}M  V30 COUNTS 2 1 2 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 O 2 0 0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 BEGIN SGROUP\nM  V30 1 GEN 0 ATOMS=(2 1 2)\nM  V30 2 DAT 0 PARENT=1 FIELDNAME=note FIELDDATA=x\nM  V30 END SGROUP\nM  V30 END CTAB\nM  END\n"
    );
    let read = read_mol_v3000_with_diagnostics(&text).unwrap();
    assert_eq!(read.metadata.v3000_sgroups.len(), 2);
}

const LIST_V2000: &str = "\n  test\n\n  3  2  0  0  0  0            999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.0000    0.0000    0.0000 L   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  0  0  0  0
M  ALS   2  2 F C   N   
M  SUB  1   3   2
M  END
";

#[test]
fn v2000_atom_list_and_query_lines_round_trip() {
    // RDKit test_data list-query.mol and subst1.mol.
    let doc = read_annotated_mol(LIST_V2000, 0).unwrap();
    let list = chematic_core::AtomIdx(1);
    assert_eq!(doc.atom_property(list, ATOM_LIST_PROPERTY), Some("[C,N]"));
    assert!(doc.molecule().atom(list).wildcard);
    assert_eq!(
        doc.atom_property(chematic_core::AtomIdx(2), V3000_ATTRIBUTES_PROPERTY),
        Some("SUBST=2")
    );
    let v2000 = write_annotated_mol(&doc, MolFormat::V2000).unwrap();
    assert!(v2000.omitted.is_empty(), "{:?}", v2000.omitted);
    assert!(v2000.text.contains(" L   0"), "{}", v2000.text);
    assert!(v2000.text.contains("M  ALS   2  2 F C   N   \n"));
    assert!(v2000.text.contains("M  SUB  1   3   2\n"));
    let v3000 = write_annotated_mol(&doc, MolFormat::V3000).unwrap();
    assert!(v3000.omitted.is_empty(), "{:?}", v3000.omitted);
    assert!(v3000.text.contains("M  V30 2 [C,N] "), "{}", v3000.text);
    assert!(v3000.text.contains("SUBST=2"));
    for text in [&v2000.text, &v3000.text] {
        let again = read_annotated_mol(text, 0).unwrap();
        assert_eq!(again.atom_property(list, ATOM_LIST_PROPERTY), Some("[C,N]"));
        assert_eq!(
            again.atom_property(chematic_core::AtomIdx(2), V3000_ATTRIBUTES_PROPERTY),
            Some("SUBST=2")
        );
    }
}

#[test]
fn old_atom_list_block_and_v3000_exclusion_list() {
    // RDKit lists_plus_values.mol (old block) and a V3000 "NOT" list.
    let old = LIST_V2000
        .replace("M  ALS   2  2 F C   N   \n", "  2 T    2   6   7\n")
        .replace("M  SUB  1   3   2\n", "");
    let doc = read_annotated_mol(&old, 0).unwrap();
    let list = chematic_core::AtomIdx(1);
    assert_eq!(
        doc.atom_property(list, ATOM_LIST_PROPERTY),
        Some("NOT [C,N]")
    );
    let v3000 = write_annotated_mol(&doc, MolFormat::V3000).unwrap();
    assert!(
        v3000.text.contains("M  V30 2 \"NOT [C,N]\" "),
        "{}",
        v3000.text
    );
    let again = read_annotated_mol(&v3000.text, 0).unwrap();
    assert_eq!(
        again.atom_property(list, ATOM_LIST_PROPERTY),
        Some("NOT [C,N]")
    );
    let v2000 = write_annotated_mol(&again, MolFormat::V2000).unwrap();
    assert!(
        v2000.text.contains("M  ALS   2  2 T C   N   \n"),
        "{}",
        v2000.text
    );
}

#[test]
fn an_l_atom_without_a_list_is_still_refused() {
    let text = LIST_V2000
        .replace("M  ALS   2  2 F C   N   \n", "")
        .replace("M  SUB  1   3   2\n", "");
    assert!(read_annotated_mol(&text, 0).is_err());
}
