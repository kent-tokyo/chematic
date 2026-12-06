use super::{is_atom_bond_pair, split_cx, split_cx_fields};
use chematic_core::{AtomIdx, BondIdx, Molecule};

/// Validate input wavy and zero-order entries before the lenient parser can drop them.
pub fn cx_validate_bond_fields(input: &str, mol: &Molecule) -> Result<(), &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(());
    };
    let mut active = None;
    let mut zero_seen = std::collections::HashSet::new();
    let mut dative_seen = std::collections::HashSet::new();
    for field in split_cx_fields(cx) {
        let value = if let Some(value) = field.strip_prefix("w:") {
            active = Some('w');
            Some(value)
        } else if let Some(value) = field.strip_prefix("C:") {
            active = Some('C');
            Some(value)
        } else if let Some(value) = field.strip_prefix("Z:") {
            active = Some('Z');
            Some(value)
        } else if active == Some('w') && (is_atom_bond_pair(&field) || digits(&field))
            || active == Some('Z') && digits(&field)
            || active == Some('C') && is_atom_bond_pair(&field)
        {
            Some(field.as_str())
        } else {
            active = None;
            None
        };
        match (active, value) {
            (Some('Z'), Some(index)) => {
                let bond = BondIdx(index.parse().map_err(|_| "invalid CX zero bond")?);
                if bond.0 as usize >= mol.bond_count() || !zero_seen.insert(bond) {
                    return Err("duplicate or invalid CX zero bond");
                }
                if mol.bond(bond).order != chematic_core::BondOrder::Zero {
                    return Err("CX zero bond was not retained");
                }
            }
            (Some('C'), Some(pair)) => validate_dative(pair, mol, &mut dative_seen)?,
            (Some('w'), Some(pair)) => {
                let (atom, bond) = pair
                    .split_once('.')
                    .ok_or("CX wavy bond requires an atom.bond pair")?;
                let atom = AtomIdx(atom.parse().map_err(|_| "invalid CX wavy atom")?);
                let bond = BondIdx(bond.parse().map_err(|_| "invalid CX wavy bond")?);
                if bond.0 as usize >= mol.bond_count() {
                    return Err("invalid CX wavy bond");
                }
                let entry = mol.bond(bond);
                if entry.atom1 != atom && entry.atom2 != atom {
                    return Err("CX wavy atom is not a bond endpoint");
                }
            }
            _ => {}
        }
    }
    Ok(())
}

fn validate_dative(
    pair: &str,
    mol: &Molecule,
    seen: &mut std::collections::HashSet<BondIdx>,
) -> Result<(), &'static str> {
    let (atom, bond) = pair.split_once('.').ok_or("invalid CX dative pair")?;
    let atom = AtomIdx(atom.parse().map_err(|_| "invalid CX dative atom")?);
    let bond = BondIdx(bond.parse().map_err(|_| "invalid CX dative bond")?);
    if bond.0 as usize >= mol.bond_count() || !seen.insert(bond) {
        return Err("duplicate or invalid CX dative bond");
    }
    let entry = mol.bond(bond);
    if entry.order != chematic_core::BondOrder::Dative || entry.atom1 != atom {
        return Err("CX dative bond or donor was not retained");
    }
    Ok(())
}

fn digits(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse;

    #[test]
    fn refuses_waves_the_lenient_parser_would_discard() {
        for s in [
            "CC |w:0.99|",
            "CC |w:2.0|",
            "CC |w:bad|",
            "CC |w:|",
            "CC |w:0|",
            "CC |Z:99|",
        ] {
            assert!(
                cx_validate_bond_fields(s, &parse("CC").unwrap()).is_err(),
                "{s}"
            );
        }
    }

    #[test]
    fn checked_zero_bonds_follow_ring_and_atom_order() {
        for input in ["CC(~O)N |Z:1|", "C1CCCCC1 |Z:5|", "C~C~O |Z:0,1|"] {
            let (cx, origins) = super::super::parse_cxsmiles_with_wavy_origins(input).unwrap();
            cx_validate_bond_fields(input, &cx.mol).unwrap();
            let before = cx
                .mol
                .bonds()
                .filter(|(_, b)| b.order == chematic_core::BondOrder::Zero)
                .count();
            let output =
                super::super::write_cxsmiles_with_geometry(&cx, &origins, None, &[]).unwrap();
            let after = super::super::parse_cxsmiles(&output).unwrap();
            assert_eq!(
                before,
                after
                    .mol
                    .bonds()
                    .filter(|(_, b)| b.order == chematic_core::BondOrder::Zero)
                    .count(),
                "{input}: {output}"
            );
        }
    }

    #[test]
    fn zero_bond_endpoints_follow_reordered_graph() {
        use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};
        let mut builder = MoleculeBuilder::new();
        let c = builder.add_atom(Atom::new(Element::C));
        let o = builder.add_atom(Atom::new(Element::O));
        let f = builder.add_atom(Atom::new(Element::F));
        let n = builder.add_atom(Atom::new(Element::N));
        builder.add_bond(c, n, BondOrder::Single).unwrap();
        builder.add_bond(c, f, BondOrder::Single).unwrap();
        builder.add_bond(c, o, BondOrder::Zero).unwrap();
        let cx = super::super::CxSmiles::new(builder.build());
        let (_, order) = crate::write_with_atom_order(&cx.mol);
        assert_ne!(order, vec![c, o, f, n]);
        let output = super::super::write_cxsmiles_with_geometry(&cx, &[], None, &[]).unwrap();
        let after = super::super::parse_cxsmiles(&output).unwrap();
        let (_, bond) = after
            .mol
            .bonds()
            .find(|(_, b)| b.order == BondOrder::Zero)
            .unwrap();
        let ends = [order[bond.atom1.0 as usize], order[bond.atom2.0 as usize]];
        assert!(ends.contains(&c) && ends.contains(&o), "{output}");
    }

    #[test]
    fn accepts_valid_pairs_with_continuations() {
        let mol = parse("CCC").unwrap();
        assert!(cx_validate_bond_fields("CCC |w:0.0,2.1|", &mol).is_ok());
    }
}
