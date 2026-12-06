use super::{is_atom_bond_pair, split_cx, split_cx_fields};
use chematic_core::{AtomIdx, BondIdx, Molecule};

/// Validate input wavy-bond entries before the lenient parser can drop them.
/// Zero-order CX bonds are unsupported by the checked writer and are refused.
pub fn cx_validate_bond_fields(input: &str, mol: &Molecule) -> Result<(), &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(());
    };
    let mut active_wave = false;
    for field in split_cx_fields(cx) {
        let pair = if let Some(value) = field.strip_prefix("w:") {
            active_wave = true;
            Some(value)
        } else if active_wave && (is_atom_bond_pair(&field) || digits(&field)) {
            Some(field.as_str())
        } else {
            active_wave = false;
            if field.starts_with("Z:") {
                return Err("CX zero-order bond field is unsupported");
            }
            None
        };
        if let Some(pair) = pair {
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
    fn accepts_valid_pairs_with_continuations() {
        let mol = parse("CCC").unwrap();
        assert!(cx_validate_bond_fields("CCC |w:0.0,2.1|", &mol).is_ok());
    }
}
