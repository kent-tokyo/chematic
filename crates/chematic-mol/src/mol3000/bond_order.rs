use super::parse_kv;
use crate::error::MolParseError;
use chematic_core::BondOrder;

/// The bond order of a V3000 bond type code, with its `CFG` wedge.
pub(super) fn v3000_bond_order(
    btype_raw: u8,
    kv_tokens: &[&str],
    line: usize,
) -> Result<BondOrder, MolParseError> {
    Ok(match btype_raw {
        0 => BondOrder::Zero,
        1 => match parse_kv(kv_tokens, "CFG") {
            Some("1") => BondOrder::Up,
            Some("3") => BondOrder::Down,
            _ => BondOrder::Single,
        },
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 => BondOrder::Aromatic,
        5 => BondOrder::QuerySingleOrDouble,
        6 => BondOrder::QuerySingleOrAromatic,
        7 => BondOrder::QueryDoubleOrAromatic,
        8 => BondOrder::QueryAny,
        9 => BondOrder::Dative,
        // 10 is a hydrogen bond: no valence on either atom, as RDKit reads it.
        10 => BondOrder::Zero,
        other => {
            return Err(MolParseError::InvalidBondLine {
                line,
                detail: format!("unknown bond type {other}"),
            });
        }
    })
}
