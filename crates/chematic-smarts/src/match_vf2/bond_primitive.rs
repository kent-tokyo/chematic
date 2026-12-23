//! Order-only bond primitives shared with the RDKit-parity matcher.

use chematic_core::BondOrder;

use crate::query::BondPrimitive;

/// Bond primitives that depend only on the bond order and direction; `None`
/// for `@` (ring membership), which each matcher answers from its own ring model.
pub(crate) fn eval_bond_order_primitive(
    p: &BondPrimitive,
    order: BondOrder,
    forward: bool,
) -> Option<bool> {
    Some(match p {
        BondPrimitive::Single => {
            matches!(
                order,
                BondOrder::Single
                    | BondOrder::Up
                    | BondOrder::Down
                    | BondOrder::QuerySingleOrDouble
                    | BondOrder::QuerySingleOrAromatic
            )
        }
        BondPrimitive::Double => matches!(
            order,
            BondOrder::Double | BondOrder::QuerySingleOrDouble | BondOrder::QueryDoubleOrAromatic
        ),
        BondPrimitive::Triple => matches!(order, BondOrder::Triple),
        BondPrimitive::Quadruple => matches!(order, BondOrder::Quadruple),
        BondPrimitive::Aromatic => matches!(
            order,
            BondOrder::Aromatic
                | BondOrder::QuerySingleOrAromatic
                | BondOrder::QueryDoubleOrAromatic
        ),
        BondPrimitive::Any => true,
        BondPrimitive::Ring => return None,
        // `/` and `\\` match a single or aromatic bond without constraining
        // cis/trans, as in RDKit (which ignores bond stereo when matching):
        // `C/C` matches ethane, and the answer for `F/C=C/F` does not depend
        // on how the target was written.
        BondPrimitive::Up | BondPrimitive::Down => matches!(
            order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Aromatic
                | BondOrder::QuerySingleOrDouble
                | BondOrder::QuerySingleOrAromatic
        ),
        // Dative bond: the target's donor (its `atom1`) is the image of the
        // query bond's atom1 for `->`, of its atom2 for `<-`.
        BondPrimitive::DativeForward => order == BondOrder::Dative && forward,
        BondPrimitive::DativeBackward => order == BondOrder::Dative && !forward,
    })
}
