//! Product bracket atoms written as SMARTS queries (chirality, explicit zero
//! charge, element-free mapped atoms) and atomic-number primitive expansion.
use chematic_rxn::{RxnError, expand_atomic_number_primitives, normalize_product_query_atoms};

#[test]
fn product_query_atoms_become_bracket_specifications() {
    for (smirks, expected) in [
        ("[C:1]>>[C;@@;H1:1]", "[C:1]>>[C@@H1:1]"),
        ("[C:1]>>[C;@;H1:1]", "[C:1]>>[C@H1:1]"),
        ("[C:1]>>[C;+0:1]", "[C:1]>>[C+0:1]"),
        ("[C:1]>>[C;-2:1]", "[C:1]>>[C-2:1]"),
        ("[C:1]>>[c;+1:1]", "[C:1]>>[c+1:1]"),
        ("[C:1]>>[13C;H2:1]", "[C:1]>>[13CH2:1]"),
        ("[C:1]>>[*;+0:1]", "[C:1]>>[*+0:1]"),
        ("[C:1]>>[$(CC):1]", "[C:1]>>[*:1]"),
        ("[C:1]>>[C,N:1]", "[C:1]>>[*:1]"),
        ("[C:1]>>[C;!H0:1]", "[C:1]>>[C:1]"),
    ] {
        assert_eq!(normalize_product_query_atoms(smirks).unwrap(), expected);
    }
    assert!(matches!(
        normalize_product_query_atoms("[C:1]>>[;+0:1]"),
        Err(RxnError::UnsupportedProductPrimitive { .. })
    ));
}

#[test]
fn atomic_number_primitives_expand_or_refuse() {
    let expand = |s| expand_atomic_number_primitives(s).unwrap();
    assert_eq!(expand("[#6:1]>>[#6:1]"), ["[C:1]>>[C:1]", "[c:1]>>[c:1]"]);
    assert_eq!(
        expand("[#6H2:1]>>[#6:1]"),
        ["[CH2:1]>>[C:1]", "[cH2:1]>>[c:1]"]
    );
    assert_eq!(expand("[#6;a:1]>>[#6:1]"), ["[#6;a:1]>>[C:1]"]);
    assert_eq!(expand("[#6,#7:1]>>[#6:1]"), ["[#6,#7:1]>>[C:1]"]);
    assert_eq!(expand("C[#6]"), ["C[C]", "C[c]"]);
    assert!(expand_atomic_number_primitives("[#0:1]>>[#0:1]").is_err());
    assert!(expand_atomic_number_primitives("[#200:1]>>[#200:1]").is_err());
    assert!(matches!(
        expand_atomic_number_primitives("[#x:1]>>[C:1]"),
        Err(RxnError::UnsupportedAtomicNumberPrimitive { .. })
    ));
    // Unclosed brackets pass through; element-free or unmatched reactant maps
    // leave the product primitive aliphatic.
    assert_eq!(expand("[C:1]>>[#6:1"), ["[C:1]>>[#6:1"]);
    assert_eq!(expand("[*:1]>>[#6:1]"), ["[*:1]>>[C:1]"]);
    assert_eq!(expand("[C:1]>>[#6:2]"), ["[C:1]>>[C:2]"]);
}
