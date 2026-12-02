use chematic_smarts::{
    McsSmartsError, mcs_query_to_smarts,
    query::{AtomPrimitive as A, AtomQuery as Q, BondPrimitive as B, BondQuery, QueryMolecule},
};

#[test]
fn mcs_smarts_refuses_unrepresentable_query_and_stereo() {
    let mut query = QueryMolecule::new();
    query.add_atom(Q::Primitive(A::Charge(1)));
    let error = mcs_query_to_smarts(&query).unwrap_err();
    assert_eq!(error, McsSmartsError::UnsupportedAtomQuery);
    assert_eq!(error.to_string(), "UnsupportedAtomQuery");

    let mut query = QueryMolecule::new();
    let center = query.add_atom(Q::And(
        Box::new(Q::Primitive(A::AtomicNum(6))),
        Box::new(Q::Primitive(A::Chirality(1))),
    ));
    for _ in 0..5 {
        let neighbor = query.add_atom(Q::Primitive(A::AtomicNum(9)));
        query.add_bond(center, neighbor, BondQuery::Primitive(B::Single));
    }
    let error = mcs_query_to_smarts(&query).unwrap_err();
    assert_eq!(error, McsSmartsError::UnsupportedChirality);
    assert!(
        error
            .to_string()
            .contains("representable absolute tetrahedral stereo")
    );
}

#[test]
fn mcs_smarts_names_unsupported_predicates_and_bond_queries() {
    let carbon = || Box::new(Q::Primitive(A::AtomicNum(6)));
    for right in [
        Q::Primitive(A::HCount(2)),
        Q::Primitive(A::Chirality(3)),
        Q::Primitive(A::Aromatic(true)),
    ] {
        let mut query = QueryMolecule::new();
        query.add_atom(Q::And(carbon(), Box::new(right)));
        assert!(mcs_query_to_smarts(&query).is_err());
    }
    let single = || Box::new(BondQuery::Primitive(B::Single));
    for bond in [
        BondQuery::Primitive(B::Ring),
        BondQuery::And(single(), single()),
        BondQuery::And(single(), Box::new(BondQuery::Not(single()))),
        BondQuery::Not(single()),
    ] {
        let mut query = QueryMolecule::new();
        let a = query.add_atom(Q::Primitive(A::AtomicNum(6)));
        let b = query.add_atom(Q::Primitive(A::AtomicNum(6)));
        query.add_bond(a, b, bond);
        assert_eq!(
            mcs_query_to_smarts(&query).unwrap_err(),
            McsSmartsError::UnsupportedBondQuery
        );
    }
    let mut query = QueryMolecule::new();
    let a = query.add_atom(Q::Primitive(A::AtomicNum(6)));
    let b = query.add_atom(Q::Primitive(A::AtomicNum(7)));
    query.add_bond(
        a,
        b,
        BondQuery::And(
            single(),
            Box::new(BondQuery::Not(Box::new(BondQuery::Primitive(B::Ring)))),
        ),
    );
    assert_eq!(mcs_query_to_smarts(&query).unwrap(), "[#6]-;!@[#7]");
}
