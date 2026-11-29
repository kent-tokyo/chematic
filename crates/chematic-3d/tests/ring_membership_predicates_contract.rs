//! `RingMembership` predicates partition the four membership kinds.

use chematic_3d::etkdg_knowledge::RingMembership;

#[test]
fn each_membership_kind_answers_exactly_its_own_predicates() {
    let cases = [
        (RingMembership::NotInRing, [false, false, false, false]),
        (RingMembership::SmallRing(6), [true, false, false, true]),
        (RingMembership::Macrocycle(14), [false, true, false, true]),
        (
            RingMembership::FusedOrBridged { chosen_size: 5 },
            [false, false, true, true],
        ),
    ];
    for (membership, expected) in cases {
        assert_eq!(
            [
                membership.is_small_ring_only(),
                membership.is_macrocycle_only(),
                membership.is_fused_or_bridged(),
                membership.is_in_any_ring(),
            ],
            expected,
            "{membership:?}"
        );
    }
}
