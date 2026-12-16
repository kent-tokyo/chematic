use chematic_3d::minimize::ForceFieldPolicy;

#[test]
fn force_field_policy_names_are_stable() {
    for (policy, name) in [
        (
            ForceFieldPolicy::Mmff94BondAngleStrict,
            "mmff94_bond_angle_strict",
        ),
        (
            ForceFieldPolicy::Mmff94WithUffFallback,
            "mmff94_with_uff_fallback",
        ),
        (ForceFieldPolicy::UffOnly, "uff_only"),
        (ForceFieldPolicy::Dreiding, "dreiding"),
        (ForceFieldPolicy::None, "none"),
    ] {
        assert_eq!(policy.as_str(), name);
    }
}
