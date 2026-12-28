//! The whole Chemilva test suite, run again through the legacy `chematic_ghs` path.

mod classifications {
    use chematic_ghs as chemilva_ghs;
    include!("../../chemilva-ghs/tests/classifications.rs");
}

mod nite_integration {
    use chematic_ghs as chemilva_ghs;
    include!("../../chemilva-ghs/tests/nite_integration.rs");
}
