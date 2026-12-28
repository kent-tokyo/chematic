//! The whole Chemilva test suite, run again through the legacy `chematic_regulatory` path.

mod international {
    use chematic_regulatory as chemilva_regulatory;
    include!("../../chemilva-regulatory/tests/international.rs");
}

mod mixture {
    use chematic_regulatory as chemilva_regulatory;
    include!("../../chemilva-regulatory/tests/mixture.rs");
}

mod registry {
    use chematic_regulatory as chemilva_regulatory;
    include!("../../chemilva-regulatory/tests/registry.rs");
}

mod screening {
    use chematic_regulatory as chemilva_regulatory;
    include!("../../chemilva-regulatory/tests/screening.rs");
}
