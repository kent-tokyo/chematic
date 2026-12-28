//! The whole Chemilva test suite, run again through the legacy `chematic_sds` path.

mod consistency {
    use chematic_sds as chemilva_sds;
    include!("../../chemilva-sds/tests/consistency.rs");
}
