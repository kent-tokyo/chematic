//! An unsupported POSCAR section renders its detail.
use chematic_crystal::PoscarError;

#[test]
fn unsupported_section_renders_its_detail() {
    let err = PoscarError::UnsupportedSection {
        detail: "ion velocities".into(),
    };
    assert_eq!(err.to_string(), "unsupported section: ion velocities");
}
