use chematic_3d::{O3AError, RdkitDescriptorError};

#[test]
fn type_assignment_and_unsupported_element_messages() {
    let o3a = O3AError::TypeAssignment(chematic_ff::AssignError::ComplexAromaticity);
    assert!(
        o3a.to_string()
            .starts_with("MMFF94 type assignment failed: ")
    );
    let descriptor = RdkitDescriptorError::UnsupportedElement {
        atom_index: 3,
        atomic_number: 200,
    };
    let text = descriptor.to_string();
    assert!(text.contains('3') && text.contains("200"), "{text}");
}
