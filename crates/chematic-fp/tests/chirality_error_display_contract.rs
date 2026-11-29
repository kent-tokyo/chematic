use chematic_fp::{RdkitAtomPairError, RdkitTorsionError};
use chematic_smiles::RdkitSmilesError;

#[test]
fn chirality_errors_name_their_fingerprint() {
    let inner = || RdkitSmilesError::Unsupported("probe".into());
    assert!(
        RdkitAtomPairError::Chirality(inner())
            .to_string()
            .starts_with("Atom Pair chirality: ")
    );
    assert!(
        RdkitTorsionError::Chirality(inner())
            .to_string()
            .starts_with("Topological Torsion chirality: ")
    );
}
