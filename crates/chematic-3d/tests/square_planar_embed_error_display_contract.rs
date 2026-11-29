//! A wrapped RDKit embedding failure keeps the underlying message.
use chematic_3d::rdkit_embed::RdkitEmbedError;
use chematic_3d::square_planar_embedding::SquarePlanarEmbedError;

#[test]
fn wrapped_embedding_failure_display_includes_the_inner_message() {
    let inner = RdkitEmbedError::Failed;
    let error = SquarePlanarEmbedError::Embed(RdkitEmbedError::Failed);
    assert_eq!(
        error.to_string(),
        format!("square-planar embedding failed: {inner}")
    );
}
