use super::{
    BoundsMatrix, InternalCoordinateConstraintError, InternalCoordinateConstraints, Molecule,
    RdkitEmbedError, init_bounds_mat, set_topol_bounds, triangle_smooth_bounds,
};

/// `rdDistGeom.GetMoleculeBoundsMatrix(mh, set15bounds, scaleVDW=False,
/// doTriangleSmoothing, useMacrocycle14config)` (RDKit 2026.09.1) for an
/// explicit-hydrogen molecule from `add_hydrogens`: the N x N matrix with
/// upper bounds above the diagonal and lower bounds below it. As in RDKit,
/// a failed triangle smoothing still returns the (partially smoothed)
/// matrix.
pub fn rdkit_bounds_matrix(
    mh: &Molecule,
    set15bounds: bool,
    do_triangle_smoothing: bool,
    use_macrocycle14config: bool,
) -> Result<Vec<Vec<f64>>, RdkitEmbedError> {
    let view = chematic_smiles::rdkit_mol_view(mh)
        .map_err(|e| RdkitEmbedError::Unsupported(e.to_string()))?;
    let labels = chematic_ff::rdkit_uff::rdkit_uff_atom_labels(mh);
    let n = view.num_atoms();
    let mut m = BoundsMatrix::new(n);
    init_bounds_mat(&mut m);
    set_topol_bounds(
        &view,
        &labels,
        &mut m,
        set15bounds,
        use_macrocycle14config,
        true,
    )?;
    if do_triangle_smoothing {
        triangle_smooth_bounds(&mut m, 0.0);
    }
    let raw = m.raw();
    Ok((0..n).map(|i| raw[i * n..(i + 1) * n].to_vec()).collect())
}

/// RDKit-compatible distance bounds with custom internal coordinates applied
/// before optional triangle smoothing.
pub fn rdkit_bounds_matrix_with_constraints(
    mh: &Molecule,
    constraints: &InternalCoordinateConstraints,
    set15bounds: bool,
    do_triangle_smoothing: bool,
    use_macrocycle14config: bool,
) -> Result<Vec<Vec<f64>>, RdkitEmbedError> {
    constraints.validate(mh)?;
    let view = chematic_smiles::rdkit_mol_view(mh)
        .map_err(|e| RdkitEmbedError::Unsupported(e.to_string()))?;
    let labels = chematic_ff::rdkit_uff::rdkit_uff_atom_labels(mh);
    let n = view.num_atoms();
    let mut matrix = BoundsMatrix::new(n);
    init_bounds_mat(&mut matrix);
    set_topol_bounds(
        &view,
        &labels,
        &mut matrix,
        set15bounds,
        use_macrocycle14config,
        true,
    )?;
    constraints.apply(&mut matrix)?;
    if do_triangle_smoothing && !triangle_smooth_bounds(&mut matrix, 0.0) {
        return Err(InternalCoordinateConstraintError::TriangleSmoothingFailed.into());
    }
    let raw = matrix.raw();
    Ok((0..n)
        .map(|row| raw[row * n..(row + 1) * n].to_vec())
        .collect())
}
