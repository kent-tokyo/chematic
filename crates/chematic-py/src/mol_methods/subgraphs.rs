use super::*;

#[pymethods]
impl Mol {
    /// RDKit FindAllSubgraphsOfLengthN: connected (possibly branched) bond
    /// sets of `length` bonds in RDKit's order. Indices refer to the
    /// sanitized RDKit model. More than 1,000,000 results raise ValueError.
    #[pyo3(signature=(length, *, use_hs=false, rooted_at_atom=None))]
    fn rdkit_subgraphs_of_length(
        &self,
        length: usize,
        use_hs: bool,
        rooted_at_atom: Option<usize>,
    ) -> PyResult<Vec<Vec<usize>>> {
        let mut params = chematic_smiles::RdkitSubgraphParams::default();
        params.use_hs = use_hs;
        params.rooted_at_atom = rooted_at_atom;
        chematic_smiles::rdkit_subgraphs_of_length(&self.inner, length, &params)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// RDKit FindUniqueSubgraphsOfLengthN: the first subgraph of each
    /// topological class (RDKit's path discriminators).
    #[pyo3(signature=(length, *, use_hs=false, use_bo=true, rooted_at_atom=None))]
    fn rdkit_unique_subgraphs_of_length(
        &self,
        length: usize,
        use_hs: bool,
        use_bo: bool,
        rooted_at_atom: Option<usize>,
    ) -> PyResult<Vec<Vec<usize>>> {
        let mut params = chematic_smiles::RdkitSubgraphParams::default();
        params.use_hs = use_hs;
        params.rooted_at_atom = rooted_at_atom;
        chematic_smiles::rdkit_unique_subgraphs_of_length(&self.inner, length, use_bo, &params)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// RDKit CanonicalRankAtoms. `break_ties=False` gives symmetry classes.
    /// Indices refer to the sanitized RDKit model.
    #[pyo3(signature=(*, break_ties=true, include_chirality=true, include_isotopes=true))]
    fn rdkit_canonical_rank_atoms(
        &self,
        break_ties: bool,
        include_chirality: bool,
        include_isotopes: bool,
    ) -> PyResult<Vec<u32>> {
        let mut params = chematic_smiles::RdkitRankParams::default();
        params.break_ties = break_ties;
        params.include_chirality = include_chirality;
        params.include_isotopes = include_isotopes;
        chematic_smiles::rdkit_canonical_rank_atoms(&self.inner, &params)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }
}
