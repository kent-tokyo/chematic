use super::*;

use crate::smarts_explain::{PySubstructureExplanation, explain_config};

impl Mol {
    fn explain_report(
        &self,
        smarts: &str,
        use_chirality: bool,
        max_relaxed_conditions: usize,
        max_attempts: usize,
        visit_budget: u64,
    ) -> PyResult<chematic_smarts::SubstructureExplanation> {
        let config = explain_config(
            use_chirality,
            max_relaxed_conditions,
            max_attempts,
            visit_budget,
        );
        chematic_smarts::explain_smarts(smarts, &self.inner, &config).map_err(|e| {
            crate::errors::malformed("smarts", format!("invalid SMARTS '{smarts}': {e}"))
        })
    }
}

#[pymethods]
impl Mol {
    /// Explain why a SMARTS pattern does or does not match this molecule.
    ///
    /// Uses the same matching as :meth:`has_substructure`. On a miss, each
    /// query atom and bond expression is split into its AND terms (element,
    /// aromaticity, bond order, H count, charge, chirality, ring, isotope,
    /// D/X, recursive SMARTS ...), and the smallest sets of terms (up to
    /// ``max_relaxed_conditions``) whose removal makes the pattern match are
    /// reported with the values the molecule has there::
    ///
    ///     report = chematic.from_smiles("c1ccccc1").explain_substructure("[C]")
    ///     report.status    # "explained"
    ///     print(report.summary)   # ... Matching alternative: [c]
    ///
    /// ``max_attempts`` caps the number of searches and ``visit_budget`` the
    /// work per search; when either runs out the status is
    /// ``"limit_exceeded"`` and ``report.limit`` says which.
    /// Raises ``ValueError`` for invalid SMARTS.
    #[pyo3(signature = (smarts, use_chirality = false, *, max_relaxed_conditions = 3, max_attempts = 4096, visit_budget = 1_000_000))]
    fn explain_substructure(
        &self,
        py: Python<'_>,
        smarts: &str,
        use_chirality: bool,
        max_relaxed_conditions: usize,
        max_attempts: usize,
        visit_budget: u64,
    ) -> PyResult<PySubstructureExplanation> {
        let inner = py.detach(|| {
            self.explain_report(
                smarts,
                use_chirality,
                max_relaxed_conditions,
                max_attempts,
                visit_budget,
            )
        })?;
        Ok(PySubstructureExplanation { inner })
    }

    /// SVG of this molecule for :meth:`explain_substructure`: atoms and
    /// bonds where a dropped condition failed are red, the rest of the
    /// embedding (or of the match) green; atom indices are shown.
    #[pyo3(signature = (smarts, use_chirality = false, *, max_relaxed_conditions = 3, max_attempts = 4096, visit_budget = 1_000_000))]
    fn explain_substructure_svg(
        &self,
        py: Python<'_>,
        smarts: &str,
        use_chirality: bool,
        max_relaxed_conditions: usize,
        max_attempts: usize,
        visit_budget: u64,
    ) -> PyResult<String> {
        py.detach(|| {
            let report = self.explain_report(
                smarts,
                use_chirality,
                max_relaxed_conditions,
                max_attempts,
                visit_budget,
            )?;
            let h = report.highlight();
            Ok(chematic_mol::smarts_explain_svg::explanation_svg(
                &self.inner,
                &h.failed_atoms,
                &h.failed_bonds,
                &h.matched_atoms,
            ))
        })
    }
}
