//! Many reaction templates compiled once, judged against many molecules.
use std::sync::Arc;

use chematic_rxn::{MoleculeHits, ReactionTemplateSet, TemplateProfile};
use pyo3::prelude::*;
use rayon::prelude::*;

use crate::Mol;

/// `(template, slot)` pairs matched by one molecule.
type Slots = Vec<(usize, usize)>;

/// Reaction templates (SMIRKS) compiled once and judged against many
/// molecules: which templates a molecule is a reactant of, and which
/// templates can run on a pool of molecules.
///
/// ``set.get_reactant_slots(mol)`` lists every ``(template, slot)`` whose
/// reactant template matches ``mol`` (for one template, RDKit's
/// ``isMoleculeReactantOfReaction`` ``which`` list). ``profile="native"``
/// follows chematic's ``run_reactants`` (reactant ``@``/``@@`` must hold);
/// ``profile="rdkit"`` follows RDKit's ``IsMoleculeReactant`` /
/// ``RunReactants`` matching.
#[pyclass(name = "ReactionTemplateSet", module = "chematic", frozen)]
struct PyReactionTemplateSet {
    inner: Arc<ReactionTemplateSet>,
}

#[pymethods]
impl PyReactionTemplateSet {
    /// Compile ``templates``; raises ``ValueError`` naming the first
    /// template that does not compile.
    #[new]
    #[pyo3(signature = (templates, profile="native"))]
    fn new(templates: Vec<String>, profile: &str) -> PyResult<Self> {
        let profile = match profile {
            "native" => TemplateProfile::Native,
            "rdkit" => TemplateProfile::Rdkit,
            other => {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "profile must be 'native' or 'rdkit', got {other:?}"
                )));
            }
        };
        let set = ReactionTemplateSet::from_smirks(&templates, profile)
            .map_err(|e| crate::errors::malformed("smirks", e.to_string()))?;
        Ok(Self {
            inner: Arc::new(set),
        })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Number of reactant templates of template ``index``.
    fn num_reactant_templates(&self, index: usize) -> PyResult<usize> {
        self.inner
            .reactant_count(index)
            .ok_or_else(|| pyo3::exceptions::PyIndexError::new_err("template index out of range"))
    }

    /// Ascending ``(template, slot)`` pairs whose reactant template matches
    /// ``mol``.
    fn get_reactant_slots(&self, py: Python<'_>, mol: &Mol) -> Slots {
        let (set, m) = (&self.inner, &mol.inner);
        py.detach(|| slots(set, &set.hits(m)))
    }

    /// Ascending indices of the templates ``mol`` is a reactant of (RDKit
    /// ``rxn.IsMoleculeReactant(mol)`` for each template).
    fn get_reactant_of(&self, py: Python<'_>, mol: &Mol) -> Vec<usize> {
        let (set, m) = (&self.inner, &mol.inner);
        py.detach(|| set.reactant_of(m))
    }

    /// :meth:`get_reactant_slots` for every molecule, in parallel with the
    /// GIL released. ``n_threads=None`` uses all cores.
    #[pyo3(signature = (mols, n_threads=None))]
    fn get_reactant_slots_many(
        &self,
        py: Python<'_>,
        mols: Vec<PyRef<'_, Mol>>,
        n_threads: Option<usize>,
    ) -> PyResult<Vec<Slots>> {
        let targets: Vec<Arc<chematic_core::Molecule>> =
            mols.iter().map(|m| m.inner.clone()).collect();
        let set = &self.inner;
        crate::smarts_set::run_parallel(py, n_threads, || {
            targets
                .par_iter()
                .map(|m| slots(set, &set.hits(m)))
                .collect()
        })
    }

    /// Parse each SMILES and return its :meth:`get_reactant_slots`, in
    /// parallel with the GIL released; ``None`` for a SMILES that does not
    /// parse.
    #[pyo3(signature = (smiles, n_threads=None))]
    fn get_reactant_slots_smiles(
        &self,
        py: Python<'_>,
        smiles: Vec<String>,
        n_threads: Option<usize>,
    ) -> PyResult<Vec<Option<Slots>>> {
        let set = &self.inner;
        crate::smarts_set::run_parallel(py, n_threads, || {
            smiles
                .par_iter()
                .map(|s| {
                    chematic_smiles::parse(s)
                        .ok()
                        .map(|m| slots(set, &set.hits(&m)))
                })
                .collect()
        })
    }

    /// Templates that can run on the pool ``mols``: every reactant slot is
    /// matched by at least one pool molecule. Returns ascending
    /// ``(template, candidates)`` pairs, where ``candidates[slot]`` lists the
    /// pool indices matching that slot.
    #[pyo3(signature = (mols, n_threads=None))]
    fn get_applicable_to_pool(
        &self,
        py: Python<'_>,
        mols: Vec<PyRef<'_, Mol>>,
        n_threads: Option<usize>,
    ) -> PyResult<Vec<(usize, Vec<Vec<usize>>)>> {
        let targets: Vec<Arc<chematic_core::Molecule>> =
            mols.iter().map(|m| m.inner.clone()).collect();
        let set = &self.inner;
        crate::smarts_set::run_parallel(py, n_threads, || {
            let hits: Vec<MoleculeHits> = targets.par_iter().map(|m| set.hits(m)).collect();
            set.applicable_from_hits(&hits)
                .into_iter()
                .map(|a| (a.template, a.candidates))
                .collect()
        })
    }

    fn __repr__(&self) -> String {
        format!("ReactionTemplateSet({} templates)", self.inner.len())
    }
}

fn slots(set: &ReactionTemplateSet, hits: &MoleculeHits) -> Slots {
    set.slots_of(hits)
        .into_iter()
        .map(|s| (s.template, s.slot))
        .collect()
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyReactionTemplateSet>()
}
