//! RDKit-compatible BRICS and RECAP (`rdkit.Chem.BRICS`, `rdkit.Chem.Recap`).
//! The Python wrappers in `chematic/_fragmentation.py` add RDKit's node API.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use chematic_rxn::fragmentation as frag;

use crate::Mol;

fn err(e: frag::FragmentationError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

type PyBricsBond = ((u32, u32), (String, String));

/// ``BRICS.FindBRICSBonds(mol)``: ``[((a, b), (label_a, label_b)), ...]``
/// in RDKit's order.
#[pyfunction]
fn find_brics_bonds(mol: &Mol) -> Vec<PyBricsBond> {
    frag::find_brics_bonds(&mol.inner)
        .into_iter()
        .map(|b| (b.atoms, b.labels))
        .collect()
}

/// ``BRICS.BreakBRICSBonds(mol, bonds)``: one molecule with every given
/// bond (default: every BRICS bond) cut and capped by ``[n*]`` dummies.
#[pyfunction]
#[pyo3(signature = (mol, bonds=None))]
fn break_brics_bonds(mol: &Mol, bonds: Option<Vec<PyBricsBond>>) -> PyResult<Mol> {
    let bonds: Option<Vec<frag::BricsBond>> = bonds.map(|v| {
        v.into_iter()
            .map(|(atoms, labels)| frag::BricsBond { atoms, labels })
            .collect()
    });
    frag::break_brics_bonds(&mol.inner, bonds.as_deref())
        .map(Mol::bare)
        .map_err(err)
}

/// Backend of :func:`chematic.brics_decompose`: sorted ``(smiles, Mol)``.
#[pyfunction]
#[pyo3(signature = (mol, min_fragment_size=1, keep_non_leaf_nodes=false, single_pass=false, only_use_reactions=None))]
fn _brics_decompose(
    mol: &Mol,
    min_fragment_size: usize,
    keep_non_leaf_nodes: bool,
    single_pass: bool,
    only_use_reactions: Option<Vec<(usize, usize)>>,
) -> PyResult<Vec<(String, Mol)>> {
    let mut o = frag::BricsDecomposeOptions::default();
    o.min_fragment_size = min_fragment_size;
    o.keep_non_leaf_nodes = keep_non_leaf_nodes;
    o.single_pass = single_pass;
    o.only_use_reactions = only_use_reactions;
    frag::brics_decompose_molecules(&mol.inner, &o)
        .map(|v| v.into_iter().map(|(s, m)| (s, Mol::bare(m))).collect())
        .map_err(err)
}

type PyRecapNode = (String, Mol, Vec<usize>, Vec<usize>);

/// Backend of :func:`chematic.recap_decompose`: every node as
/// ``(smiles, Mol, child indices, parent indices)``; node 0 is the input.
#[pyfunction]
#[pyo3(signature = (mol, min_fragment_size=0, only_use_reactions=None))]
fn _recap_decompose(
    mol: &Mol,
    min_fragment_size: usize,
    only_use_reactions: Option<Vec<usize>>,
) -> PyResult<Vec<PyRecapNode>> {
    let mut o = frag::RecapOptions::default();
    o.min_fragment_size = min_fragment_size;
    o.only_use_reactions = only_use_reactions;
    let h = frag::recap_decompose(&mol.inner, &o).map_err(err)?;
    Ok(h.nodes
        .into_iter()
        .map(|n| (n.smiles, Mol::bare(n.molecule), n.children, n.parents))
        .collect())
}

/// The BRICS reaction SMARTS grouped as ``BRICS.smartsGps``.
#[pyfunction]
fn brics_reaction_smarts() -> Vec<Vec<String>> {
    frag::brics_reaction_smarts().to_vec()
}

/// The 12 RECAP reaction SMARTS (``Recap.reactionDefs``).
#[pyfunction]
fn recap_reaction_smarts() -> Vec<&'static str> {
    frag::RECAP_REACTION_SMARTS.to_vec()
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_pyfunctions!(
        m,
        find_brics_bonds,
        break_brics_bonds,
        _brics_decompose,
        _recap_decompose,
        brics_reaction_smarts,
        recap_reaction_smarts
    )
}
