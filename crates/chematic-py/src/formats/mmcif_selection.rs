//! Reusable parsed mmCIF structure with a common atom-selection API.
use super::mmcif_structure::{contact_dicts, structure_error};
use super::*;

use chematic_core::Element;
use chematic_mol::{
    MmcifAltLocFilter, MmcifMacromolecule, MmcifMoleculeKind, MmcifParseLimits, MmcifPolymerKind,
    MmcifSelection, MmcifSelectionQuery, parse_mmcif_macromolecule_with_limits,
};
use pyo3::types::PyTuple;

/// A parsed mmCIF data block kept in memory for repeated selection and
/// analysis. Atom and residue indices are zero-based source ``_atom_site``
/// rows and residues, the same indices used by :func:`parse_mmcif_structure`.
#[pyclass(name = "MmcifStructure", module = "chematic", frozen)]
pub(super) struct PyMmcifStructure {
    pub(super) inner: Arc<MmcifMacromolecule>,
}

/// A set of source atom rows of one :class:`MmcifStructure`.
#[pyclass(name = "MmcifSelection", module = "chematic", frozen)]
pub(super) struct PyMmcifSelection {
    pub(super) structure: Arc<MmcifMacromolecule>,
    pub(super) inner: MmcifSelection,
}

fn strings(value: Option<&Bound<'_, PyAny>>, name: &str) -> PyResult<Vec<String>> {
    let Some(value) = value.filter(|value| !value.is_none()) else {
        return Ok(Vec::new());
    };
    if let Ok(text) = value.extract::<String>() {
        return Ok(vec![text]);
    }
    value
        .extract::<Vec<String>>()
        .map_err(|_| PyValueError::new_err(format!("{name} must be a string or list of strings")))
}

fn parsed<T>(
    value: Option<&Bound<'_, PyAny>>,
    name: &str,
    parse: impl Fn(&str) -> Option<T>,
) -> PyResult<Vec<T>> {
    strings(value, name)?
        .iter()
        .map(|item| {
            parse(item).ok_or_else(|| PyValueError::new_err(format!("unknown {name} {item:?}")))
        })
        .collect()
}

fn range(value: Option<&Bound<'_, PyAny>>, name: &str) -> PyResult<Option<(i64, i64)>> {
    let Some(value) = value.filter(|value| !value.is_none()) else {
        return Ok(None);
    };
    if let Ok(number) = value.extract::<i64>() {
        return Ok(Some((number, number)));
    }
    let pair = value.extract::<(i64, i64)>().map_err(|_| {
        PyValueError::new_err(format!("{name} must be an int or (start, end) pair"))
    })?;
    if pair.0 > pair.1 {
        return Err(PyValueError::new_err(format!("{name} start exceeds end")));
    }
    Ok(Some(pair))
}

impl PyMmcifStructure {
    fn wrap(&self, inner: MmcifSelection) -> PyMmcifSelection {
        PyMmcifSelection {
            structure: self.inner.clone(),
            inner,
        }
    }

    pub(super) fn own<'a>(&self, selection: &'a PyMmcifSelection) -> PyResult<&'a MmcifSelection> {
        if Arc::ptr_eq(&self.inner, &selection.structure) {
            Ok(&selection.inner)
        } else {
            Err(PyValueError::new_err(
                "the selection belongs to a different MmcifStructure",
            ))
        }
    }
}

#[pymethods]
impl PyMmcifStructure {
    /// Parse the first data block once, including entity, sequence,
    /// assembly, connection and secondary-structure records.
    #[staticmethod]
    #[pyo3(signature = (text, *, max_input_bytes=None, max_atoms=None, max_line_len=None))]
    fn from_text(
        py: Python<'_>,
        text: &str,
        max_input_bytes: Option<usize>,
        max_atoms: Option<usize>,
        max_line_len: Option<usize>,
    ) -> PyResult<Self> {
        let mut limits = MmcifParseLimits::default();
        if let Some(value) = max_input_bytes {
            limits.max_input_bytes = value;
        }
        if let Some(value) = max_atoms {
            limits.max_atoms = value;
        }
        if let Some(value) = max_line_len {
            limits.max_line_len = value;
        }
        let inner = py
            .detach(|| parse_mmcif_macromolecule_with_limits(text, &limits))
            .map_err(structure_error)?;
        Ok(Self {
            inner: Arc::new(inner),
        })
    }

    #[getter]
    fn atom_count(&self) -> usize {
        self.inner.structure().document().parsed.atoms.len()
    }

    #[getter]
    fn residue_count(&self) -> usize {
        self.inner.structure().document().residues.len()
    }

    /// Deposited model numbers in first-seen order.
    fn model_numbers(&self) -> Vec<i32> {
        self.inner.model_numbers()
    }

    /// Atoms, residues and identifiers, as returned by
    /// :func:`parse_mmcif_structure`.
    fn document<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        mmcif_residues::mmcif_residues_to_pydict(py, self.inner.structure().document())
    }

    /// ``"polymer"``, ``"branched"``, ``"ligand"``, ``"water"`` or ``"metal"``.
    fn molecule_kind(&self, residue_index: usize) -> PyResult<&'static str> {
        self.inner
            .molecule_kind(residue_index)
            .map(MmcifMoleculeKind::as_str)
            .map_err(structure_error)
    }

    /// ``"protein"``, ``"dna"``, ``"rna"``, ``"hybrid"``, ``"other"`` or
    /// ``None`` for a non-polymer residue.
    fn polymer_type(&self, residue_index: usize) -> PyResult<Option<&'static str>> {
        self.inner
            .polymer_kind(residue_index)
            .map(|kind| kind.map(MmcifPolymerKind::as_str))
            .map_err(structure_error)
    }

    /// Every atom row in every model.
    fn all(&self) -> PyMmcifSelection {
        self.wrap(self.inner.all_atoms())
    }

    /// A selection of explicit source atom rows.
    fn selection(&self, atom_indices: Vec<usize>) -> PyResult<PyMmcifSelection> {
        let selection = MmcifSelection::from_atom_indices(atom_indices);
        self.inner
            .selection_residues(&selection)
            .map_err(structure_error)?;
        Ok(self.wrap(selection))
    }

    /// Select atom rows matching every given filter. String filters take
    /// one value or a list (any value matches). ``chain`` is the author
    /// chain ID, ``label_chain`` the label chain ID; ``residues`` and
    /// ``label_seq`` take one number or an inclusive ``(start, end)``.
    /// ``alt_id=None`` keeps every alternate location; a code keeps
    /// unlabelled rows and that code; ``first_alt=True`` keeps the first
    /// code of each residue.
    #[pyo3(signature = (*, kind=None, polymer_type=None, chain=None, label_chain=None,
        residues=None, label_seq=None, component=None, atom_name=None, element=None,
        model=None, alt_id=None, first_alt=false))]
    #[allow(clippy::too_many_arguments)]
    fn select(
        &self,
        kind: Option<&Bound<'_, PyAny>>,
        polymer_type: Option<&Bound<'_, PyAny>>,
        chain: Option<&Bound<'_, PyAny>>,
        label_chain: Option<&Bound<'_, PyAny>>,
        residues: Option<&Bound<'_, PyAny>>,
        label_seq: Option<&Bound<'_, PyAny>>,
        component: Option<&Bound<'_, PyAny>>,
        atom_name: Option<&Bound<'_, PyAny>>,
        element: Option<&Bound<'_, PyAny>>,
        model: Option<i32>,
        alt_id: Option<String>,
        first_alt: bool,
    ) -> PyResult<PyMmcifSelection> {
        let mut query = MmcifSelectionQuery::new();
        query.kinds = parsed(kind, "kind", MmcifMoleculeKind::parse)?;
        query.polymer_kinds = parsed(polymer_type, "polymer_type", MmcifPolymerKind::parse)?;
        query.chains = strings(chain, "chain")?;
        query.label_chains = strings(label_chain, "label_chain")?;
        query.residue_range = range(residues, "residues")?.map(|(a, b)| a..=b);
        query.label_seq_range = range(label_seq, "label_seq")?.map(|(a, b)| a..=b);
        query.components = strings(component, "component")?;
        query.atom_names = strings(atom_name, "atom_name")?;
        query.elements = parsed(element, "element", Element::from_symbol)?;
        query.model_num = model;
        query.alt_loc = match (alt_id, first_alt) {
            (Some(_), true) => {
                return Err(PyValueError::new_err("pass either alt_id or first_alt"));
            }
            (Some(code), false) => MmcifAltLocFilter::Only(code),
            (None, true) => MmcifAltLocFilter::First,
            (None, false) => MmcifAltLocFilter::All,
        };
        let selection = self.inner.select(&query).map_err(structure_error)?;
        Ok(self.wrap(selection))
    }

    /// Nearest atom pair for each residue near ``selection`` (inclusive
    /// cutoff, same model only), in source residue order. ``among`` limits
    /// the neighbor atoms. Keys match :func:`mmcif_residue_contacts`.
    #[pyo3(signature = (selection, cutoff=4.0, *, among=None))]
    fn contacts<'py>(
        &self,
        py: Python<'py>,
        selection: &PyMmcifSelection,
        cutoff: f64,
        among: Option<PyRef<'_, PyMmcifSelection>>,
    ) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let query = self.own(selection)?;
        let among = among.as_deref().map(|other| self.own(other)).transpose()?;
        let contacts = py
            .detach(|| self.inner.selection_contacts(query, among, cutoff))
            .map_err(structure_error)?;
        contact_dicts(py, contacts)
    }

    fn __repr__(&self) -> String {
        format!(
            "MmcifStructure(atoms={}, residues={})",
            self.atom_count(),
            self.residue_count()
        )
    }
}

impl PyMmcifSelection {
    fn combine(
        &self,
        other: &Self,
        op: fn(&MmcifSelection, &MmcifSelection) -> MmcifSelection,
    ) -> PyResult<Self> {
        if !Arc::ptr_eq(&self.structure, &other.structure) {
            return Err(PyValueError::new_err(
                "selections belong to different MmcifStructure objects",
            ));
        }
        Ok(Self {
            structure: self.structure.clone(),
            inner: op(&self.inner, &other.inner),
        })
    }
}

#[pymethods]
impl PyMmcifSelection {
    /// Ascending zero-based source ``_atom_site`` rows.
    #[getter]
    fn atom_indices(&self) -> Vec<usize> {
        self.inner.atom_indices().to_vec()
    }

    /// Source residues with at least one selected atom, ascending.
    #[getter]
    fn residue_indices(&self) -> PyResult<Vec<usize>> {
        self.structure
            .selection_residues(&self.inner)
            .map_err(structure_error)
    }

    fn union(&self, other: &Self) -> PyResult<Self> {
        self.combine(other, MmcifSelection::union)
    }

    fn intersection(&self, other: &Self) -> PyResult<Self> {
        self.combine(other, MmcifSelection::intersection)
    }

    fn difference(&self, other: &Self) -> PyResult<Self> {
        self.combine(other, MmcifSelection::difference)
    }

    fn __or__(&self, other: &Self) -> PyResult<Self> {
        self.union(other)
    }

    fn __and__(&self, other: &Self) -> PyResult<Self> {
        self.intersection(other)
    }

    fn __sub__(&self, other: &Self) -> PyResult<Self> {
        self.difference(other)
    }

    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        other.cast::<Self>().is_ok_and(|other| {
            let other = other.get();
            Arc::ptr_eq(&self.structure, &other.structure) && self.inner == other.inner
        })
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    fn __bool__(&self) -> bool {
        !self.inner.is_empty()
    }

    fn __contains__(&self, atom_index: usize) -> bool {
        self.inner.contains(atom_index)
    }

    fn __iter__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyTuple::new(py, self.inner.atom_indices())?
            .as_any()
            .try_iter()
            .map(Bound::into_any)
    }

    fn __repr__(&self) -> String {
        format!("MmcifSelection(atoms={})", self.inner.len())
    }
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyMmcifStructure>()?;
    m.add_class::<PyMmcifSelection>()?;
    #[cfg(feature = "trajectory")]
    super::mmcif_trajectory::register(m)?;
    Ok(())
}
