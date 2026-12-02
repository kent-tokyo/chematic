//! CML text readers exposed to Python.
use super::serialized_input::{owned_serialized_text, serialized_text};
use crate::Mol;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::sync::Arc;

type CmlWith3d = (Mol, Option<Vec<Vec<f64>>>);

/// Retain a bounded XML 1.0 document with one CML-namespace molecule root.
/// Returns exact UTF-8 source; unknown content/stereo are retained opaquely,
/// not chemically interpreted. Rejects nested molecules, DTDs and invalid XML.
#[pyfunction]
pub(super) fn roundtrip_cml_source(
    #[pyo3(from_py_with = owned_serialized_text)] text: String,
) -> PyResult<String> {
    chematic_mol::roundtrip_cml_source(&text)
        .map_err(|error| PyValueError::new_err(error.to_string()))
}

/// Parse one CML molecule and return ``(Mol, coords_or_none)`` in source order.
/// Cartesian Angstrom coordinates must be complete and finite on every atom,
/// or absent on all atoms. No geometry is generated. Requires unique atom IDs.
/// Resolves CML namespace prefixes and excludes foreign subtrees/attributes.
/// Graph references may precede atoms. XML metadata/schema and coordinate stereo
/// are not interpreted; this projection does not retain opaque source fields.
#[pyfunction]
pub(super) fn from_cml_with_3d(
    #[pyo3(from_py_with = owned_serialized_text)] cml_str: String,
) -> PyResult<CmlWith3d> {
    let limits = chematic_mol::CmlParseLimits {
        max_input_bytes: 16 * 1024 * 1024,
        max_atoms: 100_000,
        ..Default::default()
    };
    chematic_mol::parse_cml_with_3d_with_limits(&cml_str, &limits)
        .map(|(mol, coords)| {
            (
                Mol {
                    num_rings_cache: Default::default(),
                    inner: Arc::new(mol),
                    props: Default::default(),
                },
                coords.map(|rows| rows.into_iter().map(|row| row.to_vec()).collect()),
            )
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Parse a Chemical Markup Language (CML) string into a ``Mol`` object.
///
/// Raises ``ValueError`` on parse failure.
///
///     with open("molecule.cml") as f:
///         mol = chematic.from_cml(f.read())
///
/// Accepts ``str`` or UTF-8 ``bytes``; malformed UTF-8 raises ``UnicodeDecodeError``.
#[pyfunction]
pub(super) fn from_cml(
    #[pyo3(from_py_with = owned_serialized_text)] cml_str: String,
) -> PyResult<Mol> {
    chematic_mol::parse_cml(&cml_str)
        .map(|(mol, _coords)| Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(mol),
            props: Default::default(),
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Parse a structurally valid, non-empty CML string into a ``Mol`` object.
///
/// Unlike :func:`from_cml`, this opt-in entry point rejects missing molecules,
/// empty molecules, and mismatched or unclosed XML elements.
///
/// Accepts ``str`` or UTF-8 ``bytes``; malformed UTF-8 raises ``UnicodeDecodeError``.
#[pyfunction]
pub(super) fn from_cml_strict(
    #[pyo3(from_py_with = owned_serialized_text)] cml_str: String,
) -> PyResult<Mol> {
    chematic_mol::parse_cml_strict(&cml_str)
        .map(|(mol, _coords)| Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(mol),
            props: Default::default(),
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Read a one-step CML Reaction with graph-only molecular components.
#[pyfunction]
pub(super) fn parse_cml_reaction<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let doc = chematic_mol::parse_cml_reaction(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&doc).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write a graph-only one-step CML Reaction.
#[pyfunction]
pub(super) fn write_cml_reaction(py: Python<'_>, document: &Bound<'_, PyDict>) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (document,), Some(&kwargs))?
        .extract()?;
    let doc: chematic_rxn::ReactionDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_cml_reaction(&doc).map_err(PyValueError::new_err)
}

/// Read a CML reaction with atom-ordered 2D and/or 3D coordinates.
#[pyfunction]
pub(super) fn parse_cml_reaction_geometry<'py>(
    py: Python<'py>,
    #[pyo3(from_py_with=serialized_text)] text: &str,
) -> PyResult<Bound<'py, PyAny>> {
    let doc = chematic_mol::parse_cml_reaction_geometry(text).map_err(PyValueError::new_err)?;
    let json = serde_json::to_string(&doc).map_err(|e| PyValueError::new_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (json,))
}

/// Write a CML reaction with atom-ordered 2D and/or 3D coordinates.
#[pyfunction]
pub(super) fn write_cml_reaction_geometry(
    py: Python<'_>,
    document: &Bound<'_, PyDict>,
) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (document,), Some(&kwargs))?
        .extract()?;
    let doc: chematic_mol::CmlReactionDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_cml_reaction_geometry(&doc).map_err(PyValueError::new_err)
}

/// Write a graph-only CML reaction with direct molecule list children.
#[pyfunction]
pub(super) fn write_cml_reaction_direct(
    py: Python<'_>,
    document: &Bound<'_, PyDict>,
) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (document,), Some(&kwargs))?
        .extract()?;
    let doc: chematic_rxn::ReactionDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_cml_reaction_direct(&doc).map_err(PyValueError::new_err)
}

/// Write a rich CML reaction with direct molecule list children.
#[pyfunction]
pub(super) fn write_cml_reaction_geometry_direct(
    py: Python<'_>,
    document: &Bound<'_, PyDict>,
) -> PyResult<String> {
    let kwargs = PyDict::new(py);
    kwargs.set_item("allow_nan", false)?;
    let json: String = py
        .import("json")?
        .call_method("dumps", (document,), Some(&kwargs))?
        .extract()?;
    let doc: chematic_mol::CmlReactionDocument =
        serde_json::from_str(&json).map_err(|e| PyValueError::new_err(e.to_string()))?;
    chematic_mol::write_cml_reaction_geometry_direct(&doc).map_err(PyValueError::new_err)
}
