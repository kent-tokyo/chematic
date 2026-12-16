//! PubChem name/identifier resolution for Python (`chematic.resolve`).
//!
//! The Rust side builds requests and parses answers (`chematic-resolver`);
//! the HTTP request itself is made by a Python callable passed in by
//! `chematic._resolver`, so the extension module links no network code.

use std::cell::RefCell;

use chematic_resolver::{
    Candidate, Identifier, Lang, PubChem, Request, ResolveError, Response, Transport,
    TransportError, filter_by_lang,
};
use pyo3::exceptions::{PyConnectionError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

/// Calls `send(url, form) -> (status, body)`; remembers a Python exception
/// raised by `send` so it can be re-raised unchanged.
struct PyTransport<'py> {
    send: Bound<'py, PyAny>,
    error: RefCell<Option<PyErr>>,
}

impl Transport for PyTransport<'_> {
    fn send(&self, request: &Request) -> Result<Response, TransportError> {
        let result = self
            .send
            .call1((request.url.as_str(), request.form.as_deref()))
            .and_then(|r| r.extract::<(u16, String)>());
        result
            .map(|(status, body)| Response { status, body })
            .map_err(|e| {
                let msg = e.to_string();
                *self.error.borrow_mut() = Some(e);
                TransportError(msg)
            })
    }
}

fn provider<'a, 'py>(
    t: &'a PyTransport<'py>,
    base_url: Option<&str>,
) -> PubChem<&'a PyTransport<'py>> {
    match base_url {
        Some(b) => PubChem::with_base_url(t, b),
        None => PubChem::new(t),
    }
}

fn to_py_err(t: &PyTransport<'_>, e: ResolveError) -> PyErr {
    if let Some(err) = t.error.borrow_mut().take() {
        return err;
    }
    match e {
        ResolveError::BadQuery(m) => {
            PyValueError::new_err(format!("PubChem rejected the query: {m}"))
        }
        other => PyConnectionError::new_err(format!("PubChem lookup failed: {other}")),
    }
}

fn candidate_dict<'py>(py: Python<'py>, c: &Candidate) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("cid", c.cid)?;
    d.set_item("iupac_name", c.iupac_name.as_deref())?;
    d.set_item("smiles", c.smiles.as_deref())?;
    d.set_item("connectivity_smiles", c.connectivity_smiles.as_deref())?;
    d.set_item("inchi", c.inchi.as_deref())?;
    d.set_item("inchikey", c.inchikey.as_deref())?;
    d.set_item("molecular_formula", c.molecular_formula.as_deref())?;
    Ok(d)
}

/// Resolve ``query`` through PubChem using ``send`` for HTTP. Internal: use
/// :func:`chematic.resolve`.
#[pyfunction]
#[pyo3(signature = (query, kind, send, base_url=None))]
fn _pubchem_resolve<'py>(
    py: Python<'py>,
    query: &str,
    kind: &str,
    send: Bound<'py, PyAny>,
    base_url: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    let id = Identifier::with_kind(kind, query).ok_or_else(|| {
        PyValueError::new_err(format!("{query:?} is not a valid {kind} identifier"))
    })?;
    let t = PyTransport {
        send,
        error: RefCell::new(None),
    };
    let r = provider(&t, base_url)
        .resolve(&id)
        .map_err(|e| to_py_err(&t, e))?;
    let out = PyDict::new(py);
    out.set_item("query", id.value())?;
    out.set_item("kind", id.kind())?;
    out.set_item("provider", r.provider)?;
    out.set_item("status", r.status.as_str())?;
    out.set_item("total_candidates", r.total_candidates)?;
    let list = PyList::empty(py);
    for c in &r.candidates {
        list.append(candidate_dict(py, c)?)?;
    }
    out.set_item("candidates", list)?;
    Ok(out)
}

/// All PubChem synonyms of ``cid``. Internal: use ``Compound.synonyms``.
#[pyfunction]
#[pyo3(signature = (cid, send, base_url=None))]
fn _pubchem_synonyms(
    cid: u64,
    send: Bound<'_, PyAny>,
    base_url: Option<&str>,
) -> PyResult<Vec<String>> {
    let t = PyTransport {
        send,
        error: RefCell::new(None),
    };
    provider(&t, base_url)
        .synonyms(cid)
        .map_err(|e| to_py_err(&t, e))
}

/// Keep the names written in the script of ``lang`` (``"en"``, ``"ja"``,
/// ``"zh"``, ``"ko"``). Han-only names count as both ``ja`` and ``zh``.
#[pyfunction]
fn _filter_synonyms(names: Vec<String>, lang: &str) -> PyResult<Vec<String>> {
    let lang = Lang::parse(lang).ok_or_else(|| {
        PyValueError::new_err(format!(
            "unsupported language {lang:?}; use en, ja, zh or ko"
        ))
    })?;
    Ok(filter_by_lang(&names, lang)
        .into_iter()
        .map(str::to_string)
        .collect())
}

pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(_pubchem_resolve, m)?)?;
    m.add_function(wrap_pyfunction!(_pubchem_synonyms, m)?)?;
    m.add_function(wrap_pyfunction!(_filter_synonyms, m)?)
}
