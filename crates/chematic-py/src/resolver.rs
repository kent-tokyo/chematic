//! PubChem name/identifier resolution for Python (`chematic.resolve`).
//!
//! The Rust side builds requests and parses answers (`chematic-resolver`);
//! the HTTP request itself is made by a Python callable passed in by
//! `chematic._resolver`, so the extension module links no network code.

use std::borrow::Cow;
use std::cell::RefCell;

use chematic_resolver::{
    Candidate, DictEntry, Dictionary, Identifier, Lang, PubChem, Request, ResolveError, Response,
    Transport, TransportError, filter_by_lang,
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

/// Offline name dictionary (internal; see ``chematic.resolve(provider="local")``).
#[pyclass(
    name = "_NameDictionary",
    module = "chematic",
    frozen,
    skip_from_py_object
)]
pub struct PyNameDictionary {
    inner: Cow<'static, Dictionary>,
}

fn entry_dict<'py>(py: Python<'py>, e: &DictEntry) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("id", &e.id)?;
    d.set_item("inchikeys", &e.inchikeys)?;
    d.set_item("smiles", &e.smiles)?;
    d.set_item("cas", &e.cas)?;
    d.set_item("cids", &e.cids)?;
    Ok(d)
}

#[pymethods]
impl PyNameDictionary {
    #[new]
    fn new(names: &str, compounds: &str) -> PyResult<Self> {
        Dictionary::from_tsv(names, compounds)
            .map(|inner| PyNameDictionary {
                inner: Cow::Owned(inner),
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// The English dictionary built into the extension (parsed on first use).
    #[staticmethod]
    fn english() -> Self {
        PyNameDictionary {
            inner: Cow::Borrowed(Dictionary::english()),
        }
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }

    /// Entries whose name equals ``name`` (after normalisation).
    fn lookup<'py>(&self, py: Python<'py>, name: &str) -> PyResult<Vec<Bound<'py, PyDict>>> {
        self.inner
            .lookup(name)
            .into_iter()
            .map(|e| entry_dict(py, e))
            .collect()
    }

    /// Names recorded for ``inchikey`` (optionally one language).
    #[pyo3(signature = (inchikey, lang=None))]
    fn names_for_inchikey(&self, inchikey: &str, lang: Option<&str>) -> PyResult<Vec<String>> {
        let lang = match lang {
            None => None,
            Some(l) => Some(Lang::parse(l).ok_or_else(|| {
                PyValueError::new_err(format!("unsupported language {l:?}; use ja, zh or ko"))
            })?),
        };
        Ok(self
            .inner
            .names_for_inchikey(inchikey, lang)
            .into_iter()
            .map(str::to_string)
            .collect())
    }
}

/// Resolve ``query`` through PubChem using ``send`` for HTTP. Internal: use
/// :func:`chematic.resolve`. With ``dictionary``, names found there are
/// looked up by InChIKey only.
#[pyfunction]
#[pyo3(signature = (query, kind, send, base_url=None, dictionary=None))]
fn _pubchem_resolve<'py>(
    py: Python<'py>,
    query: &str,
    kind: &str,
    send: Bound<'py, PyAny>,
    base_url: Option<&str>,
    dictionary: Option<PyRef<'py, PyNameDictionary>>,
) -> PyResult<Bound<'py, PyDict>> {
    let id = Identifier::with_kind(kind, query).ok_or_else(|| {
        PyValueError::new_err(format!("{query:?} is not a valid {kind} identifier"))
    })?;
    let t = PyTransport {
        send,
        error: RefCell::new(None),
    };
    let pc = provider(&t, base_url);
    let r = match &dictionary {
        Some(d) => pc.resolve_with_dictionary(&d.inner, &id),
        None => pc.resolve(&id),
    }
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
    m.add_class::<PyNameDictionary>()?;
    m.add_function(wrap_pyfunction!(_pubchem_resolve, m)?)?;
    m.add_function(wrap_pyfunction!(_pubchem_synonyms, m)?)?;
    m.add_function(wrap_pyfunction!(_filter_synonyms, m)?)
}
