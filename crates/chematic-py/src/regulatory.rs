//! Python uses the same indexed, offline Rust catalog as the CLI and facade.
use chematic_regulatory::{Catalog, Identifier};
use pyo3::{exceptions::PyValueError, prelude::*};

#[pyclass(name = "_RegulatoryCatalog", frozen, skip_from_py_object)]
struct PyRegulatoryCatalog {
    local: Option<Catalog>,
}

impl PyRegulatoryCatalog {
    fn catalog(&self) -> PyResult<&Catalog> {
        match &self.local {
            Some(c) => Ok(c),
            None => Catalog::japan().map_err(value_error),
        }
    }
}

fn value_error(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

#[pymethods]
impl PyRegulatoryCatalog {
    #[new]
    #[pyo3(signature = (snapshot_json=None))]
    fn new(snapshot_json: Option<&str>) -> PyResult<Self> {
        let local = snapshot_json
            .map(Catalog::from_json)
            .transpose()
            .map_err(value_error)?;
        let result = Self { local };
        result.catalog()?;
        Ok(result)
    }

    fn lookup(&self, query_json: &str, jurisdiction: &str, as_of: &str) -> PyResult<String> {
        let query: Identifier = serde_json::from_str(query_json).map_err(value_error)?;
        let day = as_of.parse().map_err(value_error)?;
        let result = self
            .catalog()?
            .lookup(&query, jurisdiction, &day)
            .map_err(value_error)?;
        serde_json::to_string(&result).map_err(value_error)
    }

    fn lookup_many(&self, queries_json: &str, jurisdiction: &str, as_of: &str) -> PyResult<String> {
        let queries: Vec<serde_json::Value> =
            serde_json::from_str(queries_json).map_err(value_error)?;
        let day = as_of.parse().map_err(value_error)?;
        let c = self.catalog()?;
        let results: Vec<_> = queries
            .into_iter()
            .map(|value| {
                let r = serde_json::from_value::<Identifier>(value)
                    .map_err(|e| e.to_string())
                    .and_then(|q| c.lookup(&q, jurisdiction, &day).map_err(|e| e.to_string()));
                match r {
                    Ok(r) => serde_json::json!({"result": r}),
                    Err(e) => serde_json::json!({"error": e}),
                }
            })
            .collect();
        serde_json::to_string(&results).map_err(value_error)
    }
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyRegulatoryCatalog>()
}
