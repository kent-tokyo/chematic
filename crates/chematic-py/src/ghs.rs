use chematic_ghs::{Catalog, Identifier};
use pyo3::{exceptions::PyValueError, prelude::*};

#[pyclass(name = "_GhsCatalog", frozen, skip_from_py_object)]
struct PyGhsCatalog {
    local: Catalog,
}

fn error(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

impl PyGhsCatalog {
    fn catalog(&self) -> PyResult<&Catalog> {
        Ok(&self.local)
    }
}

#[pymethods]
impl PyGhsCatalog {
    #[new]
    #[pyo3(signature = (datasets_json=None))]
    fn new(datasets_json: Option<&str>) -> PyResult<Self> {
        let local = datasets_json
            .map(Catalog::from_json)
            .transpose()
            .map_err(error)?
            .unwrap_or_default();
        let c = Self { local };
        c.catalog()?;
        Ok(c)
    }

    fn lookup(&self, query_json: &str, jurisdiction: &str, as_of: &str) -> PyResult<String> {
        let q: Identifier = serde_json::from_str(query_json).map_err(error)?;
        let day = as_of.parse().map_err(error)?;
        let result = self
            .catalog()?
            .lookup(&q, jurisdiction, &day)
            .map_err(error)?;
        serde_json::to_string(&result).map_err(error)
    }

    fn lookup_many(&self, queries_json: &str, jurisdiction: &str, as_of: &str) -> PyResult<String> {
        let queries: Vec<serde_json::Value> = serde_json::from_str(queries_json).map_err(error)?;
        let day = as_of.parse().map_err(error)?;
        let c = self.catalog()?;
        let results: Vec<_> = queries
            .into_iter()
            .map(|q| {
                match serde_json::from_value::<Identifier>(q)
                    .map_err(|e| e.to_string())
                    .and_then(|q| c.lookup(&q, jurisdiction, &day).map_err(|e| e.to_string()))
                {
                    Ok(r) => serde_json::json!({"result":r}),
                    Err(e) => serde_json::json!({"error":e}),
                }
            })
            .collect();
        serde_json::to_string(&results).map_err(error)
    }
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyGhsCatalog>()
}
