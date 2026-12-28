use chemilva_hs::{Direction, Estimator, Product, Table};
use pyo3::{exceptions::PyValueError, prelude::*};

fn error(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

#[pyclass(name = "_HsTable", frozen, skip_from_py_object)]
struct PyHsTable(Table);

#[pymethods]
impl PyHsTable {
    #[new]
    fn new(direction: &str) -> PyResult<Self> {
        let direction = match direction {
            "import" => Direction::Import,
            "export" => Direction::Export,
            _ => return Err(error("direction must be 'import' or 'export'")),
        };
        Table::japan(direction).map(Self).map_err(error)
    }

    fn lookup(&self, code: &str, as_of: &str) -> PyResult<String> {
        let result = self.0.lookup(
            &code.parse().map_err(error)?,
            &as_of.parse().map_err(error)?,
        );
        serde_json::to_string(&result).map_err(error)
    }

    fn suggest(&self, product_json: &str) -> PyResult<String> {
        let product: Product = serde_json::from_str(product_json).map_err(error)?;
        let estimator = Estimator::new(self.0.clone()).map_err(error)?;
        serde_json::to_string(&estimator.suggest(&product).map_err(error)?).map_err(error)
    }

    fn search(&self, text: &str, as_of: &str, limit: usize) -> PyResult<String> {
        let result = self
            .0
            .search(text, &as_of.parse().map_err(error)?, limit)
            .map_err(error)?;
        serde_json::to_string(&result).map_err(error)
    }
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyHsTable>()
}
