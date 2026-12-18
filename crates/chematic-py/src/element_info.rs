//! Python access to the PubChem element property snapshot.
use chematic_elements::{Element, properties};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Chemical element and its PubChem property snapshot.
type ElementPropertyRanges = std::collections::BTreeMap<String, (Option<f64>, Option<f64>)>;

#[pyclass(name = "ElementInfo", frozen)]
struct ElementInfo {
    element: Element,
}

#[pymethods]
impl ElementInfo {
    #[getter]
    fn atomic_number(&self) -> u8 {
        self.element.atomic_number()
    }
    #[getter]
    fn symbol(&self) -> &'static str {
        self.element.symbol()
    }
    #[getter]
    fn name(&self) -> &'static str {
        properties(self.element).name
    }
    #[getter]
    fn group(&self) -> Option<u8> {
        chematic_elements::group(self.element)
    }
    #[getter]
    fn period(&self) -> u8 {
        chematic_elements::period(self.element)
    }
    #[getter]
    fn electron_configuration(&self) -> &'static str {
        properties(self.element).electron_configuration
    }
    /// Electron populations for principal shells 1 through 7.
    #[getter]
    fn electron_shells(&self) -> (u8, u8, u8, u8, u8, u8, u8) {
        let [a, b, c, d, e, f, g] = chematic_elements::electron_shells(self.element);
        (a, b, c, d, e, f, g)
    }
    /// Electrons in the outermost occupied principal shell.
    #[getter]
    fn outer_shell_electrons(&self) -> u8 {
        chematic_elements::outer_shell_electrons(self.element)
    }
    /// Group-style convention; not the number participating in any given bond.
    #[getter]
    fn group_style_valence_electrons(&self) -> u8 {
        chematic_elements::group_style_valence_electrons(self.element)
    }
    #[getter]
    fn oxidation_states(&self) -> &'static str {
        properties(self.element).oxidation_states
    }
    #[getter]
    fn standard_state(&self) -> &'static str {
        properties(self.element).standard_state
    }
    #[getter]
    fn category(&self) -> &'static str {
        properties(self.element).category
    }
    #[getter]
    fn electronegativity(&self) -> Option<f64> {
        properties(self.element).electronegativity
    }
    #[getter]
    fn atomic_radius_pm(&self) -> Option<f64> {
        properties(self.element).atomic_radius_pm
    }
    #[getter]
    fn ionization_energy_ev(&self) -> Option<f64> {
        properties(self.element).ionization_energy_ev
    }
    #[getter]
    fn electron_affinity_ev(&self) -> Option<f64> {
        properties(self.element).electron_affinity_ev
    }
    #[getter]
    fn melting_point_k(&self) -> Option<f64> {
        properties(self.element).melting_point_k
    }
    #[getter]
    fn boiling_point_k(&self) -> Option<f64> {
        properties(self.element).boiling_point_k
    }
    #[getter]
    fn density_g_cm3(&self) -> Option<f64> {
        properties(self.element).density_g_cm3
    }
    fn __repr__(&self) -> String {
        format!(
            "ElementInfo({}, {})",
            self.element.symbol(),
            properties(self.element).name
        )
    }
}

/// Look up an element by English name or symbol, ignoring ASCII case.
#[pyfunction]
fn element_info(query: &str) -> Option<ElementInfo> {
    chematic_elements::find(query).map(|element| ElementInfo { element })
}

/// Filter elements in atomic-number order. Missing electronegativities do
/// not match a minimum. Invalid block names are rejected.
#[pyfunction]
#[pyo3(signature = (*, period=None, group=None, block=None, category=None, min_electronegativity=None, ranges=None))]
fn search_elements(
    period: Option<u8>,
    group: Option<u8>,
    block: Option<&str>,
    category: Option<&str>,
    min_electronegativity: Option<f64>,
    ranges: Option<ElementPropertyRanges>,
) -> PyResult<Vec<ElementInfo>> {
    use chematic_elements::search::{
        Block, ElementFilter, NumericProperty, PropertyRange, search_with_ranges,
    };
    let block = match block {
        None => None,
        Some(value) => Some(match value.to_ascii_lowercase().as_str() {
            "s" => Block::S,
            "p" => Block::P,
            "d" => Block::D,
            "f" => Block::F,
            _ => return Err(PyValueError::new_err("block must be s, p, d or f")),
        }),
    };
    let filter = ElementFilter {
        period,
        group,
        block,
        category,
        min_electronegativity,
    };
    let ranges: Vec<_> = ranges
        .unwrap_or_default()
        .into_iter()
        .map(|(name, (min, max))| {
            let property = NumericProperty::parse(&name).ok_or_else(|| {
                PyValueError::new_err(format!("unknown numeric property: {name}"))
            })?;
            Ok(PropertyRange { property, min, max })
        })
        .collect::<PyResult<_>>()?;
    Ok(search_with_ranges(&filter, &ranges)
        .into_iter()
        .map(|element| ElementInfo { element })
        .collect())
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ElementInfo>()?;
    m.add_function(wrap_pyfunction!(element_info, m)?)?;
    m.add_function(wrap_pyfunction!(search_elements, m)?)?;
    Ok(())
}
