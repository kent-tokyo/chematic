use pyo3::prelude::*;
use std::collections::HashMap;
use std::ops::{Deref, DerefMut};
use std::sync::Arc;

/// `(fingerprint bytes, {bit: [(atom_idx, radius), ...]})` for RDKit bitInfo.
type EcfpBitInfo = (
    Vec<u8>,
    std::collections::HashMap<usize, Vec<(usize, usize)>>,
);

/// `(fingerprint bytes, {raw_id: count}, {raw_id: [(atom_idx, radius), ...]}, {folded_bit:
/// [(atom_idx, radius), ...]})` for the RDKit-bit-exact Morgan/ECFP detail methods
/// (`rdkit_ecfp4_detail`, `rdkit_ecfp_config_detail`).
type RdkitMorganDetail = (
    Vec<u8>,
    std::collections::HashMap<u32, u32>,
    std::collections::HashMap<u32, Vec<(u32, u32)>>,
    std::collections::HashMap<usize, Vec<(u32, u32)>>,
);

/// `(rmsd, 4x4 transform rows, [(probe atom, reference atom)])`.
type RdkitBestAlignment = (f64, [[f64; 4]; 4], Vec<(usize, usize)>);

/// Register a list of module-level Python functions without repeating the
/// same error-propagation plumbing in every binding domain.
macro_rules! register_pyfunctions {
    ($module:expr, $($function:ident),+ $(,)?) => {{
        $(
            $module.add_function(pyo3::wrap_pyfunction!($function, $module)?)?;
        )+
        pyo3::PyResult::Ok(())
    }};
}

mod annotated;
mod annotated_fasta;
mod annotated_io;
mod aromatic_geometry;
mod binding_helpers;
mod checked_3d;
mod cml_named;
mod conformer_pruning;
mod crystal;
mod descriptor_distances;
mod element_info;
mod ensemble_v2;
mod errors;
mod feature_patterns;
mod filesystem;
mod fingerprint_similarity;
mod fold_density;
mod force_field;
mod formats;
mod gasteiger;
mod graph_features;
mod lammps;
mod misc;
mod mol_methods;
mod nubase_mass;
mod nucleic_acid;
mod nuclide_info;
#[cfg(feature = "trajectory")]
mod periodic_spatial;
mod pickle;
mod pipeline_v2;
mod qed_components;
mod radius_graph;
#[cfg(feature = "trajectory")]
mod rdf;
mod rdkit_fragmentation;
mod reaction_template_set;
mod reactions;
mod reports;
mod resolver;
mod resonance;
mod rwmol;
mod salt_remover;
mod scaffold_split;
mod shape_similarity;
mod similarity;
mod smarts_explain;
mod smarts_set;
mod sparse_similarity;
mod spatial_selection;
mod substruct_edit;
mod substruct_library;
#[cfg(feature = "surface")]
mod surface_metrics;
mod tautomer_pick;
#[cfg(feature = "trajectory")]
mod trajectory;
#[cfg(feature = "trajectory")]
mod trajectory_gro;
#[cfg(feature = "trajectory")]
mod trajectory_io;
#[cfg(feature = "trajectory")]
mod trajectory_stream;
#[cfg(feature = "trajectory")]
mod trr_raw;
mod volumetric;

mod bulk;
mod bulk_rdkit;
mod index;
mod io;
mod isotope_catalog;

// ---------------------------------------------------------------------------
// Mol — the main Python-facing molecule wrapper
// ---------------------------------------------------------------------------

/// A parsed molecule. Create with `chematic.from_smiles()` or `chematic.from_mol_block()`.
#[pyclass(name = "Mol", from_py_object)]
#[derive(Clone)]
struct Mol {
    inner: Arc<chematic_core::Molecule>,
    props: PropertyStore,
    num_rings_cache: CachedRingCount,
}

/// The graph behind `Mol.inner` is immutable. Keep its numeric ring count
/// beside the Python wrapper, avoiding another pointer chase on hot reads.
/// New graph-producing constructors start cold; `Mol::clone` shares the same
/// graph, so it can safely copy the numeric value. Property edits do not edit it.
struct CachedRingCount(std::sync::atomic::AtomicUsize);

impl CachedRingCount {
    fn new(value: usize) -> Self {
        Self(std::sync::atomic::AtomicUsize::new(value))
    }

    #[inline(always)]
    fn get_or_compute(&self, compute: impl FnOnce() -> usize) -> usize {
        use std::sync::atomic::Ordering;
        let value = self.0.load(Ordering::Relaxed);
        if value != usize::MAX {
            value
        } else {
            let value = compute();
            debug_assert_ne!(value, usize::MAX);
            // No pointer or other data is published; concurrent cold readers
            // may compute the same deterministic scalar, as in the core cache.
            self.0.store(value, Ordering::Relaxed);
            value
        }
    }
}

impl Default for CachedRingCount {
    fn default() -> Self {
        Self::new(usize::MAX)
    }
}

impl Clone for CachedRingCount {
    fn clone(&self) -> Self {
        Self::new(self.0.load(std::sync::atomic::Ordering::Relaxed))
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum PropertyType {
    String,
    Int,
    Unsigned,
    Double,
    Bool,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
struct PropertyStore {
    values: HashMap<String, String>,
    types: HashMap<String, PropertyType>,
    // Cleanup can retain an isolated metal's in-memory non-tetrahedral tag.
    // This is binding-only output provenance, never a user molecule property.
    rdkit_cleanup_output: bool,
}

impl PropertyStore {
    fn insert_typed(&mut self, key: String, value: String, property_type: PropertyType) {
        self.values.insert(key.clone(), value);
        if property_type == PropertyType::String {
            self.types.remove(&key);
        } else {
            self.types.insert(key, property_type);
        }
    }

    fn property_type(&self, key: &str) -> PropertyType {
        self.types.get(key).copied().unwrap_or(PropertyType::String)
    }

    fn clear(&mut self, key: &str) {
        self.values.remove(key);
        self.types.remove(key);
    }
}

impl From<HashMap<String, String>> for PropertyStore {
    fn from(values: HashMap<String, String>) -> Self {
        Self {
            values,
            types: HashMap::new(),
            rdkit_cleanup_output: false,
        }
    }
}

impl FromIterator<(String, String)> for PropertyStore {
    fn from_iter<T: IntoIterator<Item = (String, String)>>(iter: T) -> Self {
        Self::from(HashMap::from_iter(iter))
    }
}

impl<'a> IntoIterator for &'a PropertyStore {
    type Item = (&'a String, &'a String);
    type IntoIter = std::collections::hash_map::Iter<'a, String, String>;

    fn into_iter(self) -> Self::IntoIter {
        self.values.iter()
    }
}

impl Deref for PropertyStore {
    type Target = HashMap<String, String>;

    fn deref(&self) -> &Self::Target {
        &self.values
    }
}

impl DerefMut for PropertyStore {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.values
    }
}

impl Mol {
    fn bare(mol: chematic_core::Molecule) -> Self {
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(mol),
            props: Default::default(),
        }
    }

    /// Wrap a molecule parsed from SMILES without forcing descriptor work.
    ///
    /// Descriptor-model, aromaticity and ring caches are populated by their
    /// first consumers and then reused. This keeps one-shot parse workloads
    /// lean while preserving the amortized path for descriptor bundles and
    /// repeated calls. Benchmark reports must therefore keep parse-only,
    /// first-use and repeated-use lanes separate.
    fn from_smiles_parsed(mol: chematic_core::Molecule) -> Self {
        Self::bare(mol)
    }
}

/// RDKit's SA score, or NaN when RDKit's port cannot score the molecule
/// (empty, or outside the RDKit Morgan port). Bulk and dict outputs use NaN so
/// one molecule does not fail the whole call.
pub(crate) fn rdkit_sa_or_nan(mol: &chematic_core::Molecule) -> f64 {
    chematic_chem::rdkit_sa_score(mol).unwrap_or(f64::NAN)
}

/// Emit a `DeprecationWarning` attributed to the caller's line.
pub(crate) fn warn_deprecated(py: Python<'_>, message: &std::ffi::CStr) -> PyResult<()> {
    PyErr::warn(
        py,
        py.get_type::<pyo3::exceptions::PyDeprecationWarning>()
            .as_any(),
        message,
        1,
    )
}

/// `DeprecationWarning` for the old names of the non-standard InChI outputs.
pub(crate) fn warn_inchi_deprecated(
    py: Python<'_>,
    old: &str,
    standard: &str,
    approximate: &str,
) -> PyResult<()> {
    let message = std::ffi::CString::new(format!(
        "{old} is not standard InChI and is deprecated; use {standard} for database \
         lookup, or {approximate} for the same value"
    ))?;
    PyErr::warn(
        py,
        py.get_type::<pyo3::exceptions::PyDeprecationWarning>()
            .as_any(),
        &message,
        1,
    )
}

/// Pure-Rust cheminformatics — SMILES, fingerprints, 70+ descriptors, pKa, ADMET.
///
/// Quick start::
///
///     import chematic
///
///     mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")  # aspirin
///     print(mol.mw)        # 180.16
///     print(mol.logp)      # 1.31
///     print(mol.admet())   # {"bbb": False, "caco2": ..., "herg_risk": ..., ...}
///
///     fp = mol.ecfp4()     # bytes (2048-bit fingerprint)
///     print(chematic.tanimoto(fp, chematic.from_smiles("c1ccccc1").ecfp4()))
/// Reading molecules allocates many small blocks on several threads at once.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[pymodule]
fn chematic(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Mol>()?;
    m.add_class::<force_field::PyMolecularForceField>()?;
    annotated::register_editing_classes(m)?;
    m.add_class::<pipeline_v2::PyPipelineV2Config>()?;
    m.add(
        "PipelineV2Error",
        m.py().get_type::<pipeline_v2::PipelineV2Error>(),
    )?;
    m.add(
        "ChematicInputError",
        m.py().get_type::<errors::ChematicInputError>(),
    )?;
    m.add(
        "StereoLossWarning",
        m.py().get_type::<mol_methods::StereoLossWarning>(),
    )?;
    ensemble_v2::register(m)?;
    element_info::register(m)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;

    // bulk submodule
    let bulk_mod = PyModule::new(m.py(), "bulk")?;
    bulk::register(&bulk_mod)?;
    m.add_submodule(&bulk_mod)?;

    register_io_and_index(m)?;

    register_formats_and_isotopes(m)?;
    reactions::register(m)?;
    scaffold_split::register(m)?;
    similarity::register(m)?;
    fold_density::register(m)?;
    reports::register(m)?;
    smarts_explain::register(m)?;
    register_lookup_modules(m)?;
    misc::register(m)?;
    nucleic_acid::register(m)?;
    register_structure_analysis(m)?;

    Ok(())
}

fn register_lookup_modules(m: &Bound<'_, PyModule>) -> PyResult<()> {
    resolver::register(m)?;
    gasteiger::register(m)?;
    resonance::register(m)
}

fn register_formats_and_isotopes(m: &Bound<'_, PyModule>) -> PyResult<()> {
    nuclide_info::register(m)?;
    isotope_catalog::register(m)?;
    formats::register(m)?;
    nubase_mass::register(m)
}

fn register_structure_analysis(m: &Bound<'_, PyModule>) -> PyResult<()> {
    crystal::register(m)?;
    radius_graph::register(m)?;
    volumetric::register(m)?;
    graph_features::register(m)?;
    lammps::register(m)?;
    #[cfg(feature = "trajectory")]
    trajectory::register(m)?;
    #[cfg(feature = "trajectory")]
    trajectory_io::register(m)?;
    #[cfg(feature = "trajectory")]
    trajectory_gro::register(m)?;
    #[cfg(feature = "trajectory")]
    trajectory_stream::register(m)?;
    #[cfg(feature = "trajectory")]
    trr_raw::register(m)?;
    Ok(())
}

fn register_io_and_index(m: &Bound<'_, PyModule>) -> PyResult<()> {
    io::register(m)?;
    pickle::register(m)?;
    index::register(m)
}

#[cfg(test)]
mod python_ring_cache_tests {
    use super::CachedRingCount;

    #[test]
    fn cold_values_are_computed_and_clones_keep_the_same_numeric_value() {
        let cache = CachedRingCount::default();
        assert_eq!(cache.get_or_compute(|| 6), 6);
        assert_eq!(cache.get_or_compute(|| panic!("cached")), 6);
        assert_eq!(cache.clone().get_or_compute(|| panic!("cloned")), 6);
        assert_eq!(CachedRingCount::default().get_or_compute(|| 0), 0);
    }

    #[test]
    fn concurrent_cold_readers_publish_only_the_numeric_value() {
        let cache = CachedRingCount::default();
        std::thread::scope(|scope| {
            for _ in 0..8 {
                let cache = &cache;
                scope.spawn(move || assert_eq!(cache.get_or_compute(|| 6), 6));
            }
        });
        assert_eq!(cache.get_or_compute(|| panic!("cached")), 6);
    }
}
