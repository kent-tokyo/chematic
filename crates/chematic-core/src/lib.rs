#![forbid(unsafe_code)]
//! `chematic-core` — core cheminformatics types for the chematic ecosystem.
//!
//! Provides:
//! - [`Element`]: periodic-table element indexed by atomic number.
//! - [`Atom`]: a single atom with element, charge, isotope, aromaticity, chirality.
//! - [`BondOrder`] / [`BondEntry`]: bond types and graph edges.
//! - [`Molecule`] / [`MoleculeBuilder`]: undirected molecular graph (no external graph lib).
//! - [`implicit_hcount`]: valence-based implicit hydrogen count for organic-subset atoms.
//! - [`kekulize`] / [`apply_kekule`]: assign alternating single/double bonds to aromatic systems.
//!
//! # Design principles
//! - Pure Rust, no C/C++ FFI, no unsafe.
//! - Zero external dependencies: compiles to wasm32-unknown-unknown without modification.
//! - Domain-aware abstractions: graph types carry chemical semantics, not just topology.

/// Cargo package version of this build, for recording provenance.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub mod annotated;
pub mod atom;
#[doc(hidden)]
pub mod atomic_weight;
pub mod bond;
pub mod coords3d;
pub mod cumulene;
pub mod derived_cache;
pub mod element;
pub mod extension;
pub mod ez_markers;
pub mod kekulization;
mod lazy_map;
pub mod molecule;
pub mod nontetrahedral;
pub mod stereo_geometry;
pub mod stereo_group;
pub mod valence;

mod rdkit_isotope_abundances;
mod rdkit_isotope_mass_table;

// Re-export the most commonly used types at crate root.
pub use atom::{
    Atom, Chirality, CipCode, ElementList, GenericLabel, QueryLabel, RGroupLabel,
    SquarePlanarPermutation, WildcardLabel,
};
pub use bond::{Atropisomer, BondEntry, BondOrder};
pub use coords3d::{Coords3D, Point3};
pub use derived_cache::DerivedSlot;
pub use element::Element;
pub use extension::{ExtensionError, ExtensionRegistry, ExtensionValue, MoleculeExtension};
pub use kekulization::{
    KekuleError, KekuleResult, apply_kekule, atom_must_be_matched, kekulize, kekulize_with,
};
pub use molecule::{
    AtomIdx, BondIdx, EditIndexMap, MolError, Molecule, MoleculeBuilder, RenumberError,
    STEREO_H_SENTINEL, STEREO_VACANT_SENTINEL, StereoGroupError,
};
pub use nontetrahedral::NonTetrahedralClass;
// `StereoConfiguration`/`CanonicalStereoConfiguration`/`canonicalize_configuration`/
// `equivalent_under_rotation` are deliberately `pub(crate)`, not re-exported
// here: all four are hardcoded to `[u32; 4]`, which only fits today's two
// 4-coordinate geometries. Only the two arity-fixed-by-their-own-tag-semantics
// bridge functions are public; see `stereo_geometry.rs`'s own doc comments
// (on `StereoConfiguration` and each bridge function) for the full reasoning.
pub use stereo_geometry::{
    StereoGeometry, StereoGeometryError, remap_square_planar_tag, remap_tetrahedral_parity,
};
pub use stereo_group::{StereoGroup, StereoGroupKind};
#[allow(deprecated)]
pub use valence::total_hcount;
pub use valence::{
    ValenceError, bond_order_sum, implicit_hcount, valence_inferred_hcount, validate_valence,
};
#[doc(hidden)]
pub use valence::{implicit_hcount_with, valence_inferred_hcount_with};

#[cfg(test)]
mod mutation_contract_tests;

#[cfg(test)]
mod token_boundary_contract_tests;

#[cfg(test)]
mod diagnostic_boundary_contract_tests;

/// Compiles the Rust examples in this crate's README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
