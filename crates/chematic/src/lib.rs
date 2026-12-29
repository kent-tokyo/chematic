#![forbid(unsafe_code)]
//! # chematic
//!
//! **chematic** is a cheminformatics engine with machine-checked proofs for its
//! core algorithms. The proofs are written in Lean 4 and are about mathematical
//! models, not about the Rust code itself, which is tested against those models
//! ([what is proved and what is not][formal]).
//!
//! [formal]: https://kent-tokyo.github.io/chematic/reference/formal-verification/
//!
//! The default build is written entirely in Rust with no C/C++ dependencies.
//! It runs in browsers via WebAssembly, in serverless functions, and in native
//! Rust applications, all from the same codebase.
//!
//! ## Feature highlights
//!
//! | Capability | Crate | Key API |
//! |---|---|---|
//! | SMILES parsing & writing | `smiles` | [`smiles::parse`] |
//! | SMARTS substructure search | `smarts` | [`smarts::find_matches`] |
//! | Maximum common substructure | `smarts` | [`smarts::find_mcs`] |
//! | 2D SVG depiction | `depict` | [`depict::depict_svg`] |
//! | SDF / MOL V2000 + V3000 I/O | `mol` | [`mol::parse_mol`], [`mol::parse_mol_v3000`] |
//! | CIP stereochemistry (R/S, E/Z) | `perception` | [`perception::assign_stereo_from_2d`] |
//! | Fingerprints (ECFP4/6, FCFP, MACCS, AtomPair) | `fp` | [`fp::ecfp4`], [`fp::maccs`] |
//! | Tanimoto / Dice similarity | `fp` | [`fp::BitVec2048::tanimoto`] |
//! | Molecular descriptors (LogP, TPSA, MW, …) | `chem` | [`chem::logp_crippen`], [`chem::tpsa`] |
//! | Exact / monoisotopic mass | `chem` | [`chem::exact_mass`] |
//! | Isotope distribution | `chem` | [`chem::isotope_distribution`] |
//! | Bemis–Murcko scaffold | `chem` | [`chem::murcko_scaffold`] |
//! | Structure standardization & salt stripping | `chem` | [`chem::standardize`], [`chem::largest_fragment`] |
//! | Canonical tautomers | `chem` | [`chem::canonical_tautomer`] |
//! | Reaction SMILES parsing | `rxn` | [`rxn::parse_reaction`] |
//! | SMIRKS template application | `rxn` | [`rxn::run_reactants`] |
//! | Standard InChI / InChIKey | `native-inchi` | `inchi::standard_inchi`, `inchi::standard_inchi_key` |
//! | Approximate, non-standard InChI-like identifiers | `inchi` | [`inchi::approximate_inchi`], [`inchi::approximate_inchi_key`] |
//! | 3D coordinate generation | `threed` | [`threed::generate_coords`] |
//! | XYZ / PDB I/O | `threed` | [`threed::parse_xyz`], [`threed::parse_pdb_atoms`] |
//! | UFF-derived geometry minimization | `threed` | [`threed::minimize`] |
//!
//! ## Quick start
//!
//! Add to `Cargo.toml`:
//!
//! ```toml
//! [dependencies]
//! chematic = { version = "1.3", features = ["full"] }
//! ```
//!
//! Parse a molecule and compute properties:
//!
//! ```rust,ignore
//! use chematic::smiles;
//! use chematic::chem;
//! use chematic::depict;
//!
//! let mol = smiles::parse("CC(=O)Oc1ccccc1C(=O)O").unwrap(); // aspirin
//! println!("MW:   {:.3}", chem::molecular_weight(&mol));
//! println!("LogP: {:.3}", chem::logp_crippen(&mol));
//! println!("TPSA: {:.1}", chem::tpsa(&mol));
//! let svg = depict::depict_svg(&mol);
//! ```
//!
//! `depict::depict_svg` draws the plain 2D layout. To draw declared stereo
//! (E/Z double bonds with their geometry, one wedge or hash per
//! stereocentre), as the Python and WASM `svg()` do, draw the MOL writer's
//! stereo depiction (features `mol` and `depict`):
//!
//! ```rust,ignore
//! let svg = chematic::mol::stereo_depiction::with_stereo_depiction(
//!     &mol,
//!     chematic::depict::render_svg,
//! );
//! ```
//!
//! For checked, optimized 3D coordinates in one call:
//!
//! ```rust
//! # #[cfg(feature = "threed")]
//! # {
//! use chematic::threed::{EmbedSmilesOptions, embed_smiles_checked};
//!
//! let conformer = embed_smiles_checked("CCO", &EmbedSmilesOptions::default()).unwrap();
//! assert_eq!(conformer.coords.atom_count(), 9);
//! # }
//! ```
//!
//! For 3D coordinates, embed and optimize with hydrogens and check the
//! conformer's `status` (0 means converged). `threed::generate_coords` returns
//! only unoptimized start coordinates.
//!
//! ```rust
//! # #[cfg(all(feature = "smiles", feature = "chem", feature = "threed"))]
//! # {
//! use chematic::threed::rdkit_embed::{RdkitEmbedOptions, rdkit_embed_multiple_confs_mmff};
//!
//! let mol = chematic::chem::add_hydrogens(&chematic::smiles::parse("CCO").unwrap());
//! let conformers =
//!     rdkit_embed_multiple_confs_mmff(&mol, 5, &RdkitEmbedOptions::default(), 500).unwrap();
//! assert!(conformers.iter().any(|conformer| conformer.status == 0));
//! # }
//! ```
//!
//! To screen many SMARTS patterns, use `smarts::SmartsSet` rather than matching
//! them one at a time.
//!
//! Coming from an older release? See the
//! [upgrading guide](https://kent-tokyo.github.io/chematic/reference/upgrading/).
//!
//! ## Feature flags
//!
//! | Flag | Includes |
//! |---|---|
//! | `smiles` | SMILES parser + core molecule graph |
//! | `perception` | Aromaticity, ring perception, stereochemistry |
//! | `mol` | SDF / MOL V2000 + V3000 read/write |
//! | `depict` | 2D layout + SVG rendering |
//! | `fp` | ECFP, FCFP, MACCS, AtomPair fingerprints |
//! | `chem` | Descriptors, LogP, TPSA, scaffolds, standardization |
//! | `smarts` | SMARTS parser, substructure search, MCS |
//! | `rxn` | Reaction SMILES, SMIRKS transforms |
//! | `inchi` | InChI parsing and pure-Rust approximate, non-standard InChI-like identifiers |
//! | `native-inchi` | Standard InChI / InChIKey through the IUPAC C library (needs a C compiler) |
//! | `threed` | 3D coordinates, UFF minimization, XYZ/PDB I/O |
//! | `iupac` | IUPAC nomenclature for simple molecules |
//! | `crystal` | Periodic crystal structures (lattice, PBC, neighbors, supercells, POSCAR/CONTCAR I/O) -- see `chematic-crystal`'s README |
//! | `full` | All of the above except `native-inchi` |
//!
//! ## InChIKey for database lookup
//!
//! To match keys in PubChem, ChEMBL, LIPID MAPS or other databases, enable
//! `native-inchi` and use the standard functions. `approximate_inchi_key` does not produce a
//! standard InChIKey, and its value can change with the SMILES spelling of the
//! same molecule. `native-inchi` needs a C compiler; `wasm32` targets need clang.
//!
//! ```toml
//! chematic = { version = "1.3", features = ["native-inchi"] }
//! ```
//!
//! ```rust
//! # #[cfg(feature = "native-inchi")]
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use chematic::inchi::{standard_inchi, standard_inchi_key};
//!
//! let mol = chematic::smiles::parse("CCO")?;
//! let key = standard_inchi_key(&standard_inchi(&mol)?)?;
//! assert_eq!(key, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "native-inchi"))]
//! # fn main() {}
//! ```

#[cfg(feature = "threed")]
pub use chematic_3d as threed;
#[cfg(feature = "chem")]
pub use chematic_chem as chem;
#[cfg(feature = "smiles")]
pub use chematic_core as core;
#[cfg(feature = "crystal")]
pub use chematic_crystal as crystal;
#[cfg(feature = "depict")]
pub use chematic_depict as depict;
#[cfg(feature = "fp")]
pub use chematic_fp as fp;
#[cfg(feature = "ghs")]
/// Deprecated: use the `chemilva` crate.
pub use chematic_ghs as ghs;
#[cfg(feature = "inchi")]
pub use chematic_inchi as inchi;
#[cfg(feature = "iupac")]
pub use chematic_iupac as iupac;
#[cfg(feature = "mol")]
pub use chematic_mol as mol;
#[cfg(feature = "perception")]
pub use chematic_perception as perception;
#[cfg(feature = "regulatory")]
/// Deprecated: use the `chemilva` crate.
pub use chematic_regulatory as regulatory;
#[cfg(feature = "rxn")]
pub use chematic_rxn as rxn;
#[cfg(feature = "sds")]
/// Deprecated: use the `chemilva` crate.
pub use chematic_sds as sds;
#[cfg(feature = "smarts")]
pub use chematic_smarts as smarts;
#[cfg(feature = "smiles")]
pub use chematic_smiles as smiles;

#[cfg(test)]
mod tests {
    #[test]
    fn test_crate_compiles() {
        // Umbrella crate compiles with no features enabled.
    }
}
