//! `chematic-wasm` — WebAssembly bindings for the chematic cheminformatics library.
//!
//! Exposes a small, ergonomic API for parsing SMILES and computing molecular
//! descriptors from JavaScript/TypeScript via `wasm-bindgen`.

#[cfg(feature = "elements")]
mod element_info;
#[cfg(feature = "elements")]
pub use element_info::*;

#[cfg(feature = "nuclear-data")]
mod nuclide_info;
#[cfg(feature = "nuclear-data")]
pub use nuclide_info::*;

mod isotope_catalog;
pub use isotope_catalog::*;
mod bounded_record;
mod isotope_approx_binding;
#[cfg(feature = "nuclear-data")]
mod nubase_mass;
#[cfg(feature = "nuclear-data")]
pub use nubase_mass::*;
#[cfg(feature = "trajectory")]
mod trajectory;
#[cfg(feature = "trajectory")]
pub use trajectory::*;
#[cfg(feature = "trajectory")]
mod trajectory_gro;
#[cfg(feature = "trajectory")]
pub use trajectory_gro::*;
#[cfg(feature = "trajectory")]
mod trajectory_io;
#[cfg(feature = "trajectory")]
pub use trajectory_io::*;
#[cfg(feature = "trajectory")]
mod trr_native;
#[cfg(feature = "trajectory")]
pub use trr_native::*;
#[cfg(feature = "trajectory")]
mod trajectory_stream;
#[cfg(feature = "trajectory")]
pub use trajectory_stream::*;
mod dlpoly_history;
pub use dlpoly_history::*;
mod qchem_input;
pub use qchem_input::*;
mod nwchem;
pub use nwchem::*;
mod bgf;
pub use bgf::*;

use wasm_bindgen::prelude::*;

/// Maximum atom count for WASM to prevent DoS via unbounded JSON output.
const WASM_MAX_ATOMS: usize = 10_000;
/// Maximum input string length accepted by WASM convenience APIs.
const WASM_MAX_INPUT_BYTES: usize = 1_000_000;
/// Maximum number of SMILES records accepted by WASM batch APIs.
const WASM_MAX_BATCH_ITEMS: usize = 1_024;
/// Maximum length of one SMILES/name/property JSON array string element.
const WASM_MAX_JSON_STRING_BYTES: usize = 100_000;
/// Maximum JSON string returned by format-oriented WASM helpers.
pub(crate) const WASM_MAX_OUTPUT_BYTES: usize = 16 * 1024 * 1024;
/// Maximum SMARTS matches returned by WASM APIs.
const WASM_MAX_SMARTS_MATCHES: usize = 10_000;

mod lpmd;
pub use lpmd::*;
mod ccd;
pub use ccd::*;
mod resonance;
pub use resonance::*;
mod gasteiger;
pub use gasteiger::*;
mod checked_matrices;
mod chemdraw;
mod dlpoly;
mod ensemble_v2;
mod format_io;
mod fract;
pub use fract::*;
mod gromos96;
pub use gromos96::*;
mod fchk;
pub use fchk::*;
mod cssr;
pub use cssr::*;
mod alchemy;
pub use alchemy::*;
mod chem3d;
pub use chem3d::*;
mod biosym_car;
pub use biosym_car::*;
mod cml_reaction;
pub use cml_reaction::*;
mod fps;
pub use fps::*;

mod dalton_input;
pub use dalton_input::*;
mod feat;
pub use feat::*;
mod pcmodel;
pub use pcmodel::*;
mod macromodel;
pub use macromodel::*;
mod cacao;
pub use cacao::*;
mod ball_stick;
pub use ball_stick::*;
mod crk;
pub use crk::*;
mod pqs;
pub use pqs::*;
mod jaguar_input;
pub use jaguar_input::*;

mod mdff;
pub use mdff::*;
mod pos;
pub use pos::*;

mod pubchem_xml;
pub use pubchem_xml::*;
mod pubchem_json;
pub use pubchem_json::*;
mod castep;
pub use castep::*;
mod gamess;
pub use gamess::*;
mod jaguar;
pub use jaguar::*;
mod hub;
pub use hub::*;
mod molpro;
pub use molpro::*;
mod adf;
pub use adf::*;
mod nwchem_output;
pub use nwchem_output::*;
mod pwscf;
pub use pwscf::*;
mod qchem_output;
pub use qchem_output::*;
mod shelx;
pub use shelx::*;
mod xsf;
pub use xsf::*;
mod gpr;
pub use gpr::*;
mod unixyz;
pub use unixyz::*;
mod viewmol;
pub use viewmol::*;
mod tinker;
pub use dlpoly::*;
pub use tinker::*;
mod molden;
pub use molden::*;
mod annotated;
mod annotated_fasta;
mod annotated_io;
mod checked_3d;
mod fragmentation;
mod hin;
mod mol_3d;
mod mol_depict;
mod mol_descriptors;
mod mol_edit;
mod smarts_explain;
mod smiles_lone_pair;
pub use fragmentation::*;
mod mol_fingerprints;
mod mol_io;
mod pdb_conect;
pub use chemdraw::*;
pub use pdb_conect::*;
mod aio_embed_fused;
mod aio_embed_seeds;
mod aio_seed_mmff;
mod compact_ensemble;
mod conformer_selection;
mod mol_reactions;
mod nucleic_acid;
mod pipeline_v2;
mod rdkit_3d;
mod rdkit_3d_tools;
mod rdkit_compat;
mod rooted;
mod stereo_cleanup;
#[cfg(test)]
mod tests;
mod uff_report;
mod uff_terminal_rescue;

pub use ensemble_v2::{embed_ensemble_v2_json, embed_smiles_batch_v2_json};
pub use format_io::*;
pub use hin::*;
pub use mol_3d::*;
pub use mol_depict::*;
pub use mol_descriptors::*;
pub use mol_edit::*;
pub use mol_fingerprints::*;
pub use mol_io::*;
pub use mol_reactions::*;
pub use nucleic_acid::*;
pub use pipeline_v2::embed_pipeline_v2_json;
pub use rdkit_compat::*;
pub use smiles_lone_pair::*;
pub use stereo_cleanup::*;

#[wasm_bindgen(start)]
pub fn start() {
    std::panic::set_hook(Box::new(|info| {
        web_sys::console::error_1(&info.to_string().into());
    }));
}

/// The `chematic-wasm` crate version (matches the workspace release version).
///
/// Lets callers (e.g. the browser playground demo) display the running
/// version without hardcoding it — `demo/index.html` previously had a
/// static version string that silently went stale across releases.
#[wasm_bindgen]
pub fn chematic_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Current WebAssembly linear-memory allocation in bytes.
///
/// This is an allocation boundary, not a resident-set or live-object estimate:
/// freed Rust allocations may remain in the linear-memory reservation. It exists
/// so browser benchmark harnesses can report that dimension explicitly instead
/// of inferring it from JavaScript heap snapshots.
#[wasm_bindgen]
pub fn wasm_linear_memory_bytes() -> usize {
    #[cfg(target_arch = "wasm32")]
    {
        core::arch::wasm32::memory_size(0) as usize * 65_536
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        0
    }
}

// High-level workflow APIs
pub mod workflow;

// ---------------------------------------------------------------------------
// MolHandle
// ---------------------------------------------------------------------------

/// A handle to a parsed molecule.  Owns the molecule behind an `Rc` so that
/// it can be cheaply cloned on the JS side without copying atom/bond data.
#[wasm_bindgen]
pub struct MolHandle {
    inner: std::rc::Rc<chematic_core::Molecule>,
}

/// The `atom_pseudo_labels_json` entry of a CDXML query atom.
fn query_label_json(label: &chematic_core::QueryLabel) -> serde_json::Value {
    let (kind, label) = match label {
        chematic_core::QueryLabel::Elements(list) => {
            let symbols: Vec<&str> = list
                .atomic_numbers()
                .iter()
                .filter_map(|&z| chematic_core::Element::from_atomic_number(z))
                .map(|element| element.symbol())
                .collect();
            let not = if list.is_negated() { "!" } else { "" };
            ("element_list", format!("[{not}{}]", symbols.join(",")))
        }
        _ => ("any_group", "G".to_string()),
    };
    serde_json::json!({ "kind": kind, "label": label, "r_group_number": null })
}

#[wasm_bindgen]
impl MolHandle {
    /// Number of heavy atoms (explicit atoms in the graph; does not count implicit H).
    pub fn atom_count(&self) -> usize {
        self.inner.atom_count()
    }

    /// Number of bonds.
    pub fn bond_count(&self) -> usize {
        self.inner.bond_count()
    }

    /// Index-aligned pseudoatom labels as stable JSON.
    ///
    /// Real atoms are `null`; wildcard entries are objects with `kind`,
    /// `label`, and nullable `r_group_number` fields. A drawn element list has
    /// kind `element_list` and a label such as `[C,N]` or `[!C,N]`; the `G`
    /// label has kind `any_group`.
    pub fn atom_pseudo_labels_json(&self) -> String {
        let labels = self
            .inner
            .atoms()
            .map(|(idx, atom)| {
                if !atom.wildcard {
                    return serde_json::Value::Null;
                }
                if let Some(label) = self.inner.query_label(idx) {
                    return query_label_json(label);
                }
                match self
                    .inner
                    .r_group_label(idx)
                    .and_then(|label| label.number())
                {
                    Some(number) => serde_json::json!({
                        "kind": "r_group",
                        "label": format!("R{number}"),
                        "r_group_number": number,
                    }),
                    None if self.inner.r_group_label(idx).is_some() => serde_json::json!({
                        "kind": "r_group",
                        "label": "R",
                        "r_group_number": null,
                    }),
                    None => serde_json::json!({
                        "kind": "wildcard",
                        "label": "*",
                        "r_group_number": null,
                    }),
                }
            })
            .collect::<Vec<_>>();
        serde_json::to_string(&labels).expect("pseudoatom label JSON is serializable")
    }

    /// Molecular formula string (Hill notation: C first, H second, then alphabetical).
    pub fn formula(&self) -> String {
        chematic_chem::calc_mol_formula(&self.inner)
    }

    /// Total formula with explicit isotope labels, hydrogens and net charge.
    /// D/T use [2H]/[3H]; maps/stereo and isotope locations are not encoded.
    pub fn formula_with_isotopes(&self) -> String {
        chematic_chem::calc_mol_formula_with_isotopes(&self.inner)
    }

    /// Canonical SMILES string.
    pub fn canonical_smiles(&self) -> String {
        chematic_smiles::canonical_smiles(&self.inner)
    }

    /// Canonical SMILES exactly as RDKit 2026.03.1 writes it
    /// (`Chem.MolToSmiles(Chem.MolFromSmiles(s))` for a molecule parsed
    /// from the SMILES `s`). Throws instead of returning a string for
    /// inputs the RDKit port does not model or that RDKit's sanitization
    /// rejects; `canonical_smiles` is unchanged.
    pub fn rdkit_smiles(&self) -> Result<String, JsValue> {
        chematic_smiles::rdkit_canonical_smiles(&self.inner)
            .map_err(|e| JsValue::from_str(&e.to_string()))
    }

    /// Copy the molecule with RDKit's SMILES reader conventions, including
    /// its stereo tags and hydrogen suppression. Throws when conversion
    /// cannot represent the input.
    pub fn rdkit_parsed(&self) -> Result<MolHandle, JsValue> {
        let molecule = chematic_smiles::rdkit_parsed_molecule(&self.inner)
            .ok_or_else(|| JsValue::from_str("RDKit could not represent this molecule"))?;
        Ok(MolHandle {
            inner: std::rc::Rc::new(molecule),
        })
    }

    /// Average molecular weight (Da).
    pub fn molecular_weight(&self) -> f64 {
        chematic_chem::molecular_weight(&self.inner)
    }

    /// Topological polar surface area (Å²): the N and O contributions, like
    /// RDKit's default.
    pub fn tpsa(&self) -> f64 {
        chematic_chem::tpsa(&self.inner)
    }

    /// TPSA (Å²) with the S and P contributions as well (RDKit's
    /// `includeSandP=True`). Up to 1.4 this was `tpsa`.
    pub fn tpsa_including_s_and_p(&self) -> f64 {
        chematic_chem::tpsa_including_s_and_p(&self.inner)
    }

    /// Returns `true` if the molecule satisfies Lipinski's Rule of Five.
    pub fn lipinski_passes(&self) -> bool {
        chematic_chem::lipinski_passes(&self.inner)
    }

    /// Number of non-hydrogen heavy atoms.
    pub fn heavy_atom_count(&self) -> usize {
        chematic_chem::heavy_atom_count(&self.inner)
    }

    /// Number of hydrogen bond donors (N-H or O-H groups).
    pub fn hbd_count(&self) -> usize {
        chematic_chem::hbd_count(&self.inner)
    }

    /// Number of hydrogen bond acceptors (Lipinski: all N and O atoms).
    pub fn hba_count(&self) -> usize {
        chematic_chem::hba_count(&self.inner)
    }

    /// Crippen–Wildman octanol/water partition coefficient (LogP).
    pub fn logp_crippen(&self) -> f64 {
        chematic_chem::logp_crippen(&self.inner)
    }

    /// Fraction of sp3 carbons (Fsp3).
    pub fn fsp3(&self) -> f64 {
        chematic_chem::fsp3(&self.inner)
    }

    /// Number of aromatic rings (all ring atoms aromatic).
    pub fn aromatic_ring_count(&self) -> usize {
        chematic_chem::aromatic_ring_count(&self.inner)
    }

    /// Quantitative Estimate of Drug-likeness (QED); range [0, 1].
    pub fn qed(&self) -> f64 {
        chematic_chem::qed(&self.inner)
    }

    /// Monoisotopic (exact) mass.
    pub fn exact_mass(&self) -> f64 {
        chematic_chem::exact_mass(&self.inner)
    }

    /// Number of rotatable bonds.
    pub fn rotatable_bond_count(&self) -> usize {
        chematic_chem::rotatable_bond_count(&self.inner)
    }

    /// Wildman–Crippen molar refractivity (MR).
    pub fn molar_refractivity(&self) -> f64 {
        chematic_chem::molar_refractivity(&self.inner)
    }

    /// Sum of formal charges.
    pub fn formal_charge_sum(&self) -> i32 {
        chematic_chem::formal_charge_sum(&self.inner)
    }

    /// Returns `true` if the molecule passes Veber's oral bioavailability criteria
    /// (TPSA ≤ 140 Å² and rotatable bonds ≤ 10).
    pub fn veber_passes(&self) -> bool {
        chematic_chem::veber_passes(&self.inner)
    }

    /// Returns `true` if the molecule passes Egan's absorption criteria
    /// (TPSA ≤ 131.6 Å² and LogP ≤ 5.88).
    pub fn egan_passes(&self) -> bool {
        chematic_chem::egan_passes(&self.inner)
    }

    /// Returns `true` if the molecule passes the REOS (Rapid Elimination Of Swill) filter.
    pub fn reos_passes(&self) -> bool {
        chematic_chem::reos_passes(&self.inner)
    }

    /// Returns `true` if the molecule passes Ghose's drug-likeness filter
    /// (MW 160–480, LogP −0.4–5.6, HeavyAtoms 20–70, MR 40–130).
    pub fn ghose_passes(&self) -> bool {
        chematic_chem::ghose_passes(&self.inner)
    }

    /// Number of heteroatoms (non-C, non-H heavy atoms).
    pub fn num_heteroatoms(&self) -> usize {
        chematic_chem::num_heteroatoms(&self.inner)
    }

    /// Total number of rings (SSSR count).
    pub fn ring_count(&self) -> usize {
        chematic_chem::ring_count(&self.inner)
    }

    /// Number of rings using RDKit's symmetrized-SSSR semantics.
    pub fn num_rings(&self) -> usize {
        chematic_chem::rdkit_num_rings(&self.inner)
    }

    /// Number of assigned stereocenters (R/S).
    pub fn num_stereocenters(&self) -> usize {
        chematic_chem::num_stereocenters(&self.inner)
    }

    /// Atom indices of potential tetrahedral stereocenters.
    pub fn potential_stereocenter_indices(&self) -> Vec<u32> {
        chematic_chem::potential_stereocenter_indices(&self.inner)
            .into_iter()
            .map(|idx| idx.0)
            .collect()
    }

    /// Returns `true` if the molecule has no PAINS structural alerts.
    pub fn pains_passes(&self) -> bool {
        chematic_chem::pains_passes(&self.inner)
    }

    /// Returns `true` if the molecule has no Brenk structural alerts.
    ///
    /// This uses the same conservative core contract as the Rust, Python, and
    /// MCP bindings: an alert-search budget exhaustion is not reported as a
    /// clean pass.
    pub fn brenk_passes(&self) -> bool {
        chematic_chem::brenk_passes(&self.inner)
    }

    /// Number of aromatic rings containing at least one heteroatom (N, O, S, …).
    pub fn num_aromatic_heterocycles(&self) -> usize {
        chematic_chem::num_aromatic_heterocycles(&self.inner)
    }

    /// Number of non-aromatic rings containing at least one heteroatom.
    pub fn num_aliphatic_heterocycles(&self) -> usize {
        chematic_chem::num_aliphatic_heterocycles(&self.inner)
    }

    /// Number of fully saturated rings containing at least one heteroatom.
    pub fn num_saturated_heterocycles(&self) -> usize {
        chematic_chem::num_saturated_heterocycles(&self.inner)
    }

    /// Number of spiro atoms (sole shared atom between exactly 2 rings).
    pub fn num_spiro_atoms(&self) -> usize {
        chematic_chem::num_spiro_atoms(&self.inner)
    }

    /// Number of bridgehead atoms (shared by ≥2 rings with ≥3 ring bonds).
    pub fn num_bridgehead_atoms(&self) -> usize {
        chematic_chem::num_bridgehead_atoms(&self.inner)
    }

    /// 2D SVG depiction of the molecule (CPK coloring).
    pub fn depict_svg(&self) -> String {
        chematic_mol::stereo_depiction::with_stereo_depiction(
            &self.inner,
            chematic_depict::render_svg,
        )
    }

    /// 2D SVG depiction with style options.
    pub fn depict_svg_opts(&self, opts: &DepictOptions) -> String {
        let labels = &opts.label_colors;
        let opts = opts.to_render_options();
        chematic_mol::stereo_depiction::with_stereo_depiction(&self.inner, |m, layout| {
            chematic_depict::render_svg_with_label_colors(m, layout, &opts, labels)
        })
    }

    /// 2D PNG depiction — not available in the WASM build (PNG stack disabled to reduce bundle size).
    /// Use `depict_svg()` in browser contexts; rasterize client-side if needed.
    pub fn depict_png(&self) -> Vec<u8> {
        // tiny-skia is excluded from the WASM build to save ~200 KB.
        // Browsers can display SVG directly; client-side rasterization via Canvas API is preferred.
        Vec::new()
    }

    // -----------------------------------------------------------------------
    // Topological descriptors (Sprint G)
    // -----------------------------------------------------------------------

    /// Wiener topological index (sum of all pairwise shortest-path distances).
    pub fn wiener_index(&self) -> f64 {
        chematic_chem::wiener_index(&self.inner)
    }

    /// Hall–Kier κ1 shape index.
    pub fn kappa1(&self) -> f64 {
        chematic_chem::kappa1(&self.inner)
    }

    /// Hall–Kier κ2 shape index.
    pub fn kappa2(&self) -> f64 {
        chematic_chem::kappa2(&self.inner)
    }

    /// Hall–Kier κ3 shape index.
    pub fn kappa3(&self) -> f64 {
        chematic_chem::kappa3(&self.inner)
    }

    /// Kier–Hall χ0 molecular connectivity index.
    pub fn chi0(&self) -> f64 {
        chematic_chem::chi0(&self.inner)
    }

    /// Kier–Hall χ1 molecular connectivity index.
    pub fn chi1(&self) -> f64 {
        chematic_chem::chi1(&self.inner)
    }

    /// Kier–Hall χ2 molecular connectivity index.
    pub fn chi2(&self) -> f64 {
        chematic_chem::chi2(&self.inner)
    }

    /// Kier–Hall χ3 molecular connectivity index.
    pub fn chi3(&self) -> f64 {
        chematic_chem::chi3(&self.inner)
    }

    /// Kier–Hall χ4 molecular connectivity index.
    pub fn chi4(&self) -> f64 {
        chematic_chem::chi4(&self.inner)
    }

    /// Kier–Hall χ0v valence-weighted connectivity index.
    pub fn chi0v(&self) -> f64 {
        chematic_chem::chi0v(&self.inner)
    }

    /// Kier–Hall χ1v valence-weighted connectivity index.
    pub fn chi1v(&self) -> f64 {
        chematic_chem::chi1v(&self.inner)
    }

    /// Kier–Hall χ2v valence-weighted connectivity index.
    pub fn chi2v(&self) -> f64 {
        chematic_chem::chi2v(&self.inner)
    }

    /// Kier–Hall χ3v valence-weighted connectivity index.
    pub fn chi3v(&self) -> f64 {
        chematic_chem::chi3v(&self.inner)
    }

    /// Kier–Hall χ4v valence-weighted connectivity index.
    pub fn chi4v(&self) -> f64 {
        chematic_chem::chi4v(&self.inner)
    }

    /// Bertz complexity index (BertzCT).
    pub fn bertz_ct(&self) -> f64 {
        chematic_chem::bertz_ct(&self.inner)
    }

    /// Labute approximate surface area (Å²).
    pub fn labute_asa(&self) -> f64 {
        chematic_chem::labute_asa(&self.inner)
    }

    // -----------------------------------------------------------------------
    // Morgan count fingerprint (Sprint G)
    // -----------------------------------------------------------------------

    /// Morgan count fingerprint as a JSON object string (`{"<hash>": count, …}`).
    ///
    /// `radius` controls the ECFP radius (2 = ECFP4-equivalent).
    pub fn morgan_fp_counts_json(&self, radius: u32) -> String {
        let counts = chematic_fp::morgan_fp_counts(&self.inner, radius);
        let mut pairs: Vec<(u64, u32)> = counts.into_iter().collect();
        pairs.sort_by_key(|(k, _)| *k);
        let entries: Vec<String> = pairs.iter().map(|(k, v)| format!("\"{k}\": {v}")).collect();
        format!("{{{}}}", entries.join(", "))
    }

    // -----------------------------------------------------------------------
    // EState descriptors (Sprint P)
    // -----------------------------------------------------------------------

    /// Sum of EState indices over all heavy atoms.
    pub fn sum_estate(&self) -> f64 {
        chematic_chem::sum_estate(&self.inner)
    }

    /// Maximum EState index across all heavy atoms.
    pub fn max_estate(&self) -> f64 {
        chematic_chem::max_estate(&self.inner)
    }

    /// Minimum EState index across all heavy atoms.
    pub fn min_estate(&self) -> f64 {
        chematic_chem::min_estate(&self.inner)
    }

    // -----------------------------------------------------------------------
    // Ring / stereo descriptor completions (Sprint W)
    // -----------------------------------------------------------------------

    /// Count of aliphatic (non-aromatic) rings in the SSSR.
    pub fn num_aliphatic_rings(&self) -> usize {
        chematic_chem::num_aliphatic_rings(&self.inner)
    }

    /// Count of fully saturated rings in the SSSR.
    pub fn num_saturated_rings(&self) -> usize {
        chematic_chem::num_saturated_rings(&self.inner)
    }

    /// Count of tetrahedral stereocenters with unspecified configuration.
    pub fn num_unspecified_stereocenters(&self) -> usize {
        chematic_chem::num_unspecified_stereocenters(&self.inner)
    }

    /// Non-standard InChI-like string (pure-Rust, starts with `InChI=1/`); not
    /// IUPAC standard InChI.
    pub fn approximate_inchi(&self) -> String {
        chematic_inchi::approximate_inchi(&self.inner)
    }

    /// @deprecated Not standard InChI. Use `to_standard_inchi`, or
    /// `approximate_inchi` for the same value under its new name.
    pub fn to_inchi(&self) -> String {
        self.approximate_inchi()
    }

    /// Non-standard InChIKey-shaped identifier (second block ends in `NA`); not
    /// a standard IUPAC InChIKey.
    pub fn approximate_inchikey(&self) -> String {
        chematic_inchi::approximate_inchi_key(&self.approximate_inchi())
    }

    /// @deprecated Not a standard InChIKey. Use `to_standard_inchikey`, or
    /// `approximate_inchikey` for the same value under its new name.
    pub fn to_inchikey(&self) -> String {
        self.approximate_inchikey()
    }

    /// Standard IUPAC InChI (`InChI=1S/...`) from the bundled IUPAC InChI
    /// library 1.07.5, the same output as the native builds. Throws when the
    /// library refuses the molecule. Needs the `standard-inchi` feature (on in
    /// the published npm package).
    #[cfg(feature = "standard-inchi")]
    pub fn to_standard_inchi(&self) -> Result<String, JsValue> {
        mol_io::standard_inchi_of(&self.inner)
    }

    /// Standard IUPAC InChIKey (`XXXXXXXXXXXXXX-XXXXXXXXSA-N`) of
    /// [`Self::to_standard_inchi`]. Throws when the library refuses the molecule.
    #[cfg(feature = "standard-inchi")]
    pub fn to_standard_inchikey(&self) -> Result<String, JsValue> {
        mol_io::standard_inchikey_of(&self.inner)
    }

    /// LogD (distribution coefficient) at a specific pH.
    ///
    /// Accounts for ionization state: neutral molecules return LogP unchanged,
    /// ionizable molecules are adjusted by log(neutral_fraction).
    pub fn logd_at_ph(&self, ph: f64) -> f64 {
        chematic_chem::logd_simple(&self.inner, ph)
    }

    /// Most acidic pKa in the molecule, or NaN if no acidic site.
    pub fn pka_acid_value(&self) -> f64 {
        chematic_chem::pka_acid(&self.inner).unwrap_or(f64::NAN)
    }

    /// Most basic pKa in the molecule, or NaN if no basic site.
    pub fn pka_base_value(&self) -> f64 {
        chematic_chem::pka_base(&self.inner).unwrap_or(f64::NAN)
    }

    /// Clark (2000) blood-brain barrier logBB score.
    /// logBB > −1.0 = likely CNS penetrant.
    pub fn bbb_score(&self) -> f64 {
        chematic_chem::bbb_score(&self.inner)
    }

    /// Returns true when TPSA < 90 Å², MW < 400, HBD ≤ 3.
    pub fn bbb_passes(&self) -> bool {
        chematic_chem::bbb_passes(&self.inner)
    }

    /// Palm (1997) Caco-2 intestinal permeability (logPCaco2).
    /// > −5.5 = high permeability.
    pub fn caco2_permeability(&self) -> f64 {
        chematic_chem::caco2_permeability(&self.inner)
    }

    /// hERG cardiac toxicity risk score (0.0–1.0).
    pub fn herg_risk_score(&self) -> f64 {
        chematic_chem::herg_risk_score(&self.inner)
    }

    /// CYP3A4 metabolic inhibition risk score (0.0–1.0).
    pub fn cyp3a4_inhibition_risk(&self) -> f64 {
        chematic_chem::cyp3a4_inhibition_risk(&self.inner)
    }

    /// LogD profile across a pH range as JSON.
    ///
    /// Returns `[{"ph":0.0,"logd":2.5}, ...]` with `steps` evenly-spaced pH points.
    pub fn logd_profile_json(&self, ph_start: f64, ph_end: f64, steps: usize) -> String {
        let profile = chematic_chem::logd_profile(&self.inner, ph_start, ph_end, steps);
        let items: Vec<String> = profile
            .iter()
            .map(|(ph, ld)| format!(r#"{{"ph":{ph:.2},"logd":{ld:.4}}}"#))
            .collect();
        format!("[{}]", items.join(","))
    }

    /// Neutral isotope distribution as JSON without fixed-decimal rounding.
    ///
    /// Returns `[{"mass":100.0,"abundance":0.9},...]` sorted by mass.
    /// `resolution` is the peak-merging threshold in Da. Output exceeding
    /// the WASM byte limit is rejected.
    pub fn isotope_distribution_json(&self, resolution: f64) -> Result<String, JsValue> {
        let dist = chematic_chem::isotope_distribution_checked(&self.inner, resolution, 1_000_000)
            .map_err(|e| JsValue::from_str(&format!("isotope distribution: {e:?}")))?;
        let mut out = String::from("[");
        for (mass, abundance) in dist {
            let item =
                serde_json::to_string(&serde_json::json!({"mass":mass,"abundance":abundance}))
                    .map_err(|e| JsValue::from_str(&format!("isotope JSON: {e}")))?;
            let separator = usize::from(out.len() > 1);
            if out
                .len()
                .saturating_add(separator)
                .saturating_add(item.len())
                .saturating_add(1)
                > WASM_MAX_OUTPUT_BYTES
            {
                return Err(JsValue::from_str(
                    "isotope distribution output exceeds the WASM output limit",
                ));
            }
            if separator != 0 {
                out.push(',');
            }
            out.push_str(&item);
        }
        out.push(']');
        Ok(out)
    }

    /// Approximate neutral isotope distribution as JSON. Coordinates are not
    /// involved; `bin_width_da` and the three limits have the same meaning as
    /// the Rust API. Probability accounting is an estimate, not a certified
    /// per-peak bound. Browser work is capped at 10,000 retained peaks,
    /// 100,000 intermediate products and 5,000,000 interactions.
    pub fn isotope_distribution_approximate_json(
        &self,
        bin_width_da: f64,
        max_discarded_probability: f64,
        max_peaks: usize,
        max_intermediate_peaks: usize,
        max_interactions: usize,
    ) -> Result<String, JsValue> {
        let options = isotope_approx_binding::options(
            bin_width_da,
            max_discarded_probability,
            max_peaks,
            max_intermediate_peaks,
            max_interactions,
        )?;
        let result = chematic_chem::isotope_distribution_approximate(&self.inner, options)
            .map_err(|e| JsValue::from_str(&format!("isotope approximation: {e}")))?;
        isotope_approx_binding::serialize(result)
    }

    /// Randić connectivity index (χ₀).
    ///
    /// χ₀ = Σ 1/√(d_i × d_j) over all bonds, where d is heavy-atom degree.
    pub fn randic_index(&self) -> f64 {
        chematic_chem::randic_index(&self.inner)
    }

    /// Zagreb index M1: Σ d_i² over all heavy atoms.
    pub fn zagreb_index_m1(&self) -> u32 {
        chematic_chem::zagreb_index_m1(&self.inner)
    }

    /// Generate IUPAC systematic name for the molecule.
    ///
    /// Returns the name string on success, or an empty string when the
    /// structure is outside the supported naming scope (complex polycyclics,
    /// multi-functional groups, etc.).
    pub fn iupac_name(&self) -> String {
        chematic_iupac::name(&self.inner).unwrap_or_default()
    }

    /// IUPAC name with CIP stereo descriptors: `(R)-butan-2-ol`,
    /// `(E)-but-2-ene`, `(2R,3S)-3-methylpentan-2-ol`.
    ///
    /// Returns an empty string when the structure is outside the naming
    /// scope or a stereo descriptor cannot be given a locant.
    pub fn iupac_name_stereo(&self) -> String {
        chematic_chem::iupac_name_stereo(&self.inner).unwrap_or_default()
    }

    /// Assign CIP (R/S/E/Z) stereocenters and return JSON.
    ///
    /// Format: `{"centers":[{"atom":0,"code":"R"},{"atom":3,"code":"E"}]}`
    pub fn assign_cip_json(&self) -> String {
        use chematic_chem::assign_cip;
        use chematic_core::CipCode;
        let assignment = assign_cip(&self.inner);
        let centers: Vec<String> = assignment
            .assignments
            .iter()
            .map(|(idx, code)| {
                let code_str = match code {
                    CipCode::R => "R",
                    CipCode::S => "S",
                    CipCode::E => "E",
                    CipCode::Z => "Z",
                    CipCode::LowerR => "r",
                    CipCode::LowerS => "s",
                };
                format!(r#"{{"atom":{},"code":"{}"}}"#, idx.0, code_str)
            })
            .collect();
        format!(r#"{{"centers":[{}]}}"#, centers.join(","))
    }
}

// ---------------------------------------------------------------------------
// Free functions exported to JS
// ---------------------------------------------------------------------------

/// Returns `true` if the SMILES string can be parsed without error.
#[wasm_bindgen]
pub fn is_valid_smiles(s: &str) -> bool {
    if s.len() > WASM_MAX_INPUT_BYTES {
        return false;
    }
    match chematic_smiles::parse(s) {
        Ok(mol) => mol.atom_count() <= WASM_MAX_ATOMS,
        Err(_) => false,
    }
}

// ---------------------------------------------------------------------------
// DepictOptions
// ---------------------------------------------------------------------------

/// Style options for [`MolHandle::depict_svg_opts`].
///
/// Construct with `new DepictOptions()`, then call setters:
/// ```js
/// const opts = new DepictOptions();
/// opts.set_background("transparent");
/// opts.set_dark(true);
/// opts.set_width(240);
/// opts.set_height(240);
/// ```
#[wasm_bindgen]
pub struct DepictOptions {
    // R5: store RenderOptions directly; only the JS-incompatible HashSet fields are separate.
    inner: chematic_depict::RenderOptions,
    highlight_atoms: Vec<u32>,
    highlight_bonds: Vec<u32>,
    atom_color_entries: Vec<(u32, String)>,
    label_colors: chematic_depict::LabelColors,
}

impl Default for DepictOptions {
    fn default() -> Self {
        Self::new()
    }
}

#[wasm_bindgen]
impl DepictOptions {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Self {
        Self {
            inner: chematic_depict::RenderOptions::default(),
            highlight_atoms: vec![],
            highlight_bonds: vec![],
            atom_color_entries: vec![],
            label_colors: chematic_depict::LabelColors::new(),
        }
    }

    pub fn set_width(&mut self, w: u32) {
        self.inner.width = Some(w);
    }
    pub fn set_height(&mut self, h: u32) {
        self.inner.height = Some(h);
    }
    pub fn set_padding(&mut self, p: f64) {
        self.inner.padding = p;
    }
    pub fn set_background(&mut self, bg: String) {
        self.inner.background = bg;
    }
    pub fn set_dark(&mut self, dark: bool) {
        self.inner.dark = dark;
    }
    pub fn set_highlight_atoms(&mut self, atoms: Vec<u32>) {
        self.highlight_atoms = atoms;
    }
    pub fn set_highlight_bonds(&mut self, bonds: Vec<u32>) {
        self.highlight_bonds = bonds;
    }
    pub fn set_highlight_color(&mut self, color: String) {
        self.inner.highlight_color = color;
    }
    /// Set a per-atom color override (CSS color string).  Calling multiple times
    /// for the same `idx` uses the last value.  The atom is highlighted even if
    /// not in `set_highlight_atoms`.
    pub fn set_atom_color(&mut self, idx: u32, color: String) {
        self.atom_color_entries.push((idx, color));
    }
    /// Set the atom-label text color for every atom of `atomic_number`
    /// (CSS color). Only the label fill changes: no highlight is added and
    /// bond/highlight colors are untouched. Overridden by `set_atom_label_color`.
    pub fn set_element_label_color(&mut self, atomic_number: u8, color: String) {
        self.label_colors.by_element.insert(atomic_number, color);
    }
    /// Set the label text color of one atom (CSS color). Takes precedence over
    /// `set_element_label_color` and the default palette; unlike
    /// `set_atom_color` it does not highlight the atom. Last call wins.
    pub fn set_atom_label_color(&mut self, idx: u32, color: String) {
        self.label_colors
            .by_atom
            .insert(chematic_core::AtomIdx(idx), color);
    }
    /// Apply an accessible label palette preset: `"light"` (checked at
    /// >= 4.5:1 on `#FFFFFF`) or `"dark"` (checked on `#0E2231`). Replaces
    /// any element label colors set before; per-atom label colors still win.
    /// Returns `false` (and changes nothing) for any other name. Contrast on
    /// other backgrounds is the caller's responsibility.
    pub fn use_accessible_label_palette(&mut self, theme: &str) -> bool {
        let theme = match theme {
            "light" => chematic_depict::LabelPaletteTheme::Light,
            "dark" => chematic_depict::LabelPaletteTheme::Dark,
            _ => return false,
        };
        self.label_colors.by_element = chematic_depict::LabelColors::accessible(theme).by_element;
        true
    }
    /// Remove all element and per-atom label color overrides.
    pub fn clear_label_colors(&mut self) {
        self.label_colors = chematic_depict::LabelColors::new();
    }
    pub fn set_atom_ids(&mut self, v: bool) {
        self.inner.atom_ids = v;
    }
    pub fn set_show_atom_indices(&mut self, v: bool) {
        self.inner.show_atom_indices = v;
    }
    pub fn set_kekulize(&mut self, v: bool) {
        self.inner.kekulize = v;
    }

    pub(crate) fn to_render_options(&self) -> chematic_depict::RenderOptions {
        let mut ro = self.inner.clone();
        ro.highlight_atoms = self
            .highlight_atoms
            .iter()
            .map(|&i| chematic_core::AtomIdx(i))
            .collect();
        ro.highlight_bonds = self
            .highlight_bonds
            .iter()
            .map(|&i| chematic_core::BondIdx(i))
            .collect();
        ro.atom_color_map = self
            .atom_color_entries
            .iter()
            .map(|(i, c)| (chematic_core::AtomIdx(*i), c.clone()))
            .collect(); // last write wins for duplicate indices
        ro
    }
}

// ---------------------------------------------------------------------------
// Free functions exported to JS
// ---------------------------------------------------------------------------

fn bond_in_ring(
    mol: &chematic_core::Molecule,
    a: chematic_core::AtomIdx,
    b: chematic_core::AtomIdx,
) -> bool {
    let rings = chematic_perception::find_sssr(mol);
    for ring in rings.rings() {
        let n = ring.len();
        for i in 0..n {
            if (ring[i] == a && ring[(i + 1) % n] == b) || (ring[i] == b && ring[(i + 1) % n] == a)
            {
                return true;
            }
        }
    }
    false
}

// ---------------------------------------------------------------------------
// Sprint V: scaffold, tautomers, standardization, MACCS, bulk descriptors
// ---------------------------------------------------------------------------

/// Escape a string for use as a JSON string value.
fn escape_json_string(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

/// Serialize a JSON string value without duplicating escaping rules at call sites.
fn json_string(s: &str) -> String {
    serde_json::to_string(s).expect("serializing a string cannot fail")
}

/// Return a consistently shaped JSON error object.
fn json_error(message: impl std::fmt::Display) -> String {
    serde_json::json!({ "error": message.to_string() }).to_string()
}

fn json_option_string_array(values: &[Option<String>]) -> String {
    let items = values
        .iter()
        .map(|value| match value {
            Some(s) => format!(r#""{}""#, escape_json_string(s)),
            None => "null".to_string(),
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("[{items}]")
}

fn json_option_u8_array(values: &[Option<u8>]) -> String {
    let items = values
        .iter()
        .map(|value| value.map_or_else(|| "null".to_string(), |v| v.to_string()))
        .collect::<Vec<_>>()
        .join(",");
    format!("[{items}]")
}

fn enforce_wasm_input_len(label: &str, input: &str) -> Result<(), JsValue> {
    if input.len() > WASM_MAX_INPUT_BYTES {
        return Err(JsValue::from_str(&format!(
            "{label} exceeds maximum input size ({} > {} bytes)",
            input.len(),
            WASM_MAX_INPUT_BYTES
        )));
    }
    Ok(())
}

fn enforce_wasm_molecule_size(mol: &chematic_core::Molecule) -> Result<(), JsValue> {
    if mol.atom_count() > WASM_MAX_ATOMS {
        return Err(JsValue::from_str(&format!(
            "Molecule exceeds maximum atom count ({} > {})",
            mol.atom_count(),
            WASM_MAX_ATOMS
        )));
    }
    Ok(())
}

pub(crate) fn bounded_json_string<T: serde::Serialize>(value: &T) -> Result<String, JsValue> {
    let output = serde_json::to_string(value).map_err(|e| JsValue::from_str(&e.to_string()))?;
    if output.len() > WASM_MAX_OUTPUT_BYTES {
        return Err(JsValue::from_str(&format!(
            "JSON output exceeds maximum size ({} > {WASM_MAX_OUTPUT_BYTES} bytes)",
            output.len()
        )));
    }
    Ok(output)
}

fn parse_wasm_string_json_array(json: &str, label: &str) -> Result<Vec<String>, JsValue> {
    enforce_wasm_input_len(label, json)?;
    let values: Vec<String> = serde_json::from_str(json)
        .map_err(|e| JsValue::from_str(&format!("{label} must be a JSON array of strings: {e}")))?;
    if values.len() > WASM_MAX_BATCH_ITEMS {
        return Err(JsValue::from_str(&format!(
            "{label} exceeds maximum item count ({} > {})",
            values.len(),
            WASM_MAX_BATCH_ITEMS
        )));
    }
    if let Some((idx, value)) = values
        .iter()
        .enumerate()
        .find(|(_, value)| value.len() > WASM_MAX_JSON_STRING_BYTES)
    {
        return Err(JsValue::from_str(&format!(
            "{label}[{idx}] exceeds maximum string size ({} > {} bytes)",
            value.len(),
            WASM_MAX_JSON_STRING_BYTES
        )));
    }
    Ok(values)
}

/// Internal helper: extract SMILES strings from a JSON array like `["CC","c1ccccc1"]`.
fn parse_smiles_json_array(json: &str) -> Result<Vec<String>, JsValue> {
    parse_wasm_string_json_array(json, "smiles_json")
}

// ---------------------------------------------------------------------------
// Sprint BB — BB-3: ConformerEnsemble WASM wrapper
// ---------------------------------------------------------------------------

/// BFS from `start`, excluding `core_atoms`, build a sub-molecule, return canonical SMILES.
fn rgroup_fragment_smiles(
    mol: &chematic_core::Molecule,
    start: chematic_core::AtomIdx,
    core_atoms: &std::collections::HashSet<chematic_core::AtomIdx>,
) -> String {
    use chematic_core::{Atom, AtomIdx, MoleculeBuilder};
    use std::collections::{HashMap, HashSet, VecDeque};

    // BFS to collect non-core atoms reachable from `start`.
    let mut fragment: Vec<AtomIdx> = Vec::new();
    let mut visited: HashSet<AtomIdx> = HashSet::new();
    let mut queue: VecDeque<AtomIdx> = VecDeque::new();
    queue.push_back(start);
    while let Some(idx) = queue.pop_front() {
        if visited.contains(&idx) || core_atoms.contains(&idx) {
            continue;
        }
        visited.insert(idx);
        fragment.push(idx);
        for (neighbor, _) in mol.neighbors(idx) {
            if !visited.contains(&neighbor) {
                queue.push_back(neighbor);
            }
        }
    }

    if fragment.is_empty() {
        return String::new();
    }

    let fragment_set: HashSet<AtomIdx> = fragment.iter().copied().collect();

    // Build sub-molecule.
    let mut builder = MoleculeBuilder::new();
    let mut idx_map: HashMap<AtomIdx, AtomIdx> = HashMap::new();

    for &orig in &fragment {
        let atom = mol.atom(orig);
        let mut a = Atom::new(atom.element);
        a.charge = atom.charge;
        a.isotope = atom.isotope;
        a.aromatic = atom.aromatic;
        a.chirality = atom.chirality;
        a.hydrogen_count = atom.hydrogen_count;
        a.atom_map = atom.atom_map;
        let new_idx = builder.add_atom(a);
        idx_map.insert(orig, new_idx);
    }

    for (_, bond) in mol.bonds() {
        if fragment_set.contains(&bond.atom1)
            && fragment_set.contains(&bond.atom2)
            && let (Some(&n1), Some(&n2)) = (idx_map.get(&bond.atom1), idx_map.get(&bond.atom2))
        {
            let _ = builder.add_bond(n1, n2, bond.order);
        }
    }

    chematic_smiles::canonical_smiles(&builder.build())
}

// ---------------------------------------------------------------------------
// Sprint AA: FCFP bitvecs, Dice ECFP6, write_smiles, reaction normalization
// ---------------------------------------------------------------------------

mod pdbqt_checked;
pub use pdbqt_checked::*;
mod pdbqt_data;
pub use pdbqt_data::*;
