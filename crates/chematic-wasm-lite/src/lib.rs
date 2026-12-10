//! Small browser build of chematic.
//!
//! The full `chematic-wasm` package carries every file format, 3D embedding,
//! force fields and the IUPAC InChI library, which makes its first download
//! several megabytes. This crate exports the subset a search page needs:
//! parse SMILES, match SMARTS (one pattern or a compiled set), fingerprints and
//! similarity, common descriptors and a 2D SVG depiction. Results are the same
//! as the full package's functions of the same purpose.

use std::rc::Rc;

use chematic_core::Molecule;
use wasm_bindgen::prelude::*;

const MAX_INPUT_BYTES: usize = 1_000_000;
const MAX_ATOMS: usize = 10_000;
const MAX_MATCHES: usize = 10_000;
const MAX_SMARTS_VISITS: u64 = 1_000_000;

fn err(e: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&e.to_string())
}

fn check_len(label: &str, s: &str) -> Result<(), JsValue> {
    if s.len() > MAX_INPUT_BYTES {
        return Err(err(format_args!(
            "{label} exceeds maximum input size ({} > {MAX_INPUT_BYTES} bytes)",
            s.len()
        )));
    }
    Ok(())
}

fn parse_query(smarts: &str) -> Result<chematic_smarts::QueryMolecule, JsValue> {
    check_len("smarts", smarts)?;
    chematic_smarts::parse_smarts(smarts).map_err(|e| err(format_args!("{e:?}")))
}

fn match_config() -> chematic_smarts::MatchConfig {
    chematic_smarts::MatchConfig {
        max_matches: Some(MAX_MATCHES),
        use_chirality: false,
        // As in RDKit (and chematic's Rust and Python APIs): an isotope in
        // the query constrains the match, `[13C]` does not match `C`.
        use_isotopes: true,
        uniquify: true,
        max_visit_budget: Some(MAX_SMARTS_VISITS),
    }
}

/// A parsed molecule.
#[wasm_bindgen]
pub struct Mol {
    inner: Rc<Molecule>,
}

/// Parse a SMILES string. Throws on invalid input.
#[wasm_bindgen(js_name = parseSmiles)]
pub fn parse_smiles(smiles: &str) -> Result<Mol, JsValue> {
    check_len("smiles", smiles)?;
    let mol = chematic_smiles::parse(smiles).map_err(err)?;
    if mol.atom_count() > MAX_ATOMS {
        return Err(err(format_args!(
            "Molecule exceeds maximum atom count ({} > {MAX_ATOMS})",
            mol.atom_count()
        )));
    }
    Ok(Mol {
        inner: Rc::new(mol),
    })
}

#[wasm_bindgen]
impl Mol {
    /// Number of atoms (hydrogens written in the SMILES included).
    #[wasm_bindgen(js_name = numAtoms)]
    pub fn num_atoms(&self) -> usize {
        self.inner.atom_count()
    }

    /// Canonical SMILES.
    #[wasm_bindgen(js_name = canonicalSmiles)]
    pub fn canonical_smiles(&self) -> String {
        chematic_smiles::canonical_smiles(&self.inner)
    }

    /// Hill-order molecular formula.
    pub fn formula(&self) -> String {
        chematic_chem::calc_mol_formula(&self.inner)
    }

    /// Average molecular weight.
    #[wasm_bindgen(js_name = molecularWeight)]
    pub fn molecular_weight(&self) -> f64 {
        chematic_chem::molecular_weight(&self.inner)
    }

    /// Wildman-Crippen logP.
    #[wasm_bindgen(js_name = logP)]
    pub fn log_p(&self) -> f64 {
        chematic_chem::logp_crippen(&self.inner)
    }

    /// Topological polar surface area.
    pub fn tpsa(&self) -> f64 {
        chematic_chem::tpsa(&self.inner)
    }

    /// Hydrogen-bond donors.
    pub fn hbd(&self) -> usize {
        chematic_chem::hbd_count(&self.inner)
    }

    /// Hydrogen-bond acceptors.
    pub fn hba(&self) -> usize {
        chematic_chem::hba_count(&self.inner)
    }

    /// Rotatable bonds.
    #[wasm_bindgen(js_name = rotatableBonds)]
    pub fn rotatable_bonds(&self) -> usize {
        chematic_chem::rotatable_bond_count(&self.inner)
    }

    /// Whether the SMARTS pattern occurs in the molecule (RDKit
    /// `HasSubstructMatch` semantics). Throws on invalid SMARTS.
    #[wasm_bindgen(js_name = hasSubstructure)]
    pub fn has_substructure(&self, smarts: &str) -> Result<bool, JsValue> {
        let query = parse_query(smarts)?;
        let mut config = match_config();
        config.max_matches = Some(1);
        Ok(!chematic_smarts::find_matches_perceived(&query, &self.inner, &config).is_empty())
    }

    /// Unique matches of a SMARTS pattern: an array of `Uint32Array`s, each
    /// the target atom indices in query-atom order.
    #[wasm_bindgen(js_name = substructureMatches)]
    pub fn substructure_matches(&self, smarts: &str) -> Result<js_sys::Array, JsValue> {
        let query = parse_query(smarts)?;
        let matches = chematic_smarts::find_matches_perceived(&query, &self.inner, &match_config());
        Ok(matches
            .into_iter()
            .map(|m| {
                let mut pairs: Vec<(usize, u32)> = m.iter().map(|(q, t)| (*q, t.0)).collect();
                pairs.sort_unstable();
                let atoms: Vec<u32> = pairs.into_iter().map(|(_, t)| t).collect();
                JsValue::from(js_sys::Uint32Array::from(atoms.as_slice()))
            })
            .collect())
    }

    /// ECFP4 (Morgan radius 2, 2048 bits) packed into 256 bytes.
    pub fn ecfp4(&self) -> Vec<u8> {
        let fp = chematic_fp::ecfp4(&self.inner);
        pack_bits(2048, |bit| fp.get(bit))
    }

    /// MACCS keys packed into 21 bytes; bit i is key i + 1 (166 keys).
    pub fn maccs(&self) -> Vec<u8> {
        let fp = chematic_fp::maccs(&self.inner);
        pack_bits(168, |bit| bit < 166 && fp.get(bit))
    }

    /// 2D depiction as an SVG string.
    #[wasm_bindgen(js_name = toSvg)]
    pub fn to_svg(&self) -> String {
        chematic_mol::stereo_depiction::with_stereo_depiction(
            &self.inner,
            chematic_depict::render_svg,
        )
    }
}

/// Tanimoto similarity of two packed bit vectors of equal length.
#[wasm_bindgen]
pub fn tanimoto(a: &[u8], b: &[u8]) -> Result<f64, JsValue> {
    if a.len() != b.len() {
        return Err(err("fingerprints differ in length"));
    }
    let (mut both, mut any) = (0u32, 0u32);
    for (x, y) in a.iter().zip(b) {
        both += (x & y).count_ones();
        any += (x | y).count_ones();
    }
    Ok(if any == 0 {
        0.0
    } else {
        f64::from(both) / f64::from(any)
    })
}

/// SMARTS patterns compiled once and matched against many molecules.
#[wasm_bindgen]
pub struct SmartsSet {
    inner: chematic_smarts::SmartsSet,
}

#[wasm_bindgen]
impl SmartsSet {
    /// Compile the patterns. Throws, naming the first invalid pattern.
    #[wasm_bindgen(constructor)]
    pub fn new(patterns: Vec<String>) -> Result<SmartsSet, JsValue> {
        let mut queries = Vec::with_capacity(patterns.len());
        for (i, p) in patterns.iter().enumerate() {
            queries.push(parse_query(p).map_err(|e| {
                err(format_args!(
                    "pattern {i}: {}",
                    e.as_string().unwrap_or_default()
                ))
            })?);
        }
        Ok(SmartsSet {
            inner: chematic_smarts::SmartsSet::new(queries),
        })
    }

    /// Indices of the patterns that occur in `mol`.
    pub fn matches(&self, mol: &Mol) -> Vec<u32> {
        chematic_smarts::with_perceived_target(&mol.inner, |t| self.inner.matching_indices(t))
            .into_iter()
            .map(|i| i as u32)
            .collect()
    }
}

fn pack_bits(nbits: usize, get: impl Fn(usize) -> bool) -> Vec<u8> {
    let mut out = vec![0u8; nbits.div_ceil(8)];
    for bit in 0..nbits {
        if get(bit) {
            out[bit / 8] |= 1 << (bit % 8);
        }
    }
    out
}
