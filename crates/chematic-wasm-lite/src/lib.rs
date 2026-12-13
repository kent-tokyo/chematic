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

fn checked_exists(
    query: &chematic_smarts::QueryMolecule,
    mol: &Molecule,
    budget: u32,
) -> chematic_smarts::MatchOutcome {
    let mut config = match_config();
    config.max_visit_budget = Some(u64::from(budget));
    chematic_smarts::with_perceived_target(mol, |target| {
        let rings = chematic_perception::find_sssr(target);
        chematic_smarts::has_match_bounded(query, target, &rings, &config)
    })
}

fn checked_matches(
    query: &chematic_smarts::QueryMolecule,
    mol: &Molecule,
    budget: u32,
) -> (Vec<Vec<u32>>, bool) {
    let mut config = match_config();
    config.max_visit_budget = Some(u64::from(budget));
    chematic_smarts::with_perceived_target(mol, |target| {
        let rings = chematic_perception::find_sssr(target);
        let (matches, exhausted) = chematic_smarts::find_matches_with_rings_and_config_checked(
            query, target, &rings, &config,
        );
        let ordered = matches
            .into_iter()
            .map(|m| {
                let mut pairs: Vec<(usize, u32)> = m.iter().map(|(q, t)| (*q, t.0)).collect();
                pairs.sort_unstable();
                pairs.into_iter().map(|(_, t)| t).collect()
            })
            .collect();
        (ordered, exhausted)
    })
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

    /// Quantitative estimate of drug-likeness, using the same implementation
    /// as the full package.
    pub fn qed(&self) -> f64 {
        chematic_chem::qed(&self.inner)
    }

    /// Whether this molecule passes the same Lipinski rules as the full build.
    #[wasm_bindgen(js_name = lipinskiPasses)]
    pub fn lipinski_passes(&self) -> bool {
        chematic_chem::lipinski_passes(&self.inner)
    }

    /// Monoisotopic mass, in daltons.
    #[wasm_bindgen(js_name = exactMass)]
    pub fn exact_mass(&self) -> f64 {
        chematic_chem::exact_mass(&self.inner)
    }

    /// Number of non-hydrogen atoms.
    #[wasm_bindgen(js_name = heavyAtomCount)]
    pub fn heavy_atom_count(&self) -> usize {
        chematic_chem::heavy_atom_count(&self.inner)
    }

    /// Number of rings in the SSSR.
    #[wasm_bindgen(js_name = ringCount)]
    pub fn ring_count(&self) -> usize {
        chematic_chem::ring_count(&self.inner)
    }

    /// Number of aromatic rings in the SSSR.
    #[wasm_bindgen(js_name = aromaticRingCount)]
    pub fn aromatic_ring_count(&self) -> usize {
        chematic_chem::aromatic_ring_count(&self.inner)
    }

    /// Number of heavy atoms other than carbon.
    #[wasm_bindgen(js_name = numHeteroatoms)]
    pub fn num_heteroatoms(&self) -> usize {
        chematic_chem::num_heteroatoms(&self.inner)
    }

    /// Fraction of carbon atoms that are sp3 hybridized.
    pub fn fsp3(&self) -> f64 {
        chematic_chem::fsp3(&self.inner)
    }

    /// Sum of atom formal charges.
    #[wasm_bindgen(js_name = formalChargeSum)]
    pub fn formal_charge_sum(&self) -> i32 {
        chematic_chem::formal_charge_sum(&self.inner)
    }

    /// Wildman-Crippen molar refractivity.
    #[wasm_bindgen(js_name = molarRefractivity)]
    pub fn molar_refractivity(&self) -> f64 {
        chematic_chem::molar_refractivity(&self.inner)
    }

    /// Whether the molecule passes Veber's criteria.
    #[wasm_bindgen(js_name = veberPasses)]
    pub fn veber_passes(&self) -> bool {
        chematic_chem::veber_passes(&self.inner)
    }

    /// Whether the molecule passes Egan's criteria.
    #[wasm_bindgen(js_name = eganPasses)]
    pub fn egan_passes(&self) -> bool {
        chematic_chem::egan_passes(&self.inner)
    }

    /// Whether the molecule passes Ghose's criteria.
    #[wasm_bindgen(js_name = ghosePasses)]
    pub fn ghose_passes(&self) -> bool {
        chematic_chem::ghose_passes(&self.inner)
    }

    /// Whether the molecule passes the REOS filter.
    #[wasm_bindgen(js_name = reosPasses)]
    pub fn reos_passes(&self) -> bool {
        chematic_chem::reos_passes(&self.inner)
    }

    /// Search-page descriptor subset as JSON, with the same four-decimal
    /// rounding as the full package. PAINS is intentionally not computed.
    #[wasm_bindgen(js_name = searchDescriptorsJson)]
    pub fn search_descriptors_json(&self) -> String {
        format!(
            "{{\"mw\":{:.4},\"logP\":{:.4},\"tpsa\":{:.4},\"hbd\":{},\"hba\":{},\"rotatableBonds\":{},\"qed\":{:.4},\"lipinskiPasses\":{}}}",
            self.molecular_weight(),
            self.log_p(),
            self.tpsa(),
            self.hbd(),
            self.hba(),
            self.rotatable_bonds(),
            self.qed(),
            self.lipinski_passes()
        )
    }

    /// Whether the SMARTS pattern occurs in the molecule (RDKit
    /// `HasSubstructMatch` semantics). Throws on invalid SMARTS.
    #[wasm_bindgen(js_name = hasSubstructure)]
    pub fn has_substructure(&self, smarts: &str) -> Result<bool, JsValue> {
        self.has_substructure_with_budget(smarts, MAX_SMARTS_VISITS as u32)
    }

    /// Like `hasSubstructure`, with a caller-specified visit budget (at most
    /// one million). Throws when the search cannot decide within that budget.
    #[wasm_bindgen(js_name = hasSubstructureWithBudget)]
    pub fn has_substructure_with_budget(&self, smarts: &str, budget: u32) -> Result<bool, JsValue> {
        if u64::from(budget) > MAX_SMARTS_VISITS {
            return Err(err("SMARTS visit budget exceeds the maximum"));
        }
        let query = parse_query(smarts)?;
        match checked_exists(&query, &self.inner, budget) {
            chematic_smarts::MatchOutcome::Found => Ok(true),
            chematic_smarts::MatchOutcome::NotFound => Ok(false),
            chematic_smarts::MatchOutcome::BudgetExhausted => {
                Err(err("SMARTS visit budget exhausted"))
            }
        }
    }

    /// Up to 10,000 unique matches of a SMARTS pattern: an array of
    /// `Uint32Array`s containing target atom indices in query-atom order.
    /// Throws if the visit budget is exhausted before this cap is reached.
    #[wasm_bindgen(js_name = substructureMatches)]
    pub fn substructure_matches(&self, smarts: &str) -> Result<js_sys::Array, JsValue> {
        self.substructure_matches_with_budget(smarts, MAX_SMARTS_VISITS as u32)
    }

    /// Like `substructureMatches`, with a caller-specified visit budget.
    /// Throws instead of returning partial results if that budget is exhausted.
    /// As in `substructureMatches`, results are capped at 10,000 matches.
    #[wasm_bindgen(js_name = substructureMatchesWithBudget)]
    pub fn substructure_matches_with_budget(
        &self,
        smarts: &str,
        budget: u32,
    ) -> Result<js_sys::Array, JsValue> {
        if u64::from(budget) > MAX_SMARTS_VISITS {
            return Err(err("SMARTS visit budget exceeds the maximum"));
        }
        let query = parse_query(smarts)?;
        let (matches, exhausted) = checked_matches(&query, &self.inner, budget);
        if exhausted {
            return Err(err("SMARTS visit budget exhausted"));
        }
        Ok(matches
            .into_iter()
            .map(|atoms| JsValue::from(js_sys::Uint32Array::from(atoms.as_slice())))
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
    let (mut both, mut any) = (0u64, 0u64);
    for (x, y) in a.iter().zip(b) {
        both += u64::from((x & y).count_ones());
        any += u64::from((x | y).count_ones());
    }
    Ok(if any == 0 {
        0.0
    } else {
        both as f64 / any as f64
    })
}

/// ECFP4 Tanimoto similarity for two SMILES strings, matching the full build.
#[wasm_bindgen(js_name = tanimotoSmiles)]
pub fn tanimoto_smiles(first: &str, second: &str) -> Result<f64, JsValue> {
    let a = parse_smiles(first)?;
    let b = parse_smiles(second)?;
    Ok(chematic_fp::tanimoto_ecfp4(&a.inner, &b.inner))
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

    /// Match each pattern with the supplied per-pattern visit budget. Throws
    /// with the pattern index if a search is inconclusive, returning no partial
    /// result list. `matches` retains its existing unbounded behavior.
    #[wasm_bindgen(js_name = matchesWithBudget)]
    pub fn matches_with_budget(&self, mol: &Mol, budget: u32) -> Result<Vec<u32>, JsValue> {
        if u64::from(budget) > MAX_SMARTS_VISITS {
            return Err(err("SMARTS visit budget exceeds the maximum"));
        }
        let mut config = match_config();
        config.max_visit_budget = Some(u64::from(budget));
        chematic_smarts::with_perceived_target(&mol.inner, |target| {
            let rings = chematic_perception::find_sssr(target);
            let mut found = Vec::new();
            for i in 0..self.inner.len() {
                let query = self.inner.query(i).expect("index within set");
                match chematic_smarts::has_match_bounded(query, target, &rings, &config) {
                    chematic_smarts::MatchOutcome::Found => found.push(i as u32),
                    chematic_smarts::MatchOutcome::NotFound => {}
                    chematic_smarts::MatchOutcome::BudgetExhausted => {
                        return Err(err(format_args!(
                            "SMARTS visit budget exhausted for pattern {i}"
                        )));
                    }
                }
            }
            Ok(found)
        })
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
