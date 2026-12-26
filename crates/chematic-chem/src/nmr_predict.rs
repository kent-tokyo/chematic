//! 1H and 13C chemical-shift estimates from a structure.
//!
//! The model is additive: a shift is a constant plus one term for every
//! feature of the atom's surroundings, up to four bonds away. The terms were
//! fitted to the experimental NMRexp records (CC BY 4.0,
//! <https://zenodo.org/records/17296666>); see
//! `scripts/generators/train_nmr_shift_model.py`.
//!
//! Stereochemistry, conformation and solvent are not modelled, so the two
//! hydrogens of a CH2 group get one value. An atom whose surroundings were not
//! seen often enough in training is reported as unsupported, not estimated.

use std::sync::OnceLock;

use chematic_core::{AtomIdx, BondOrder, Molecule};
use chematic_perception::{apply_aromaticity, find_sssr};
use chematic_smiles::topological_equivalence_classes;

use crate::descriptors::hybridization_per_atom;

/// Name and version of the fitted model, carried in every report.
pub const NMR_SHIFT_METHOD: &str = "chematic-additive-nmrexp-2";

/// Largest molecule [`predict_nmr_shifts`] accepts.
pub const NMR_SHIFT_MAX_ATOMS: usize = 500;

/// The nucleus whose shifts are estimated.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NmrNucleus {
    Carbon13,
    Hydrogen1,
}

impl NmrNucleus {
    /// `"13C"` or `"1H"`.
    pub fn label(self) -> &'static str {
        match self {
            Self::Carbon13 => "13C",
            Self::Hydrogen1 => "1H",
        }
    }
}

/// The estimate for one set of symmetry-equivalent atoms.
#[derive(Debug, Clone, PartialEq)]
pub struct ShiftPrediction {
    /// The carbons sharing this value (for 1H, the carbons that carry the
    /// hydrogens).
    pub atoms: Vec<AtomIdx>,
    /// Number of nuclei behind the signal: carbons for 13C, hydrogens for 1H.
    pub nuclei: usize,
    /// Estimated shift in ppm.
    pub shift: f64,
    /// Four in five measured shifts of this kind of atom lay within this many
    /// ppm of the estimate, on molecules not used for fitting.
    pub uncertainty: f64,
}

/// Why an atom has no estimate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShiftRefusal {
    /// Hydrogens on N, O, S and other non-carbon atoms move with solvent and
    /// concentration.
    HeteroatomHydrogen,
    /// The atom is, or is near, an element outside the training data.
    UnsupportedElement,
    /// A radical or carbene carbon is near the atom.
    Radical,
    /// The surroundings were not seen often enough in training.
    UnseenEnvironment,
}

/// An atom left without an estimate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnsupportedShift {
    pub atom: AtomIdx,
    pub reason: ShiftRefusal,
}

impl ShiftRefusal {
    /// Stable lower-case name, used by the bindings.
    pub fn code(self) -> &'static str {
        match self {
            Self::HeteroatomHydrogen => "heteroatom_hydrogen",
            Self::UnsupportedElement => "unsupported_element",
            Self::Radical => "radical",
            Self::UnseenEnvironment => "unseen_environment",
        }
    }
}

/// Result of [`predict_nmr_shifts`].
#[derive(Debug, Clone, PartialEq)]
pub struct NmrShiftReport {
    pub nucleus: NmrNucleus,
    pub method: &'static str,
    pub predictions: Vec<ShiftPrediction>,
    pub unsupported: Vec<UnsupportedShift>,
}

#[cfg(feature = "serde")]
impl NmrShiftReport {
    /// The report as an [`NmrSpectrum`](crate::NmrSpectrum) whose source says
    /// that it is an estimate. Each peak's assignment lists atom indices.
    pub fn to_spectrum(&self) -> crate::NmrSpectrum {
        let peaks = self
            .predictions
            .iter()
            .map(|p| {
                let atoms: Vec<String> = p.atoms.iter().map(|a| a.0.to_string()).collect();
                crate::NmrPeak {
                    shift: p.shift,
                    intensity: p.nuclei as f64,
                    assignment: Some(atoms.join(",")),
                    multiplicity: None,
                    coupling_hz: Vec::new(),
                }
            })
            .collect();
        crate::NmrSpectrum {
            schema_version: crate::nmr::NMR_SCHEMA_VERSION,
            nucleus: self.nucleus.label().into(),
            solvent: None,
            frequency_mhz: None,
            temperature_k: None,
            source: Some(format!("predicted: {}", self.method)),
            peaks,
            normalization: crate::nmr::NmrNormalization::Raw,
            vendor_metadata: serde_json::Value::Null,
        }
    }
}

/// The molecule is larger than [`NMR_SHIFT_MAX_ATOMS`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NmrTooLarge {
    pub atoms: usize,
}

impl std::fmt::Display for NmrTooLarge {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} atoms is more than the {NMR_SHIFT_MAX_ATOMS} that shift prediction accepts",
            self.atoms
        )
    }
}

impl std::error::Error for NmrTooLarge {}

/// What the model knows about one carbon.
#[doc(hidden)]
#[derive(Debug, Clone)]
pub struct CarbonEnvironment {
    pub atom: AtomIdx,
    /// Atoms with the same number are symmetry-equivalent.
    pub class: usize,
    pub hydrogens: u8,
    /// Kind of atom, used to look up the uncertainty.
    pub kind: u64,
    /// Aromatic carbon in an aromatic ring with a heteroatom.
    pub heteroaromatic: bool,
    /// Features without which no estimate is made.
    pub required: Vec<u64>,
    /// Every feature, repeated as often as it occurs.
    pub features: Vec<u64>,
    pub refusal: Option<ShiftRefusal>,
}

/// FNV-1a over a feature tag and its values: stable across builds and
/// platforms, which the stored tables rely on.
fn key(tag: u8, values: &[u32]) -> u64 {
    const PRIME: u64 = 0x0100_0000_01b3;
    /// The multiplications of four bytes of which the last three are zero.
    const FOUR: u64 = PRIME
        .wrapping_mul(PRIME)
        .wrapping_mul(PRIME.wrapping_mul(PRIME));
    let mut hash = (0xcbf2_9ce4_8422_2325u64 ^ u64::from(tag)).wrapping_mul(PRIME);
    for &value in values {
        if value < 256 {
            hash = (hash ^ u64::from(value)).wrapping_mul(FOUR);
            continue;
        }
        for byte in value.to_le_bytes() {
            hash = (hash ^ u64::from(byte)).wrapping_mul(PRIME);
        }
    }
    hash
}

/// Elements with training examples: H B C N O F Si P S Cl Se Br I.
fn supported(element: u8) -> bool {
    matches!(element, 1 | 5..=9 | 14..=17 | 34 | 35 | 53)
}

struct Graph {
    element: Vec<u32>,
    aromatic: Vec<u32>,
    /// Element, aromaticity and hybridization.
    shape: Vec<u32>,
    /// `shape` and formal charge.
    full: Vec<u32>,
    hydrogens: Vec<u8>,
    /// Neighbours other than hydrogen atoms, with the bond code.
    neighbours: Vec<Vec<(usize, u32)>>,
    rings: Vec<[bool; 3]>,
    heteroaromatic: Vec<bool>,
}

impl Graph {
    fn new(mol: &Molecule) -> Self {
        let hybridization = hybridization_per_atom(mol);
        let n = mol.atom_count();
        let mut graph = Self {
            element: Vec::with_capacity(n),
            aromatic: Vec::with_capacity(n),
            shape: Vec::with_capacity(n),
            full: Vec::with_capacity(n),
            hydrogens: Vec::with_capacity(n),
            neighbours: vec![Vec::new(); n],
            rings: vec![[false; 3]; n],
            heteroaromatic: vec![false; n],
        };
        for (idx, atom) in mol.atoms() {
            let i = idx.0 as usize;
            let element = u32::from(atom.element.atomic_number());
            let aromatic = u32::from(atom.aromatic);
            let shape =
                element << 8 | aromatic << 4 | u32::from(*hybridization.get(i).unwrap_or(&0));
            graph.element.push(element);
            graph.aromatic.push(aromatic);
            graph.shape.push(shape);
            graph
                .full
                .push(shape << 8 | u32::from(atom.charge.saturating_add(64) as u8));
            let mut hydrogens = mol.implicit_hydrogen_count(idx);
            for (other, bond) in mol.neighbors(idx) {
                if mol.atom(other).element.atomic_number() == 1 {
                    hydrogens = hydrogens.saturating_add(1);
                    continue;
                }
                let code = match mol.bond(bond).order {
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Aromatic => 4,
                    _ => 1,
                };
                graph.neighbours[i].push((other.0 as usize, code));
            }
            graph.hydrogens.push(hydrogens);
        }
        for ring in find_sssr(mol).rings() {
            if ring.iter().all(|a| mol.atom(*a).aromatic)
                && ring
                    .iter()
                    .any(|a| mol.atom(*a).element.atomic_number() != 6)
            {
                for atom in ring {
                    graph.heteroaromatic[atom.0 as usize] = true;
                }
            }
            if let size @ 3..=5 = ring.len() {
                for atom in ring {
                    graph.rings[atom.0 as usize][size - 3] = true;
                }
            }
        }
        graph
    }

    /// A neutral, non-aromatic carbon with fewer than four bonds, as in a
    /// radical or a carbene.
    fn open_carbon(&self, mol: &Molecule, atom: usize) -> bool {
        let bonds: u32 = self.neighbours[atom].iter().map(|&(_, code)| code).sum();
        self.element[atom] == 6
            && self.aromatic[atom] == 0
            && mol.atom(AtomIdx(atom as u32)).charge == 0
            && bonds + u32::from(self.hydrogens[atom]) < 4
    }

    /// Atoms exactly three and four bonds from `start`, as two
    /// ranges of the returned atoms.
    fn far_shells(&self, start: usize) -> (Vec<usize>, [std::ops::Range<usize>; 2]) {
        let mut seen = Vec::with_capacity(48);
        seen.push(start);
        let mut shells = [0..1, 0..0, 0..0, 0..0, 0..0];
        for depth in 1..shells.len() {
            let first = seen.len();
            for i in shells[depth - 1].clone() {
                for &(other, _) in &self.neighbours[seen[i]] {
                    if !seen.contains(&other) {
                        seen.push(other);
                    }
                }
            }
            shells[depth] = first..seen.len();
        }
        let [_, _, _, third, fourth] = shells;
        (seen, [third, fourth])
    }

    fn environment(&self, mol: &Molecule, atom: usize, class: usize) -> CarbonEnvironment {
        let shape = self.shape[atom];
        let hydrogens = self.hydrogens[atom];
        let degree = self.neighbours[atom].len() as u32;
        let kind = key(0, &[self.full[atom], u32::from(hydrogens), degree]);
        let mut features = Vec::with_capacity(48);
        features.push(kind);
        for (size, &inside) in (0u32..).zip(&self.rings[atom]) {
            features.push(key(1, &[shape, size, u32::from(inside)]));
        }
        let mut required = Vec::with_capacity(1 + self.neighbours[atom].len());
        required.push(kind);
        let mut environment = Vec::with_capacity(2 + self.neighbours[atom].len());
        let mut near = Vec::with_capacity(24);
        near.push(atom);
        for &(second, bond) in &self.neighbours[atom] {
            near.push(second);
            let first = key(
                2,
                &[
                    shape,
                    bond,
                    self.full[second],
                    u32::from(self.hydrogens[second]),
                ],
            );
            features.push(first);
            required.push(first);
            environment.push(bond << 28 | self.full[second]);
            for &(third, next_bond) in &self.neighbours[second] {
                if third != atom {
                    near.push(third);
                    features.push(key(
                        3,
                        &[shape, bond, self.shape[second], next_bond, self.full[third]],
                    ));
                }
            }
        }
        environment.sort_unstable();
        environment.extend([self.full[atom], u32::from(hydrogens)]);
        features.push(key(4, &environment));
        let (atoms, [third, fourth]) = self.far_shells(atom);
        for &other in &atoms[third] {
            let both = self.aromatic[atom] & self.aromatic[other];
            features.push(key(5, &[shape, self.full[other], both]));
        }
        for &other in &atoms[fourth] {
            features.push(key(
                6,
                &[
                    self.aromatic[atom],
                    self.element[other],
                    self.aromatic[other],
                ],
            ));
        }
        let refusal = if near.iter().any(|&a| !supported(self.element[a] as u8)) {
            Some(ShiftRefusal::UnsupportedElement)
        } else if near.iter().any(|&a| self.open_carbon(mol, a)) {
            Some(ShiftRefusal::Radical)
        } else {
            None
        };
        CarbonEnvironment {
            atom: AtomIdx(atom as u32),
            class,
            hydrogens,
            kind,
            heteroaromatic: self.heteroaromatic[atom] && self.element[atom] == 6,
            required,
            features,
            refusal,
        }
    }
}

/// Every carbon of `mol` with the features the model reads.
#[doc(hidden)]
pub fn carbon_environments(mol: &Molecule) -> Vec<CarbonEnvironment> {
    let mol = apply_aromaticity(mol);
    let graph = Graph::new(&mol);
    let classes = topological_equivalence_classes(&mol);
    (0..mol.atom_count())
        .filter(|&atom| graph.element[atom] == 6)
        .map(|atom| graph.environment(&mol, atom, classes[atom]))
        .collect()
}

/// Fitted terms of one nucleus, sorted by key.
struct Table {
    intercept: f32,
    terms: Vec<(u64, f32)>,
    default_uncertainty: f32,
    uncertainty: Vec<(u64, f32)>,
    heteroaromatic_widening: f64,
}

impl Table {
    /// Little-endian: intercept, term count, terms, default uncertainty,
    /// uncertainty count, uncertainties.
    fn read(bytes: &[u8]) -> Self {
        let mut at = 0;
        let mut take = |len: usize| {
            let part = bytes.get(at..at + len).unwrap_or_default();
            at += len;
            let mut word = [0u8; 8];
            word[..part.len()].copy_from_slice(part);
            u64::from_le_bytes(word)
        };
        let float = |word: u64| f32::from_bits(word as u32);
        let intercept = float(take(4));
        let count = take(4) as usize;
        let terms = (0..count).map(|_| (take(8), float(take(4)))).collect();
        let default_uncertainty = float(take(4));
        let count = take(4) as usize;
        let uncertainty = (0..count).map(|_| (take(8), float(take(4)))).collect();
        Self {
            intercept,
            terms,
            default_uncertainty,
            uncertainty,
            heteroaromatic_widening: 1.0,
        }
    }

    fn get(list: &[(u64, f32)], key: u64) -> Option<f32> {
        let at = list.binary_search_by_key(&key, |entry| entry.0).ok()?;
        Some(list[at].1)
    }

    /// `(shift, uncertainty)`, or `None` for unseen surroundings.
    fn estimate(&self, environment: &CarbonEnvironment) -> Option<(f64, f64)> {
        let seen = |key: &u64| Self::get(&self.terms, *key).is_some();
        if !environment.required.iter().all(seen) {
            return None;
        }
        let shift = environment
            .features
            .iter()
            .filter_map(|&key| Self::get(&self.terms, key))
            .map(f64::from)
            .sum::<f64>()
            + f64::from(self.intercept);
        let uncertainty =
            Self::get(&self.uncertainty, environment.kind).unwrap_or(self.default_uncertainty);
        let widening = if environment.heteroaromatic {
            self.heteroaromatic_widening
        } else {
            1.0
        };
        Some((shift, f64::from(uncertainty) * widening))
    }
}

/// Factors on the stated uncertainty of heteroaromatic carbons (and the
/// hydrogens on them), whose errors the per-kind widths understate: the 80th
/// percentile of error / width on the tuning half of nmrshiftdb2
/// (`scripts/validation/nmr_shift_overlap.py` reports the other half).
const HETEROAROMATIC_WIDENING_C13: f64 = 1.48;
const HETEROAROMATIC_WIDENING_H1: f64 = 2.0;

fn table(nucleus: NmrNucleus) -> &'static Table {
    static CARBON: OnceLock<Table> = OnceLock::new();
    static HYDROGEN: OnceLock<Table> = OnceLock::new();
    match nucleus {
        NmrNucleus::Carbon13 => CARBON.get_or_init(|| Table {
            heteroaromatic_widening: HETEROAROMATIC_WIDENING_C13,
            ..Table::read(include_bytes!("nmr_data/c13.bin"))
        }),
        NmrNucleus::Hydrogen1 => HYDROGEN.get_or_init(|| Table {
            heteroaromatic_widening: HETEROAROMATIC_WIDENING_H1,
            ..Table::read(include_bytes!("nmr_data/h1.bin"))
        }),
    }
}

/// Estimate the 13C shifts, or the shifts of the hydrogens on carbon, of
/// `mol`.
///
/// ```
/// use chematic_chem::{NmrNucleus, predict_nmr_shifts};
///
/// let ethanol = chematic_smiles::parse("CCO").unwrap();
/// let report = predict_nmr_shifts(&ethanol, NmrNucleus::Carbon13).unwrap();
/// assert_eq!(report.predictions.len(), 2);
/// ```
pub fn predict_nmr_shifts(
    mol: &Molecule,
    nucleus: NmrNucleus,
) -> Result<NmrShiftReport, NmrTooLarge> {
    let atoms = mol.atom_count();
    if atoms > NMR_SHIFT_MAX_ATOMS {
        return Err(NmrTooLarge { atoms });
    }
    let table = table(nucleus);
    let hydrogen = nucleus == NmrNucleus::Hydrogen1;
    let mut predictions: Vec<(usize, ShiftPrediction)> = Vec::new();
    let mut unsupported = Vec::new();
    for environment in carbon_environments(mol) {
        let hydrogens = usize::from(environment.hydrogens);
        if hydrogen && hydrogens == 0 {
            continue;
        }
        let nuclei = if hydrogen { hydrogens } else { 1 };
        let atom = environment.atom;
        if let Some(reason) = environment.refusal {
            unsupported.push(UnsupportedShift { atom, reason });
            continue;
        }
        let Some((shift, uncertainty)) = table.estimate(&environment) else {
            let reason = ShiftRefusal::UnseenEnvironment;
            unsupported.push(UnsupportedShift { atom, reason });
            continue;
        };
        match predictions.iter_mut().find(|p| p.0 == environment.class) {
            Some((_, prediction)) => {
                prediction.atoms.push(atom);
                prediction.nuclei += nuclei;
            }
            None => predictions.push((
                environment.class,
                ShiftPrediction {
                    atoms: vec![atom],
                    nuclei,
                    shift,
                    uncertainty,
                },
            )),
        }
    }
    if hydrogen {
        for (atom, data) in mol.atoms() {
            let element = data.element.atomic_number();
            let carries_hydrogen = mol.implicit_hydrogen_count(atom) > 0
                || mol
                    .neighbors(atom)
                    .any(|(other, _)| mol.atom(other).element.atomic_number() == 1);
            if element != 6 && element != 1 && carries_hydrogen {
                unsupported.push(UnsupportedShift {
                    atom,
                    reason: ShiftRefusal::HeteroatomHydrogen,
                });
            }
        }
    }
    Ok(NmrShiftReport {
        nucleus,
        method: NMR_SHIFT_METHOD,
        predictions: predictions.into_iter().map(|p| p.1).collect(),
        unsupported,
    })
}

#[cfg(test)]
mod key_tests {
    use super::key;

    #[test]
    fn equals_byte_wise_fnv1a() {
        let values = [0, 1, 255, 256, 257, 0x0100_0000, 0x00ff_00ff, u32::MAX];
        for tag in [0, 6] {
            for start in 0..values.len() {
                let bytes = values[start..].iter().flat_map(|v| v.to_le_bytes());
                let mut expected = 0xcbf2_9ce4_8422_2325u64;
                for byte in std::iter::once(tag).chain(bytes) {
                    expected = (expected ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
                }
                assert_eq!(key(tag, &values[start..]), expected);
            }
        }
    }
}
