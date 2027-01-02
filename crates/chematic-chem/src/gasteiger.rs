//! Gasteiger-Marsili PEOE partial charges.
//!
//! Implements the Partial Equalization of Orbital Electronegativities (PEOE)
//! method: Gasteiger & Marsili, Tetrahedron 1980, 36, 3219–3228.
//!
//! A port of RDKit's `computeGasteigerCharges` (`GasteigerCharges.cpp`,
//! default 12 iterations), operation for operation, so the charges are
//! bit-identical to RDKit's `_GasteigerCharge`: hydrogens stay implicit and
//! each heavy atom carries one pooled hydrogen charge; parameters are looked
//! up by element and RDKit hybridization (`GasteigerParams.cpp`); formal
//! charges are first split over same-element atoms of a conjugated system.

use chematic_core::{AtomIdx, BondIdx, Molecule, implicit_hcount};

/// (a, b, c) electronegativity polynomial: χ(q) = a + b·q + c·q²
type AbC = (f64, f64, f64);

/// RDKit `IONXH`.
const IONXH: f64 = 20.02;
/// RDKit `DAMP` and `DAMP_SCALE`.
const DAMP: f64 = 0.5;
const DAMP_SCALE: f64 = 0.5;
const N_ITER: usize = 12;

/// RDKit's parameter mode for an atom (`computeGasteigerCharges`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Sp3,
    Sp2,
    Sp,
    Star,
    So,
    So2,
    Unknown,
}

/// `GasteigerParams::getParams(elem, mode)`; `None` for a pair the table
/// lacks (RDKit then uses `X *` = (0, 0, 0), or throws when asked to).
fn params(z: u8, mode: Mode) -> Option<AbC> {
    use Mode::*;
    Some(match (z, mode) {
        (1, Star) => (7.17, 6.24, -0.56),
        (6, Sp3) => (7.98, 9.18, 1.88),
        (6, Sp2) => (8.79, 9.32, 1.51),
        (6, Sp) => (10.39, 9.45, 0.73),
        (7, Sp3) => (11.54, 10.82, 1.36),
        (7, Sp2) => (12.87, 11.15, 0.85),
        (7, Sp) => (15.68, 11.7, -0.27),
        (8, Sp3) => (14.18, 12.92, 1.39),
        (8, Sp2) => (17.07, 13.79, 0.47),
        (9, Sp3) => (14.66, 13.85, 2.31),
        (17, Sp3) => (11.00, 9.69, 1.35),
        (35, Sp3) => (10.08, 8.47, 1.16),
        (53, Sp3) => (9.9, 7.96, 0.96),
        (16, Sp3) | (16, So) => (10.14, 9.13, 1.38),
        (16, So2) => (12.00, 10.81, 1.20),
        (16, Sp2) => (10.88, 9.49, 1.33),
        (15, Sp3) => (8.90, 8.24, 0.96),
        (15, Sp2) => (9.665, 8.530, 0.735),
        (14, Sp3) => (7.300, 6.567, 0.657),
        (14, Sp2) => (7.905, 6.748, 0.443),
        (14, Sp) => (9.065, 7.027, -0.002),
        (5, Sp3) => (5.980, 6.820, 1.605),
        (5, Sp2) => (6.420, 6.807, 1.322),
        (4, Sp3) => (3.845, 6.755, 3.165),
        (4, Sp2) => (4.005, 6.725, 3.035),
        (12, Sp2) => (3.565, 5.572, 2.197),
        (12, Sp3) => (3.300, 5.587, 2.447),
        (12, Sp) => (4.040, 5.472, 1.823),
        (13, Sp3) => (5.375, 4.953, 0.867),
        (13, Sp2) => (5.795, 5.020, 0.695),
        _ => return None,
    })
}

fn atomic_number(mol: &Molecule, idx: AtomIdx) -> u8 {
    let a = mol.atom(idx);
    if a.wildcard {
        0
    } else {
        a.element.atomic_number()
    }
}

/// Compute Gasteiger-Marsili PEOE partial charges, bit-identical to RDKit's
/// `ComputeGasteigerCharges` (`_GasteigerCharge`; 12 iterations).
///
/// Returns a `Vec<f64>` indexed by atom order (same as `mol.atoms()`).
/// Atoms without parameters use RDKit's all-zero fallback, which can make
/// charges non-finite exactly as in RDKit.
pub fn gasteiger_charges(mol: &Molecule) -> Vec<f64> {
    gasteiger_charges_with(mol, &GasteigerOptions::default())
        .map(|r| r.charges)
        .unwrap_or_default()
}

/// [`gasteiger_charges`] with RDKit's `throwOnParamFailure=true`: `None`
/// when an atom has no parameters for its element and hybridization.
/// Non-finite results must still be checked by the caller.
pub fn gasteiger_charges_strict(mol: &Molecule) -> Option<Vec<f64>> {
    let options = GasteigerOptions {
        strict: true,
        ..GasteigerOptions::default()
    };
    gasteiger_charges_with(mol, &options)
        .ok()
        .map(|r| r.charges)
}

/// Inputs of [`gasteiger_charges_with`]. The default reproduces
/// [`gasteiger_charges`].
#[derive(Debug, Clone, PartialEq)]
pub struct GasteigerOptions {
    /// Charge-equalization iterations (at most [`MAX_GASTEIGER_ITERATIONS`]).
    pub iterations: usize,
    /// `(a, b, c)` of χ(q) = a + b·q + c·q² for each atom, in atom order.
    /// `None` takes the standard parameters for that atom; an empty list
    /// takes them for every atom.
    pub parameters: Vec<Option<(f64, f64, f64)>>,
    /// Starting charge of each atom, in atom order. `None` starts from the
    /// formal charges, shared over conjugated atoms as RDKit does.
    pub initial_charges: Option<Vec<f64>>,
    /// Fail on an atom that has no parameters instead of using zeros.
    pub strict: bool,
}

impl Default for GasteigerOptions {
    fn default() -> Self {
        Self {
            iterations: N_ITER,
            parameters: Vec::new(),
            initial_charges: None,
            strict: false,
        }
    }
}

/// Largest accepted [`GasteigerOptions::iterations`].
pub const MAX_GASTEIGER_ITERATIONS: usize = 10_000;

/// Charges and diagnostics of one molecule.
#[derive(Debug, Clone, PartialEq)]
pub struct GasteigerResult {
    /// Partial charge of each atom, in atom order.
    pub charges: Vec<f64>,
    /// Pooled charge of the implicit hydrogens of each atom.
    pub hydrogen_charges: Vec<f64>,
    /// Atoms without parameters, which used zeros.
    pub unparameterized_atoms: Vec<AtomIdx>,
    /// Atoms whose charge or hydrogen charge is not finite.
    pub non_finite_atoms: Vec<AtomIdx>,
}

/// The four extreme partial charges, as RDKit's `MaxPartialCharge`,
/// `MinPartialCharge`, `MaxAbsPartialCharge` and `MinAbsPartialCharge`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChargeExtrema {
    pub max: f64,
    pub min: f64,
    /// The larger of `|max|` and `|min|`.
    pub max_abs: f64,
    /// The smaller of `|max|` and `|min|`.
    pub min_abs: f64,
}

impl GasteigerResult {
    /// `None` for an empty molecule or when a charge is not finite.
    pub fn extrema(&self) -> Option<ChargeExtrema> {
        if self.charges.is_empty() || self.charges.iter().any(|q| !q.is_finite()) {
            return None;
        }
        let max = self.charges.iter().copied().fold(f64::MIN, f64::max);
        let min = self.charges.iter().copied().fold(f64::MAX, f64::min);
        Some(ChargeExtrema {
            max,
            min,
            max_abs: max.abs().max(min.abs()),
            min_abs: max.abs().min(min.abs()),
        })
    }
}

/// An input that [`gasteiger_charges_with`] cannot use.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum GasteigerError {
    InvalidIterations {
        value: usize,
    },
    /// A per-atom list does not have one entry per atom.
    Length {
        field: &'static str,
        expected: usize,
        found: usize,
    },
    /// A supplied parameter or initial charge is NaN or infinite.
    NotFinite {
        field: &'static str,
        atom: AtomIdx,
    },
    /// `strict` was set and an atom has no parameters.
    MissingParameters {
        atom: AtomIdx,
    },
}

impl std::fmt::Display for GasteigerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidIterations { value } => write!(f, "invalid iterations: {value}"),
            Self::Length {
                field,
                expected,
                found,
            } => write!(f, "{field} needs {expected} entries, found {found}"),
            Self::NotFinite { field, atom } => {
                write!(f, "{field} of atom {} is not finite", atom.0)
            }
            Self::MissingParameters { atom } => {
                write!(f, "atom {} has no Gasteiger parameters", atom.0)
            }
        }
    }
}

impl std::error::Error for GasteigerError {}

fn check_options(n: usize, options: &GasteigerOptions) -> Result<(), GasteigerError> {
    if options.iterations > MAX_GASTEIGER_ITERATIONS {
        return Err(GasteigerError::InvalidIterations {
            value: options.iterations,
        });
    }
    let length = |field, found| {
        Err(GasteigerError::Length {
            field,
            expected: n,
            found,
        })
    };
    let not_finite = |field, i| {
        Err(GasteigerError::NotFinite {
            field,
            atom: AtomIdx(i as u32),
        })
    };
    let parameters = &options.parameters;
    if !parameters.is_empty() && parameters.len() != n {
        return length("parameters", parameters.len());
    }
    if let Some(i) = parameters
        .iter()
        .position(|p| p.is_some_and(|(a, b, c)| !(a.is_finite() && b.is_finite() && c.is_finite())))
    {
        return not_finite("parameters", i);
    }
    if let Some(initial) = &options.initial_charges {
        if initial.len() != n {
            return length("initial_charges", initial.len());
        }
        if let Some(i) = initial.iter().position(|q| !q.is_finite()) {
            return not_finite("initial_charges", i);
        }
    }
    Ok(())
}

/// [`gasteiger_charges`] with chosen parameters, starting charges and
/// iteration count, and a report of what could not be parameterized.
pub fn gasteiger_charges_with(
    mol: &Molecule,
    options: &GasteigerOptions,
) -> Result<GasteigerResult, GasteigerError> {
    let n = mol.atom_count();
    check_options(n, options)?;
    if n == 0 {
        return Ok(GasteigerResult {
            charges: Vec::new(),
            hydrogen_charges: Vec::new(),
            unparameterized_atoms: Vec::new(),
            non_finite_atoms: Vec::new(),
        });
    }
    let view = crate::descriptors::descriptor_aromaticity(mol);
    let view: &Molecule = &view;

    let atom_bonds = Adjacency::new(mol, view);
    let z: Vec<u8> = (0..n)
        .map(|i| atomic_number(view, AtomIdx(i as u32)))
        .collect();

    let charges_in = options.initial_charges.clone();
    let mut charges = charges_in.unwrap_or_else(|| {
        let mut split = vec![0.0f64; n];
        split_charge_conjugated(view, &atom_bonds, &z, &mut split);
        split
    });

    let AtomParameters {
        atm_ps,
        ion_x,
        unparameterized_atoms,
    } = atom_parameters(mol, view, &atom_bonds, &z, options)?;
    let n_hs: Vec<u32> = (0..n)
        .map(|i| u32::from(implicit_hcount(view, AtomIdx(i as u32))))
        .collect();
    let h_chrg = equalize(
        &atom_bonds,
        &atm_ps,
        &ion_x,
        &n_hs,
        options.iterations,
        &mut charges,
    );
    let non_finite_atoms = (0..n)
        .filter(|&i| !(charges[i].is_finite() && h_chrg[i].is_finite()))
        .map(|i| AtomIdx(i as u32))
        .collect();
    Ok(GasteigerResult {
        charges,
        hydrogen_charges: h_chrg,
        unparameterized_atoms,
        non_finite_atoms,
    })
}

/// Each atom's bonds in RDKit's adjacency order (bond creation order), in one
/// flat list.
struct Adjacency {
    start: Vec<usize>,
    items: Vec<(usize, BondIdx)>,
}

impl Adjacency {
    fn new(mol: &Molecule, view: &Molecule) -> Self {
        let n = mol.atom_count();
        let mut start = vec![0usize; n + 1];
        for (_, bond) in view.bonds() {
            start[bond.atom1.0 as usize] += 1;
            start[bond.atom2.0 as usize] += 1;
        }
        // Running totals: `start[i]` is where atom `i`'s bonds end.
        for i in 1..=n {
            start[i] += start[i - 1];
        }
        let mut items = vec![(0, BondIdx(0)); start[n]];
        // Filled from the back, which leaves `start[i]` at the first bond.
        let order: Vec<BondIdx> = mol.rdkit_bond_order().into_iter().collect();
        for &b in order.iter().rev() {
            let bond = view.bond(b);
            let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
            start[j] -= 1;
            items[start[j]] = (i, b);
            start[i] -= 1;
            items[start[i]] = (j, b);
        }
        Self { start, items }
    }
}

impl std::ops::Index<usize> for Adjacency {
    type Output = [(usize, BondIdx)];

    fn index(&self, atom: usize) -> &Self::Output {
        &self.items[self.start[atom]..self.start[atom + 1]]
    }
}

struct AtomParameters {
    atm_ps: Vec<AbC>,
    ion_x: Vec<f64>,
    unparameterized_atoms: Vec<AtomIdx>,
}

/// χ(q) parameters of every atom: supplied ones, else RDKit's table.
fn atom_parameters(
    mol: &Molecule,
    view: &Molecule,
    atom_bonds: &Adjacency,
    z: &[u8],
    options: &GasteigerOptions,
) -> Result<AtomParameters, GasteigerError> {
    let n = mol.atom_count();
    let mut unparameterized_atoms = Vec::new();
    let mut atm_ps: Vec<AbC> = Vec::with_capacity(n);
    let mut ion_x = vec![0.0f64; n];
    for i in 0..n {
        let idx = AtomIdx(i as u32);
        // The aromatic descriptor view rewrites an aromatic ring's triple
        // bond to aromatic. For a directly supplied molecule retain the
        // original triple bond when selecting the endpoint's parameters.
        let lost_triple = mol.neighbors(idx).any(|(_, bond)| {
            mol.bond(bond).order == chematic_core::BondOrder::Triple
                && view.bond(bond).order == chematic_core::BondOrder::Aromatic
        });
        let hybrid = if lost_triple {
            rdkit_gasteiger_hybridization(mol, idx)
        } else {
            rdkit_gasteiger_hybridization(view, idx)
        };
        let mode = match hybrid {
            Some(3) => Mode::Sp3,
            Some(2) => Mode::Sp2,
            Some(1) => Mode::Sp,
            _ if z[i] == 1 => Mode::Star,
            _ if z[i] == 16 => {
                let no = atom_bonds[i].iter().filter(|(nb, _)| z[*nb] == 8).count();
                match no {
                    2 => Mode::So2,
                    1 => Mode::So,
                    _ => Mode::Sp3,
                }
            }
            _ => Mode::Unknown,
        };
        let supplied = options.parameters.get(i).copied().flatten();
        let p = match supplied.or_else(|| params(z[i], mode)) {
            Some(p) => p,
            None if options.strict => {
                return Err(GasteigerError::MissingParameters { atom: idx });
            }
            None => {
                unparameterized_atoms.push(idx);
                (0.0, 0.0, 0.0)
            }
        };
        atm_ps.push(p);
        ion_x[i] = if z[i] == 1 { IONXH } else { p.0 + p.1 + p.2 };
    }
    Ok(AtomParameters {
        atm_ps,
        ion_x,
        unparameterized_atoms,
    })
}

/// The PEOE iterations. Updates `charges` and returns each atom's pooled
/// hydrogen charge.
fn equalize(
    atom_bonds: &Adjacency,
    atm_ps: &[AbC],
    ion_x: &[f64],
    n_hs: &[u32],
    iterations: usize,
    charges: &mut [f64],
) -> Vec<f64> {
    let n = charges.len();
    let h_params = params(1, Mode::Star).expect("hydrogen has parameters");

    let mut h_chrg = vec![0.0f64; n];
    let mut energ = vec![0.0f64; n];
    let mut damp = DAMP;
    for _ in 0..iterations {
        for aix in 0..n {
            let p = atm_ps[aix];
            energ[aix] = p.0 + charges[aix] * (p.1 + p.2 * charges[aix]);
        }
        for aix in 0..n {
            let mut dq = 0.0f64;
            for &(nb, _) in &atom_bonds[aix] {
                let dx = energ[nb] - energ[aix];
                let sgn = if dx < 0.0 { 0.0 } else { 1.0 };
                dq += dx / ((sgn * (ion_x[aix] - ion_x[nb])) + ion_x[nb]);
            }
            let ni_hs = n_hs[aix];
            if ni_hs > 0 {
                let ni = f64::from(ni_hs);
                let q_hs = h_chrg[aix] / ni;
                let enr = h_params.0 + q_hs * (h_params.1 + h_params.2 * q_hs);
                let dx = enr - energ[aix];
                let sgn = if dx < 0.0 { 0.0 } else { 1.0 };
                let dq_h = dx / ((sgn * (ion_x[aix] - IONXH)) + IONXH);
                dq += ni * dq_h;
                h_chrg[aix] -= ni * dq_h * damp;
            }
            charges[aix] += damp * dq;
        }
        damp *= DAMP_SCALE;
    }
    h_chrg
}

/// RDKit `setHybridization` as Gasteiger reads it: a square-planar,
/// trigonal-bipyramidal or octahedral stereo tag that fits the coordination
/// sets SP2D/SP3D/SP3D2 (`None` here: no Gasteiger mode), a tetrahedral tag
/// on a four-coordinate atom sets SP3; otherwise the orbital model.
fn rdkit_gasteiger_hybridization(view: &Molecule, idx: AtomIdx) -> Option<u8> {
    use chematic_core::Chirality;
    let degree = view.degree(idx) + usize::from(implicit_hcount(view, idx));
    match view.atom(idx).chirality {
        Chirality::CounterClockwise | Chirality::Clockwise if degree == 4 => Some(3),
        Chirality::SquarePlanar(_) | Chirality::SquarePlanarUnnumbered
            if (2..=4).contains(&degree) =>
        {
            None
        }
        Chirality::TrigonalBipyramidal(_) if (2..=5).contains(&degree) => None,
        Chirality::Octahedral(_) if (2..=6).contains(&degree) => None,
        _ => chematic_smarts::rdkit_hybridization(view, idx),
    }
}

/// RDKit `Gasteiger::splitChargeConjugated`: a formal charge on an atom is
/// shared equally with the same-element atoms two conjugated bonds away
/// (the two nitrogens of an amidinium start at +0.5 each).
fn split_charge_conjugated(view: &Molecule, atom_bonds: &Adjacency, z: &[u8], charges: &mut [f64]) {
    let n = charges.len();
    for aix in 0..n {
        let mut formal = f64::from(view.atom(AtomIdx(aix as u32)).charge);
        if !(formal.abs() > f64::EPSILON && charges[aix].abs() < f64::EPSILON) {
            continue;
        }
        let mut marker = vec![aix];
        for &(aax, b1) in &atom_bonds[aix] {
            if !chematic_smarts::rdkit_bond_is_conjugated(view, b1) {
                continue;
            }
            for &(yax, b2) in &atom_bonds[aax] {
                if b1 != b2
                    && chematic_smarts::rdkit_bond_is_conjugated(view, b2)
                    && z[aix] == z[yax]
                {
                    formal += f64::from(view.atom(AtomIdx(yax as u32)).charge);
                    marker.push(yax);
                }
            }
        }
        let share = formal / marker.len() as f64;
        for &m in &marker {
            charges[m] = share;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn dative_donor_charges_match_rdkit() {
        // RDKit 2026.09.3 ComputeGasteigerCharges, atom order as parsed.
        for (smiles, expected) in [
            (
                "[OH2]->[Mg]",
                vec![-0.6712188045980748, 0.42105830489058915],
            ),
            (
                "[NH3]->[Mg+2]",
                vec![-0.08726211797114414, 1.5497663515267053],
            ),
            (
                "[OH2]->[Mg](<-[OH2])(<-[OH2])<-[OH2]",
                vec![
                    -0.5313281215650048,
                    1.0497905163076842,
                    -0.5313281215650048,
                    -0.5313281215650048,
                    -0.5313281215650048,
                ],
            ),
        ] {
            let got = gasteiger_charges(&parse(smiles).unwrap());
            assert_eq!(got.len(), expected.len());
            for (a, b) in got.iter().zip(expected) {
                assert!((a - b).abs() < 1e-12, "{smiles}: {a} != {b}");
            }
        }
    }

    #[test]
    fn aromatic_ring_triple_bond_charges_match_rdkit() {
        let got = gasteiger_charges(&parse("c1c#cccc1").unwrap());
        let expected = [
            -0.011514796177937672,
            -0.0702459425476241,
            -0.0702459425476241,
            -0.011514796177937672,
            -0.05323397278436428,
            -0.05323397278436428,
        ];
        for (actual, want) in got.iter().zip(expected) {
            assert!((actual - want).abs() < 1e-12, "{actual} != {want}");
        }
    }

    /// Reference: RDKit 2026.03.1 `ComputeGasteigerCharges` (`_GasteigerCharge`),
    /// compared bit for bit. Covers charge splitting over a conjugated
    /// amidinium and carboxylate, sulfonyl `so2` mode and a nitro group.
    #[test]
    fn charges_match_rdkit_exactly() {
        let cases: [(&str, &[f64]); 4] = [
            (
                "C[NH+]=C(N)c1ccccc1",
                &[
                    0.07215551602567336,
                    -0.2771338393004865,
                    0.2720715966029391,
                    -0.2869310585025476,
                    0.06286713146056176,
                    -0.046773743793832666,
                    -0.061366422175682056,
                    -0.06221591245877897,
                    -0.061366422175682056,
                    -0.046773743793832666,
                ],
            ),
            (
                "CC(=O)[O-]",
                &[
                    -0.02496536893238246,
                    0.03827859892113979,
                    -0.5504770280073037,
                    -0.5504770280073037,
                ],
            ),
            (
                "c1ccsc1S(=O)(=O)N",
                &[
                    -0.031117254920057964,
                    -0.050102663706403726,
                    -0.007900599221896128,
                    -0.13100828577209192,
                    0.13414824857655913,
                    0.2470289930063984,
                    -0.20647805897111213,
                    -0.20647805897111213,
                    -0.22392952188652163,
                ],
            ),
            (
                "O=[N+]([O-])c1ccccc1",
                &[
                    -0.2583096384435056,
                    0.06218339391776295,
                    -0.2583096384435056,
                    0.2689216270439583,
                    0.015874619206005438,
                    -0.05543595891821206,
                    -0.061769815628152806,
                    -0.05543595891821206,
                    0.015874619206005438,
                ],
            ),
        ];
        for (smiles, want) in cases {
            let got = gasteiger_charges(&parse(smiles).unwrap());
            assert_eq!(got, want, "{smiles}");
        }
    }

    #[test]
    fn methanol_oxygen_more_negative_than_carbon() {
        let mol = parse("CO").unwrap();
        let q = gasteiger_charges(&mol);
        let o_idx = mol
            .atoms()
            .find(|(_, a)| a.element.atomic_number() == 8)
            .map(|(i, _)| i.0 as usize)
            .unwrap();
        let c_idx = mol
            .atoms()
            .find(|(_, a)| a.element.atomic_number() == 6)
            .map(|(i, _)| i.0 as usize)
            .unwrap();
        assert!(
            q[o_idx] < q[c_idx],
            "O charge {:.4} should be < C charge {:.4}",
            q[o_idx],
            q[c_idx]
        );
    }

    #[test]
    fn water_oxygen_negative() {
        let mol = parse("O").unwrap();
        let q = gasteiger_charges(&mol);
        assert!(
            q[0] < 0.0,
            "water O should have negative charge, got {:.4}",
            q[0]
        );
    }

    #[test]
    fn charge_sum_near_zero_neutral_molecule() {
        // Only heavy atoms returned, but the heavy-atom sum should be small.
        let mol = parse("CC(=O)O").unwrap();
        let q = gasteiger_charges(&mol);
        let sum: f64 = q.iter().sum();
        // Heavy atoms alone won't sum to exactly 0 (H charges excluded).
        // Just verify it's not wildly off.
        assert!(sum.abs() < 2.0, "heavy-atom charge sum = {sum:.4}");
    }

    #[test]
    fn aspirin_charges_vector_length() {
        let mol = parse("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let q = gasteiger_charges(&mol);
        assert_eq!(q.len(), mol.atom_count());
    }

    #[test]
    fn electronegative_atoms_negative() {
        // In acetic acid, both oxygens should be negative.
        let mol = parse("CC(=O)O").unwrap();
        let q = gasteiger_charges(&mol);
        for (idx, atom) in mol.atoms() {
            if atom.element.atomic_number() == 8 {
                assert!(
                    q[idx.0 as usize] < 0.0,
                    "O charge should be negative, got {:.4}",
                    q[idx.0 as usize]
                );
            }
        }
    }
}

#[cfg(test)]
mod parameter_boundary_contract_tests {
    use super::*;

    #[test]
    fn peoe_parameter_modes_explicit_hydrogens_and_fallbacks_match_pinned_rdkit() {
        let fixture: serde_json::Value = serde_json::from_str(include_str!(
            "../../../validation/rdkit-2026.03.1-gasteiger-boundary.json"
        ))
        .unwrap();
        assert_eq!(fixture["rdkit_version"], "2026.03.1");
        let mut nonfinite_rows = 0;
        for row in fixture["rows"].as_array().unwrap() {
            let source = row["smiles"].as_str().unwrap();
            let base = chematic_smiles::parse(source).unwrap();
            let explicit = row["add_hs"].as_bool().unwrap();
            let mol = if explicit {
                crate::add_hydrogens(&base)
            } else {
                base
            };
            let charges = gasteiger_charges(&mol);
            let expected = row["charges"].as_array().unwrap();
            assert_eq!(charges.len(), expected.len(), "{source},add_hs={explicit}");
            for (index, (actual, value)) in charges.iter().zip(expected).enumerate() {
                // Non-finite references are spelled "nan", "+inf" and "-inf".
                let agrees = match value.as_str() {
                    Some("nan") => actual.is_nan(),
                    Some(text) => text.parse::<f64>().ok() == Some(*actual),
                    None => actual.is_finite() && (*actual - value.as_f64().unwrap()).abs() < 1e-12,
                };
                assert!(
                    agrees,
                    "{source},add_hs={explicit},atom={index}: {actual:?} != {value}"
                );
            }
            if charges.iter().all(|v| v.is_finite()) {
                if explicit {
                    assert!(
                        (charges.iter().sum::<f64>() - row["formal_charge"].as_f64().unwrap())
                            .abs()
                            < 1e-9,
                        "{source}"
                    );
                }
            } else {
                nonfinite_rows += 1;
            }
        }
        assert!(
            nonfinite_rows > 0,
            "native unsupported-parameter fallback must occur"
        );
        assert_eq!(fixture["rows"].as_array().unwrap().len(), 78);
    }
}
