//! Coordinate superposition using explicit or registered polymer correspondence.

use std::collections::{BTreeMap, HashSet};

use chematic_3d::{AlignResult, align_coords, apply_alignment};

use super::{MmcifMacromolecule, MmcifPolymerChain, MmcifStructureError};
use crate::{MmcifResidueDocument, mmcif::structure::contacts::distance_between};

#[derive(Debug, Clone, Copy)]
pub struct MmcifChainSelection<'a> {
    pub label_asym_id: &'a str,
    pub model_num: i32,
    /// An explicit alternate label, or shared and uniquely observed atoms.
    pub alt_id: Option<&'a str>,
}

#[derive(Debug, Clone, Copy)]
pub struct MmcifAlignmentOptions<'a> {
    /// Pairs of label sequence positions in reference, mobile order.
    /// None matches identical registered component sequences in sequence order.
    pub correspondence: Option<&'a [(i64, i64)]>,
    pub atom_names: &'a [&'a str],
}

impl Default for MmcifAlignmentOptions<'_> {
    fn default() -> Self {
        Self {
            correspondence: None,
            atom_names: &["N", "CA", "C", "O"],
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct MmcifAlignmentAtomPair {
    pub atom_name: String,
    pub reference_atom_index: usize,
    pub mobile_atom_index: usize,
    pub distance_angstrom: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MmcifAlignmentObservation {
    Observed(usize),
    Missing,
    Ambiguous,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MmcifAlignmentOmission {
    pub atom_name: String,
    pub reference: MmcifAlignmentObservation,
    pub mobile: MmcifAlignmentObservation,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MmcifAlignedResidue {
    pub reference_label_seq_id: i64,
    pub mobile_label_seq_id: i64,
    pub atom_pairs: Vec<MmcifAlignmentAtomPair>,
    pub omissions: Vec<MmcifAlignmentOmission>,
    pub rmsd_angstrom: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct MmcifChainAlignment {
    /// R * mobile + t maps the mobile onto the reference.
    pub transform: AlignResult,
    pub residues: Vec<MmcifAlignedResidue>,
}

struct ChainAtoms<'a> {
    document: &'a MmcifResidueDocument,
    positions: BTreeMap<i64, Vec<usize>>,
    alt_id: Option<&'a str>,
}

impl<'a> ChainAtoms<'a> {
    fn new(
        document: &'a MmcifResidueDocument,
        chain: &MmcifPolymerChain,
        alt_id: Option<&'a str>,
    ) -> Self {
        let mut positions: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
        for &index in &chain.observed_residue_indices {
            let residue = &document.residues[index];
            if let Some(position) = residue.identity.label_seq_id {
                positions
                    .entry(position)
                    .or_default()
                    .extend(&residue.atom_indices);
            }
        }
        Self {
            document,
            positions,
            alt_id,
        }
    }

    fn atom(&self, position: i64, atom_name: &str) -> MmcifAlignmentObservation {
        let Some(atoms) = self.positions.get(&position) else {
            return MmcifAlignmentObservation::Missing;
        };
        let mut matching = atoms.iter().copied().filter(|&index| {
            let identity = &self.document.atom_ids[index];
            let name = identity
                .label_atom_id
                .as_deref()
                .or(identity.auth_atom_id.as_deref());
            name == Some(atom_name)
                && (self.alt_id.is_none()
                    || identity
                        .alt_id
                        .as_deref()
                        .is_none_or(|alt| Some(alt) == self.alt_id))
        });
        match (matching.next(), matching.next()) {
            (None, _) => MmcifAlignmentObservation::Missing,
            (Some(index), None) => MmcifAlignmentObservation::Observed(index),
            (Some(_), Some(_)) => MmcifAlignmentObservation::Ambiguous,
        }
    }

    fn coordinate(&self, index: usize) -> [f64; 3] {
        let atom = &self.document.parsed.atoms[index];
        [atom.x, atom.y, atom.z]
    }
}

impl MmcifMacromolecule {
    /// Fit the mobile chain onto the reference chain and report every paired
    /// position, including positions where no requested atom pair is available.
    pub fn align_chain(
        &self,
        reference: MmcifChainSelection<'_>,
        mobile_structure: &Self,
        mobile: MmcifChainSelection<'_>,
        options: MmcifAlignmentOptions<'_>,
    ) -> Result<MmcifChainAlignment, MmcifStructureError> {
        validate_names(options.atom_names)?;
        let a = self.chain_for_alignment(reference)?;
        let b = mobile_structure.chain_for_alignment(mobile)?;
        let pairs = match options.correspondence {
            Some(pairs) => {
                validate_correspondence(pairs)?;
                pairs.to_vec()
            }
            None => registered_correspondence(&a, &b)?,
        };
        let reference_atoms = ChainAtoms::new(self.structure().document(), &a, reference.alt_id);
        let mobile_atoms =
            ChainAtoms::new(mobile_structure.structure().document(), &b, mobile.alt_id);
        let mut residues: Vec<_> = pairs
            .into_iter()
            .map(|(a, b)| pair_residue(&reference_atoms, &mobile_atoms, a, b, options.atom_names))
            .collect();
        let reference_points: Vec<_> = residues
            .iter()
            .flat_map(|r| &r.atom_pairs)
            .map(|pair| reference_atoms.coordinate(pair.reference_atom_index))
            .collect();
        let mobile_points: Vec<_> = residues
            .iter()
            .flat_map(|r| &r.atom_pairs)
            .map(|pair| mobile_atoms.coordinate(pair.mobile_atom_index))
            .collect();
        if !noncollinear(&reference_points) || !noncollinear(&mobile_points) {
            return Err(MmcifStructureError::InvalidAlignment(
                "alignment requires at least three noncollinear atom pairs".to_owned(),
            ));
        }
        let transform = align_coords(&reference_points, &mobile_points);
        let aligned = apply_alignment(&mobile_points, &transform);
        if !transform.rmsd.is_finite() || aligned.iter().flatten().any(|x| !x.is_finite()) {
            return Err(MmcifStructureError::InvalidAlignment(
                "nonfinite fit".to_owned(),
            ));
        }
        let mut distances = reference_points
            .into_iter()
            .zip(aligned)
            .map(|(a, b)| distance_between(a, b));
        for residue in &mut residues {
            if !residue.atom_pairs.is_empty() {
                for pair in &mut residue.atom_pairs {
                    pair.distance_angstrom =
                        distances.next().expect("one distance for each atom pair");
                }
                let sum_sq: f64 = residue
                    .atom_pairs
                    .iter()
                    .map(|pair| pair.distance_angstrom.powi(2))
                    .sum();
                residue.rmsd_angstrom = Some((sum_sq / residue.atom_pairs.len() as f64).sqrt());
            }
        }
        Ok(MmcifChainAlignment {
            transform,
            residues,
        })
    }

    fn chain_for_alignment(
        &self,
        selection: MmcifChainSelection<'_>,
    ) -> Result<MmcifPolymerChain, MmcifStructureError> {
        self.polymer_chains(selection.model_num)?
            .into_iter()
            .find(|chain| chain.label_asym_id == selection.label_asym_id)
            .ok_or_else(|| MmcifStructureError::UnknownChain(selection.label_asym_id.to_owned()))
    }
}

fn validate_names(names: &[&str]) -> Result<(), MmcifStructureError> {
    let mut seen = HashSet::new();
    if names.is_empty()
        || names
            .iter()
            .any(|name| name.is_empty() || !seen.insert(*name))
    {
        return Err(MmcifStructureError::InvalidAlignment(
            "provide distinct nonempty atom names".to_owned(),
        ));
    }
    Ok(())
}

fn validate_correspondence(pairs: &[(i64, i64)]) -> Result<(), MmcifStructureError> {
    let mut reference = HashSet::new();
    let mut mobile = HashSet::new();
    if pairs
        .iter()
        .any(|&(a, b)| a <= 0 || b <= 0 || !reference.insert(a) || !mobile.insert(b))
    {
        return Err(MmcifStructureError::InvalidAlignment(
            "provide a one-to-one correspondence of positive label positions".to_owned(),
        ));
    }
    Ok(())
}

fn registered_correspondence(
    a: &MmcifPolymerChain,
    b: &MmcifPolymerChain,
) -> Result<Vec<(i64, i64)>, MmcifStructureError> {
    let require_explicit = || {
        MmcifStructureError::InvalidAlignment(
            "chains require identical registered component sequences or explicit position pairs"
                .to_owned(),
        )
    };
    let a = a.positions.as_ref().ok_or_else(require_explicit)?;
    let b = b.positions.as_ref().ok_or_else(require_explicit)?;
    if a.len() != b.len() {
        return Err(require_explicit());
    }
    a.iter()
        .zip(b)
        .map(|(a, b)| {
            if a.component_ids.len() == b.component_ids.len()
                && a.component_ids
                    .iter()
                    .all(|id| b.component_ids.contains(id))
            {
                Ok((a.label_seq_id, b.label_seq_id))
            } else {
                Err(require_explicit())
            }
        })
        .collect()
}

fn pair_residue(
    reference: &ChainAtoms<'_>,
    mobile: &ChainAtoms<'_>,
    a: i64,
    b: i64,
    names: &[&str],
) -> MmcifAlignedResidue {
    use MmcifAlignmentObservation::Observed;
    let mut residue = MmcifAlignedResidue {
        reference_label_seq_id: a,
        mobile_label_seq_id: b,
        atom_pairs: Vec::new(),
        omissions: Vec::new(),
        rmsd_angstrom: None,
    };
    for &atom_name in names {
        let reference = reference.atom(a, atom_name);
        let mobile = mobile.atom(b, atom_name);
        match (reference, mobile) {
            (Observed(reference_atom_index), Observed(mobile_atom_index)) => {
                residue.atom_pairs.push(MmcifAlignmentAtomPair {
                    atom_name: atom_name.to_owned(),
                    reference_atom_index,
                    mobile_atom_index,
                    distance_angstrom: 0.0,
                });
            }
            (reference, mobile) => residue.omissions.push(MmcifAlignmentOmission {
                atom_name: atom_name.to_owned(),
                reference,
                mobile,
            }),
        }
    }
    residue
}

fn noncollinear(points: &[[f64; 3]]) -> bool {
    let Some(origin) = points.first() else {
        return false;
    };
    let vector = |p: &[f64; 3]| std::array::from_fn::<_, 3, _>(|i| p[i] - origin[i]);
    let norm = |[x, y, z]: [f64; 3]| x.hypot(y).hypot(z);
    let axis = points
        .iter()
        .map(vector)
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))
        .unwrap();
    let length = norm(axis);
    if length == 0.0 || !length.is_finite() {
        return false;
    }
    let [x, y, z] = axis.map(|value| value / length);
    points.iter().map(vector).any(|v| {
        let [a, b, c] = v.map(|value| value / length);
        norm([y * c - z * b, z * a - x * c, x * b - y * a]) > 1.0e-12
    })
}
