//! Stereochemistry of a CCD template from its coordinates, its
//! `pdbx_stereo_config` labels, or both.
//!
//! Every assigned graph is read back with the accurate CIP engine, and that
//! label is what gets compared with the declared one.

use std::collections::BTreeMap;

use chematic_chem::assign_cip;
use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, CipCode, Molecule};

use super::{CcdComponent, CcdError};

/// Which source decides the stereochemistry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CcdStereoMode {
    /// Coordinates only; declared labels are not consulted.
    Coordinates,
    /// Coordinates decide, and disagreements with the labels are reported.
    CoordinatesChecked,
    /// Declared labels only; coordinates are not consulted.
    Declared,
    /// Every declared label must be confirmed by the coordinates, else
    /// [`CcdError::StereoConflict`]. Sites the coordinates define but nothing
    /// declares are reported and left unspecified.
    StrictConsensus,
}

impl std::str::FromStr for CcdStereoMode {
    type Err = CcdError;

    fn from_str(name: &str) -> Result<Self, CcdError> {
        match name {
            "coordinates" => Ok(Self::Coordinates),
            "coordinates_checked" => Ok(Self::CoordinatesChecked),
            "declared" => Ok(Self::Declared),
            "strict_consensus" => Ok(Self::StrictConsensus),
            other => Err(CcdError::Invalid(format!("unknown stereo mode {other}"))),
        }
    }
}

/// Which coordinate set to read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CcdCoordinates {
    /// `pdbx_model_Cartn_*_ideal`.
    #[default]
    Ideal,
    /// `model_Cartn_*`.
    Model,
}

impl std::str::FromStr for CcdCoordinates {
    type Err = CcdError;

    fn from_str(name: &str) -> Result<Self, CcdError> {
        match name {
            "ideal" => Ok(Self::Ideal),
            "model" => Ok(Self::Model),
            other => Err(CcdError::Invalid(format!("unknown coordinate set {other}"))),
        }
    }
}

/// How one centre or double bond came out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CcdStereoStatus {
    /// The assigned label equals the declared one.
    Agree,
    /// Both exist and differ.
    Conflict,
    /// Assigned from coordinates where nothing was declared.
    Undeclared,
    /// Declared, but no label could be assigned.
    Unassigned,
    /// Taken from one source without comparison.
    Taken,
}

impl CcdStereoStatus {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Agree => "agree",
            Self::Conflict => "conflict",
            Self::Undeclared => "undeclared",
            Self::Unassigned => "unassigned",
            Self::Taken => "taken",
        }
    }
}

/// One stereocentre (one atom ID) or double bond (two).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CcdStereoCheck {
    pub atom_ids: Vec<String>,
    pub declared: Option<String>,
    /// CIP label of the returned molecule.
    pub assigned: Option<String>,
    pub status: CcdStereoStatus,
}

/// A molecule with its stereochemistry and how each item was decided.
#[derive(Clone)]
pub struct CcdStereoMolecule {
    pub molecule: Molecule,
    pub checks: Vec<CcdStereoCheck>,
}

/// A centre or a double bond, by graph index.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Site {
    Atom(u32),
    Bond(u32),
}

impl CcdComponent {
    /// Like [`CcdComponent::to_molecule`], with stereochemistry assigned.
    pub fn to_molecule_with_stereo(
        &self,
        mode: CcdStereoMode,
        coordinates: CcdCoordinates,
    ) -> Result<CcdStereoMolecule, CcdError> {
        let mut molecule = self.to_molecule(true)?;
        let declared = self.declared_sites(&molecule)?;
        if mode == CcdStereoMode::Declared {
            assign_declared(&mut molecule, &declared);
        } else {
            let points = self.points(coordinates)?;
            assign_from_points(&mut molecule, &points);
        }
        let mut checks = self.checks(&molecule, &declared, mode);
        if mode == CcdStereoMode::StrictConsensus {
            let conflicts = checks
                .iter()
                .filter(|c| {
                    matches!(
                        c.status,
                        CcdStereoStatus::Conflict | CcdStereoStatus::Unassigned
                    )
                })
                .count();
            if conflicts != 0 {
                return Err(CcdError::StereoConflict { conflicts });
            }
            // Keep only what both sources state.
            molecule = self.to_molecule(true)?;
            assign_declared(&mut molecule, &declared);
            for check in &mut checks {
                if check.status == CcdStereoStatus::Undeclared {
                    check.assigned = None;
                }
            }
        }
        Ok(CcdStereoMolecule { molecule, checks })
    }

    fn declared_sites(&self, mol: &Molecule) -> Result<BTreeMap<Site, CipCode>, CcdError> {
        let mut sites = BTreeMap::new();
        for (i, atom) in self.atoms.iter().enumerate() {
            let code = match atom.stereo_config.as_deref() {
                None | Some("N") => continue,
                Some("R") => CipCode::R,
                Some("S") => CipCode::S,
                Some(other) => return Err(unknown_label(other)),
            };
            sites.insert(Site::Atom(i as u32), code);
        }
        // `to_molecule` adds bonds in source order. The dictionary also flags
        // E or Z on some bonds that are not double; those state nothing.
        for (i, bond) in self.bonds.iter().enumerate() {
            if mol.bond(BondIdx(i as u32)).order != BondOrder::Double {
                continue;
            }
            let code = match bond.stereo_config.as_deref() {
                None | Some("N") => continue,
                Some("E") => CipCode::E,
                Some("Z") => CipCode::Z,
                Some(other) => return Err(unknown_label(other)),
            };
            sites.insert(Site::Bond(i as u32), code);
        }
        Ok(sites)
    }

    fn points(&self, which: CcdCoordinates) -> Result<Vec<[f64; 3]>, CcdError> {
        self.atoms
            .iter()
            .map(|atom| {
                let point = match which {
                    CcdCoordinates::Ideal => atom.ideal_coordinates,
                    CcdCoordinates::Model => atom.model_coordinates,
                };
                point
                    .filter(|p| p.iter().all(|v| v.is_finite()))
                    .ok_or_else(|| CcdError::MissingCoordinates {
                        atom_id: atom.atom_id.clone(),
                    })
            })
            .collect()
    }

    fn checks(
        &self,
        mol: &Molecule,
        declared: &BTreeMap<Site, CipCode>,
        mode: CcdStereoMode,
    ) -> Vec<CcdStereoCheck> {
        let assigned = labels(mol);
        let mut sites: Vec<Site> = declared.keys().chain(assigned.keys()).copied().collect();
        sites.sort_unstable();
        sites.dedup();
        let compare = matches!(
            mode,
            CcdStereoMode::CoordinatesChecked | CcdStereoMode::StrictConsensus
        );
        sites
            .into_iter()
            .map(|site| {
                let declared = declared.get(&site).copied();
                let assigned = assigned.get(&site).copied();
                let status = match (declared, assigned) {
                    (Some(_), None) => CcdStereoStatus::Unassigned,
                    (Some(d), Some(a)) if !same(d, a) => CcdStereoStatus::Conflict,
                    (None, _) if compare => CcdStereoStatus::Undeclared,
                    _ if compare || mode == CcdStereoMode::Declared => CcdStereoStatus::Agree,
                    _ => CcdStereoStatus::Taken,
                };
                let id = |a: AtomIdx| self.atoms[a.0 as usize].atom_id.clone();
                let atom_ids = match site {
                    Site::Atom(a) => vec![id(AtomIdx(a))],
                    Site::Bond(b) => {
                        let bond = mol.bond(BondIdx(b));
                        vec![id(bond.atom1), id(bond.atom2)]
                    }
                };
                CcdStereoCheck {
                    atom_ids,
                    declared: declared.map(code_name),
                    assigned: assigned.map(code_name),
                    status: if mode == CcdStereoMode::Coordinates {
                        CcdStereoStatus::Taken
                    } else {
                        status
                    },
                }
            })
            .collect()
    }
}

fn unknown_label(label: &str) -> CcdError {
    CcdError::Invalid(format!("unsupported pdbx_stereo_config {label}"))
}

fn code_name(code: CipCode) -> String {
    match code {
        CipCode::R => "R",
        CipCode::S => "S",
        CipCode::E => "E",
        CipCode::Z => "Z",
        CipCode::LowerR => "r",
        CipCode::LowerS => "s",
    }
    .to_string()
}

/// CCD writes `R`/`S` also where CIP gives the pseudoasymmetric `r`/`s`.
fn same(declared: CipCode, assigned: CipCode) -> bool {
    code_name(declared).eq_ignore_ascii_case(&code_name(assigned))
}

/// CIP labels of `mol` by site.
fn labels(mol: &Molecule) -> BTreeMap<Site, CipCode> {
    assign_cip(mol)
        .assignments
        .into_iter()
        .filter_map(|(atom, code)| match code {
            CipCode::E | CipCode::Z => mol
                .neighbors(atom)
                .find(|&(_, b)| mol.bond(b).order == BondOrder::Double)
                .map(|(_, b)| (Site::Bond(b.0), code)),
            _ => Some((Site::Atom(atom.0), code)),
        })
        .collect()
}

/// Atoms that can carry tetrahedral stereo: four neighbours, or three on
/// sulfur or phosphorus (the lone pair being the fourth).
fn tetrahedral_candidates(mol: &Molecule) -> Vec<(AtomIdx, Vec<u32>)> {
    (0..mol.atom_count() as u32)
        .map(AtomIdx)
        .filter_map(|atom| {
            let neighbors: Vec<u32> = mol.neighbors(atom).map(|(n, _)| n.0).collect();
            let lone_pair = matches!(mol.atom(atom).element.atomic_number(), 15 | 16);
            (neighbors.len() == 4 || (neighbors.len() == 3 && lone_pair))
                .then_some((atom, neighbors))
        })
        .collect()
}

/// The tag of `center` for neighbours in this order, from their positions.
fn tag_from_points(points: &[[f64; 3]], center: AtomIdx, neighbors: &[u32]) -> Option<Chirality> {
    let at = |i: u32| points[i as usize];
    let mut corners: Vec<[f64; 3]> = neighbors.iter().map(|&i| at(i)).collect();
    if corners.len() == 3 {
        // The lone pair sits opposite the three bonds, last in the order.
        let c = points[center.0 as usize];
        corners.push(std::array::from_fn(|k| {
            2.0 * c[k] - (corners[0][k] + corners[1][k] + corners[2][k]) / 3.0
        }));
    }
    let edge = |i: usize| -> [f64; 3] { std::array::from_fn(|k| corners[i][k] - corners[0][k]) };
    let (u, v, w) = (edge(1), edge(2), edge(3));
    let volume = u[0] * (v[1] * w[2] - v[2] * w[1])
        + u[1] * (v[2] * w[0] - v[0] * w[2])
        + u[2] * (v[0] * w[1] - v[1] * w[0]);
    if volume.abs() < 0.1 {
        None
    } else if volume < 0.0 {
        Some(Chirality::CounterClockwise)
    } else {
        Some(Chirality::Clockwise)
    }
}

/// Tag every centre and double bond the geometry defines, then drop the tags
/// CIP finds no stereocentre under.
fn assign_from_points(mol: &mut Molecule, points: &[[f64; 3]]) {
    let candidates = tetrahedral_candidates(mol);
    for (atom, neighbors) in &candidates {
        if let Some(tag) = tag_from_points(points, *atom, neighbors) {
            mol.set_chirality(*atom, tag);
            mol.set_stereo_neighbor_order(*atom, neighbors.clone());
        }
    }
    let flat: Vec<(f64, f64, f64)> = points.iter().map(|p| (p[0], p[1], p[2])).collect();
    chematic_perception::stereo2d_ez_direction::apply_ez_directions_from_3d(mol, &flat);
    let found = labels(mol);
    for (atom, _) in &candidates {
        if !found.contains_key(&Site::Atom(atom.0)) {
            mol.set_chirality(*atom, Chirality::None);
            mol.clear_stereo_neighbor_order(*atom);
        }
    }
}

/// Set tags until CIP reads the declared labels, or give up on a site.
fn assign_declared(mol: &mut Molecule, declared: &BTreeMap<Site, CipCode>) {
    for &site in declared.keys() {
        if let Site::Atom(a) = site {
            let neighbors: Vec<u32> = mol.neighbors(AtomIdx(a)).map(|(n, _)| n.0).collect();
            mol.set_chirality(AtomIdx(a), Chirality::CounterClockwise);
            mol.set_stereo_neighbor_order(AtomIdx(a), neighbors);
        }
    }
    // The carrier bond flipped to change each double bond's label: one that
    // no other declared double bond uses, where there is such a bond.
    let mut used: BTreeMap<u32, usize> = BTreeMap::new();
    let mut carriers = Vec::new();
    for &site in declared.keys() {
        let Site::Bond(b) = site else { continue };
        let bond = mol.bond(BondIdx(b));
        let ends = [bond.atom1, bond.atom2].map(|end| {
            mol.neighbors(end)
                .find(|&(_, n)| {
                    matches!(
                        mol.bond(n).order,
                        BondOrder::Single | BondOrder::Up | BondOrder::Down
                    )
                })
                .map(|(_, n)| n)
        });
        if let [Some(x), Some(y)] = ends {
            *used.entry(x.0).or_default() += 1;
            *used.entry(y.0).or_default() += 1;
            carriers.push((site, [x, y]));
        }
    }
    for (_, ends) in &carriers {
        for &end in ends {
            if mol.bond(end).order == BondOrder::Single {
                mol.set_bond_order(end, BondOrder::Up);
            }
        }
    }
    // Flipping one site can change another's label, so repeat.
    for _ in 0..=declared.len().min(16) {
        let found = labels(mol);
        let wrong: Vec<Site> = declared
            .iter()
            .filter(|(site, want)| !found.get(site).is_some_and(|got| same(**want, *got)))
            .map(|(site, _)| *site)
            .collect();
        let Some(&site) = wrong.first() else { return };
        match site {
            Site::Atom(a) => {
                let atom = AtomIdx(a);
                let flipped = match mol.atom(atom).chirality {
                    Chirality::CounterClockwise => Chirality::Clockwise,
                    _ => Chirality::CounterClockwise,
                };
                mol.set_chirality(atom, flipped);
            }
            Site::Bond(_) => {
                let Some((_, [x, y])) = carriers.iter().find(|(s, _)| *s == site) else {
                    break;
                };
                let end = if used[&x.0] <= used[&y.0] { *x } else { *y };
                let flipped = match mol.bond(end).order {
                    BondOrder::Up => BondOrder::Down,
                    _ => BondOrder::Up,
                };
                mol.set_bond_order(end, flipped);
            }
        }
    }
}
