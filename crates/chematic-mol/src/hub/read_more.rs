//! Hub readers for the remaining chematic format modules: each record is
//! projected onto elements, Å coordinates, cell and (where the file states
//! them) bonds with orders.

use chematic_core::{Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder};

use super::graph::arrays;
use super::read::{coordinate_structure, element_from_label};
use super::{HubOptions, HubResidueAtom, HubStructure};

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "feat" => feat(text),
        "caccrt" => cacao(text),
        "bs" => ball_stick(text),
        "crk2d" | "crk3d" => crk(text),
        "unixyz" => unixyz(text),
        "vmol" => viewmol(text),
        "qcin" => qcin(text),
        "jin" => jin(text).or_else(|e| tolerant_block(text, "&zmat", "&", e)),
        "pqs" => pqs(text),
        "nw" => nwchem(text).or_else(|e| tolerant_block(text, "geometry", "end", e)),
        "config" => dlpoly(text).or_else(|e| dlpoly(&short_header(text, 1, 3)).map_err(|_| e)),
        "ket" => ket(text),
        "mrv" => mrv(text).or_else(|e| super::read::cml(text).map_err(|_| e)),
        "cif" => cif(text).or_else(|e| cif_cartesian_fallback(text).ok_or(e)?),
        "mmcif" => mmcif(text, o),
        "pqr" => pqr(text).or_else(|e| super::read::pdb(text).map_err(|_| e)),
        "gro" => gro(text),
        "hin" => hin(text).or_else(|e| hin(&hin_records_only(text)).map_err(|_| e)),
        "alc" => alchemy(text),
        "c3d1" | "c3d2" => chem3d(text),
        "cssr" => cssr(text),
        "car" => car(text).or_else(|e| car(&pbc_without_space_group(text)).map_err(|_| e)),
        "gpr" => gpr(text),
        "bgf" => bgf(text),
        _ => return None,
    })
}

fn err(e: impl ToString) -> String {
    e.to_string()
}

fn element(z: u8) -> Result<Element, String> {
    Element::from_atomic_number(z).ok_or_else(|| format!("no element with atomic number {z}"))
}

fn numbers(z: &[u8]) -> Result<Vec<Element>, String> {
    z.iter().map(|&z| element(z)).collect()
}

fn f64s(v: &[String; 3]) -> Result<[f64; 3], String> {
    let mut out = [0.0; 3];
    for (o, s) in out.iter_mut().zip(v) {
        *o = s
            .trim()
            .parse()
            .map_err(|_| format!("invalid number {s:?}"))?;
    }
    Ok(out)
}

/// Lattice vectors (a along x, b in the xy plane) from cell parameters.
pub(super) fn cell_vectors(len: [f64; 3], deg: [f64; 3]) -> [[f64; 3]; 3] {
    let [a, b, c] = len;
    let [al, be, ga] = deg.map(f64::to_radians);
    let cx = c * be.cos();
    let cy = c * (al.cos() - be.cos() * ga.cos()) / ga.sin();
    let cz = (c * c - cx * cx - cy * cy).max(0.0).sqrt();
    [
        [a, 0.0, 0.0],
        [b * ga.cos(), b * ga.sin(), 0.0],
        [cx, cy, cz],
    ]
}

/// Cell parameters (lengths, angles in degrees) of lattice vectors.
pub(super) fn cell_parameters(v: &[[f64; 3]; 3]) -> ([f64; 3], [f64; 3]) {
    let len = v.map(|x| (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt());
    let angle = |i: usize, j: usize| {
        let dot: f64 = (0..3).map(|k| v[i][k] * v[j][k]).sum();
        (dot / (len[i] * len[j]))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    (len, [angle(1, 2), angle(0, 2), angle(0, 1)])
}

/// A graph with every atom's hydrogens explicit and the stated bonds.
pub(super) fn explicit_graph(
    elements: &[Element],
    bonds: &[(usize, usize, BondOrder)],
) -> Result<Molecule, String> {
    let mut aromatic = vec![false; elements.len()];
    for &(a, b, order) in bonds {
        if a >= elements.len() || b >= elements.len() || a == b {
            return Err(format!("bond {}-{} names a missing atom", a + 1, b + 1));
        }
        if order == BondOrder::Aromatic {
            aromatic[a] = true;
            aromatic[b] = true;
        }
    }
    let mut builder = MoleculeBuilder::new();
    for (&e, aromatic) in elements.iter().zip(aromatic) {
        let mut atom = Atom::new(e);
        atom.aromatic = aromatic;
        atom.hydrogen_count = Some(0);
        builder.add_atom(atom);
    }
    let mut seen = std::collections::HashSet::new();
    for &(a, b, order) in bonds {
        if seen.insert((a.min(b), a.max(b))) {
            builder
                .add_bond(AtomIdx(a as u32), AtomIdx(b as u32), order)
                .map_err(err)?;
        }
    }
    Ok(builder.build())
}

/// SMILES writes a bracket atom with its stated hydrogen count only, so the
/// count valence implies is stated for those atoms.
pub(super) fn state_bracket_hydrogens(m: &mut Molecule) {
    for i in 0..m.atom_count() {
        let a = AtomIdx(i as u32);
        let atom = m.atom(a);
        let organic = matches!(atom.element.atomic_number(), 5..=9 | 15..=17 | 35 | 53);
        if atom.hydrogen_count.is_none() && (!organic || atom.charge != 0) {
            // Outside the organic subset core infers none: use the neutral
            // atom's usual valence.
            let usual: u8 = match atom.element.atomic_number() {
                14 | 32 | 50 => 4,
                33 => 3,
                34 | 52 => 2,
                _ => 0,
            };
            let bonded: u8 = m
                .neighbors(a)
                .map(|(_, b)| match m.bond(b).order {
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    _ => 1,
                })
                .sum();
            let h = match usual {
                u if u > 0 && atom.charge == 0 => u.saturating_sub(bonded),
                _ => m.implicit_hydrogen_count(a),
            };
            m.set_hydrogen_count(a, Some(h));
        }
    }
}

/// A drawing states E/Z by its coordinates.
fn ez_of_a_drawing(m: &mut Molecule, positions: &[[f64; 3]]) {
    if positions.iter().all(|p| p[2] == 0.0) && positions.iter().any(|p| p[1] != 0.0) {
        super::misc::ez_from_drawing(m, positions);
    }
}

/// [`explicit_graph`] of a file that states bond orders but no charges. With
/// no hydrogen atom at all the file left them implicit, so valence supplies
/// them (as for MOL2). The charges an onium, an anion or a lone ion needs are
/// filled in.
pub(super) fn file_graph(
    elements: &[Element],
    bonds: &[(usize, usize, BondOrder)],
) -> Result<Molecule, String> {
    let mut m = explicit_graph(elements, bonds)?;
    let has_hydrogen = elements.contains(&Element::H);
    super::simple::ct_charges(&mut m);
    super::simple::anion_charges(&mut m, has_hydrogen);
    if !has_hydrogen {
        for i in 0..m.atom_count() {
            m.set_hydrogen_count(AtomIdx(i as u32), None);
        }
        state_bracket_hydrogens(&mut m);
    }
    Ok(m)
}

/// Tetrahedral and double-bond stereo from non-flat coordinates.
pub(super) fn stereo_from_3d(mut m: Molecule, positions: &[[f64; 3]]) -> Molecule {
    if positions.iter().any(|p| p[2] != 0.0) {
        crate::mol2000::perceive_unmarked_3d_stereo(&mut m, positions, &Default::default());
        clear_invertible_nitrogens(&mut m);
    }
    m
}

/// [`stereo_from_3d`] for formats that keep a molfile's graph (KET, CJSON):
/// their coordinates read as the 3D molfile's would.
pub(super) fn stereo_from_unmarked_3d(
    mut m: Molecule,
    positions: &[[f64; 3]],
    either: &std::collections::HashSet<chematic_core::BondIdx>,
) -> Molecule {
    crate::mol2000::perceive_unmarked_3d_stereo(&mut m, positions, either);
    clear_invertible_nitrogens(&mut m);
    m
}

/// Three-coordinate nitrogens invert at room temperature, so their geometry
/// is not a stereocentre (as RDKit treats them) unless a three-membered ring
/// holds them.
pub(super) fn clear_invertible_nitrogens(m: &mut Molecule) {
    let invertible: Vec<AtomIdx> = m
        .atoms()
        .filter(|(i, a)| {
            a.element == Element::N
                && a.chirality != chematic_core::Chirality::None
                && m.degree(*i) == 3
                && {
                    let n: Vec<AtomIdx> = m.neighbors(*i).map(|(j, _)| j).collect();
                    !(0..3).any(|k| m.bond_between(n[k], n[(k + 1) % 3]).is_some())
                }
        })
        .map(|(i, _)| i)
        .collect();
    for i in invertible {
        m.set_chirality(i, chematic_core::Chirality::None);
    }
}

/// Bonds from neighbor lists of 1-based (or id-mapped) atoms; orders unknown
/// (single) only when `keep` is set, else the lists are dropped and bonds
/// perceived from the geometry.
pub(super) fn with_graph(
    elements: &[Element],
    positions: Vec<[f64; 3]>,
    title: impl Into<String>,
    bonds: Option<Vec<(usize, usize, BondOrder)>>,
) -> Result<HubStructure, String> {
    Ok(match bonds {
        Some(b) if !b.is_empty() => {
            let mut m = stereo_from_3d(file_graph(elements, &b)?, &positions);
            ez_of_a_drawing(&mut m, &positions);
            HubStructure::from_molecule(m, Some(positions), title)
        }
        _ => HubStructure::from_atoms(elements, positions, title),
    })
}

fn order_of(order: f64) -> BondOrder {
    match order {
        x if (x - 1.5).abs() < 1e-6 => BondOrder::Aromatic,
        x if (x - 2.0).abs() < 1e-6 => BondOrder::Double,
        x if (x - 3.0).abs() < 1e-6 => BondOrder::Triple,
        _ => BondOrder::Single,
    }
}

fn feat(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_feat(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    Ok(vec![HubStructure::from_atoms(&numbers(&z)?, pos, r.title)])
}

fn cacao(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_cacao(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let mut s = HubStructure::from_atoms(&numbers(&z)?, pos, r.title);
    let c = r.cell;
    if c[..3] != [1.0, 1.0, 1.0] {
        s.cell = Some(cell_vectors([c[0], c[1], c[2]], [c[3], c[4], c[5]]));
    }
    Ok(vec![s])
}

fn ball_stick(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_ball_stick(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    // Neighbor lists give connectivity only: perceive orders from geometry.
    Ok(vec![HubStructure::from_atoms(&numbers(&z)?, pos, r.title)])
}

fn crk(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_crk(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let elements = numbers(&z)?;
    let index = |id: u32| {
        r.atoms
            .iter()
            .position(|a| a.id == id)
            .ok_or_else(|| format!("bond names missing atom {id}"))
    };
    let mut bonds = Vec::new();
    for b in &r.bonds {
        bonds.push((index(b.from)?, index(b.to)?, order_of(b.order)));
    }
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let mut s = with_graph(&elements, pos, "", Some(bonds))?;
    s.two_dimensional = !r.is_3d;
    s.charge = Some(r.charge);
    Ok(vec![s])
}

fn unixyz(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_unixyz(text).map_err(err)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r
        .atoms
        .iter()
        .map(|a| f64s(&a.position_angstrom))
        .collect::<Result<_, _>>()?;
    Ok(vec![HubStructure::from_atoms(&numbers(&z)?, pos, r.title)])
}

fn viewmol(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_viewmol(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            element_from_label(a.element.trim())
                .ok_or_else(|| format!("unknown element {:?}", a.element))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = r.positions_angstrom().map_err(err)?;
    Ok(vec![HubStructure::from_atoms(
        &elements,
        pos,
        r.title.unwrap_or_default(),
    )])
}

fn charged(mut s: HubStructure, charge: i32, multiplicity: u32) -> HubStructure {
    s.charge = Some(charge);
    s.multiplicity = Some(multiplicity);
    s
}

fn qcin(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_qchem_input(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let title = r
        .comment
        .as_ref()
        .and_then(|c| c.first().cloned())
        .unwrap_or_default();
    let s = HubStructure::from_atoms(&numbers(&z)?, pos, title);
    Ok(vec![charged(s, r.charge, r.multiplicity)])
}

fn jin(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_jaguar_input(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let s = HubStructure::from_atoms(&numbers(&z)?, pos, r.title.unwrap_or_default());
    Ok(vec![charged(s, r.charge, r.multiplicity)])
}

fn pqs(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_pqs(text)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let pos = r.atoms.iter().map(|a| a.position).collect();
    Ok(vec![HubStructure::from_atoms(&numbers(&z)?, pos, r.title)])
}

fn nwchem(text: &str) -> Result<Vec<HubStructure>, String> {
    let g = crate::parse_nwchem_geometry(text).map_err(err)?;
    let factor = match g.units.as_deref().map(str::to_ascii_lowercase).as_deref() {
        None | Some("an" | "ang" | "angs" | "angstrom" | "angstroms") => 1.0,
        Some("au" | "a.u." | "atomic" | "bohr" | "bohrs") => 0.529_177_210_903,
        Some("nm" | "nanometer" | "nanometers") => 10.0,
        Some("pm" | "picometer" | "picometers") => 0.01,
        Some(u) => return Err(format!("NWChem units {u:?} are not converted")),
    };
    let factor = g.angstrom_to_au.map_or(factor, |k| 1.0 / k);
    let mut elements = Vec::new();
    let mut pos = Vec::new();
    for c in &g.centers {
        let letters: String = c
            .tag
            .chars()
            .take_while(char::is_ascii_alphabetic)
            .collect();
        if letters.eq_ignore_ascii_case("bq") || letters.eq_ignore_ascii_case("x") {
            continue;
        }
        let e = Element::from_symbol(&letters)
            .or_else(|| element_from_label(&letters))
            .ok_or_else(|| format!("NWChem center {:?} names no element", c.tag))?;
        elements.push(e);
        pos.push(c.position.map(|x| x * factor));
    }
    Ok(vec![HubStructure::from_atoms(
        &elements,
        pos,
        g.name.unwrap_or_default(),
    )])
}

fn dlpoly(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_dlpoly_config(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            let letters: String = a
                .name
                .chars()
                .take_while(char::is_ascii_alphabetic)
                .collect();
            element_from_label(&letters)
                .ok_or_else(|| format!("atom name {:?} names no element", a.name))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.cell = r.cell_vectors;
    Ok(vec![s])
}

fn ket(text: &str) -> Result<Vec<HubStructure>, String> {
    let (mut m, c) = crate::parse_ket_3d(text).map_err(err)?;
    let flat = c.iter().all(|p| p.2 == 0.0);
    // Double bonds drawn "either" (stereo 3) keep no E/Z, whatever the geometry.
    let either: std::collections::HashSet<chematic_core::BondIdx> = ket_either_bonds(text)
        .into_iter()
        .filter(|&b| (b.0 as usize) < m.bond_count())
        .collect();
    if flat {
        // A drawing: tetrahedral stereo from the wedges, E/Z from the geometry.
        let xy: Vec<(f64, f64)> = c.iter().map(|p| (p.0, p.1)).collect();
        chematic_perception::apply_ctab_local_parity_from_wedges_with_diagnostics(&mut m, &xy);
        chematic_perception::apply_ez_directions_from_2d_ex(&mut m, &xy, &either);
    } else if m
        .atoms()
        .all(|(_, a)| a.chirality == chematic_core::Chirality::None)
    {
        m = stereo_from_unmarked_3d(m, &arrays(&c), &either);
    }
    for &b in &either {
        m.set_bond_stereo_unspecified(b);
    }
    let mut s = HubStructure::from_molecule(m, Some(arrays(&c)), "");
    s.two_dimensional = flat;
    Ok(vec![s])
}

/// Indices of the KET double bonds marked cis/trans "either" (stereo 3), or
/// next to a wavy single bond (stereo 4).
fn ket_either_bonds(text: &str) -> Vec<chematic_core::BondIdx> {
    let root: serde_json::Value = serde_json::from_str(text).unwrap_or_default();
    let node = root
        .get("root")
        .and_then(|r| r.get("nodes")?.get(0)?.get("$ref")?.as_str())
        .and_then(|r| root.get(r))
        .unwrap_or(&root);
    let bonds = node
        .get("bonds")
        .and_then(serde_json::Value::as_array)
        .map_or(&[][..], Vec::as_slice);
    let field = |b: &serde_json::Value, key: &str| b.get(key).and_then(serde_json::Value::as_u64);
    let ends = |b: &serde_json::Value| -> Vec<u64> {
        b.get("atoms")
            .and_then(serde_json::Value::as_array)
            .map(|a| a.iter().filter_map(serde_json::Value::as_u64).collect())
            .unwrap_or_default()
    };
    let wavy: std::collections::HashSet<u64> = bonds
        .iter()
        .filter(|b| field(b, "type") == Some(1) && field(b, "stereo") == Some(4))
        .flat_map(ends)
        .collect();
    bonds
        .iter()
        .enumerate()
        .filter(|(_, b)| {
            field(b, "type") == Some(2)
                && (field(b, "stereo") == Some(3) || ends(b).iter().any(|a| wavy.contains(a)))
        })
        .map(|(k, _)| chematic_core::BondIdx(k as u32))
        .collect()
}

fn mrv(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_mrv(text).map_err(err)?;
    let (pos, flat) = match (&r.coordinates_3d, &r.coordinates_2d) {
        (Some(p), _) => (Some(p.clone()), false),
        (None, Some(p)) => (Some(p.iter().map(|q| [q[0], q[1], 0.0]).collect()), true),
        _ => (None, false),
    };
    let mut s = HubStructure::from_molecule(r.mol, pos, r.name);
    s.two_dimensional = flat;
    s.properties = r.properties;
    Ok(vec![s])
}

fn cif(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_cif(text).map_err(err)?;
    let mut s = if r.mol.bond_count() > 0 {
        HubStructure::from_molecule(r.mol, Some(arrays(&r.coords)), "")
    } else {
        coordinate_structure(&r.mol, arrays(&r.coords), "")
    };
    s.cell = r
        .cell
        .map(|c| cell_vectors([c.a, c.b, c.c], [c.alpha, c.beta, c.gamma]));
    Ok(vec![s])
}

fn residue_structure(
    elements: Vec<Element>,
    pos: Vec<[f64; 3]>,
    residues: Vec<HubResidueAtom>,
) -> HubStructure {
    let mut s = HubStructure::from_atoms(&elements, pos, "");
    s.implicit_hydrogens = true;
    s.residues = Some(residues);
    s
}

pub(super) fn pdb_atom_name(name: &str, element: Element) -> String {
    // PDB column 13-16 convention: one-letter elements start in column 14.
    if element.symbol().len() == 1 && name.len() < 4 {
        format!(" {name:<3}")
    } else {
        format!("{name:<4}")
    }
}

pub(super) fn mmcif(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_mmcif(text).map_err(err)?;
    let mut models: Vec<i32> = r.atoms.iter().map(|a| a.model_num).collect();
    models.dedup();
    let mut out = Vec::new();
    for model in models {
        let atoms: Vec<_> = r
            .atoms
            .iter()
            .filter(|a| a.model_num == model && matches!(a.alt_loc, None | Some('A' | '1')))
            .collect();
        let residues = atoms
            .iter()
            .map(|a| HubResidueAtom {
                atom_name: pdb_atom_name(&a.atom_name, a.element),
                residue_name: a.res_name.clone(),
                residue_number: a.res_seq as i32,
                chain: a.chain_id.clone(),
                hetero: a.group_pdb == "HETATM",
            })
            .collect();
        let mut s = residue_structure(
            atoms.iter().map(|a| a.element).collect(),
            atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
            residues,
        );
        s.cell = r
            .cell
            .as_ref()
            .map(|c| cell_vectors([c.a, c.b, c.c], [c.alpha, c.beta, c.gamma]));
        out.push(s);
    }
    if out.is_empty() {
        return Err("no atoms".into());
    }
    // Models of one entry are alternatives: keep the first unless all asked.
    if o.frames == super::HubFrames::Last {
        out.truncate(1);
    }
    Ok(out)
}

fn pqr(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_pqr(text).map_err(err)?;
    let residues = r
        .atoms
        .iter()
        .map(|a| HubResidueAtom {
            atom_name: pdb_atom_name(&a.atom_name, a.element),
            residue_name: a.res_name.clone(),
            residue_number: a.res_seq as i32,
            chain: a.chain_id.clone().unwrap_or_default(),
            hetero: a.group_pdb == "HETATM",
        })
        .collect();
    let mut s = residue_structure(
        r.atoms.iter().map(|a| a.element).collect(),
        r.atoms.iter().map(|a| [a.x, a.y, a.z]).collect(),
        residues,
    );
    s.partial_charges = Some(r.atoms.iter().map(|a| a.charge).collect());
    Ok(vec![s])
}

fn gro(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_gro(text).map_err(err)?;
    let mut elements = Vec::new();
    for a in &r.atoms {
        let e = a.element.or_else(|| {
            let letters: String = a
                .atom_name
                .trim()
                .chars()
                .take_while(char::is_ascii_alphabetic)
                .collect();
            // CL/BR (and mixed-case two-letter names) are two-letter elements.
            element_from_label(&letters)
        });
        elements.push(e.ok_or_else(|| format!("atom name {:?} names no element", a.atom_name))?);
    }
    let pos = r
        .atoms
        .iter()
        .map(|a| a.position_nm.map(|x| x * 10.0))
        .collect();
    let residues = r
        .atoms
        .iter()
        .zip(&elements)
        .map(|(a, &e)| HubResidueAtom {
            atom_name: pdb_atom_name(a.atom_name.trim(), e),
            residue_name: a.residue_name.trim().to_string(),
            residue_number: a.residue_number as i32,
            chain: String::new(),
            hetero: false,
        })
        .collect();
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.residues = Some(residues);
    let v = r.box_vectors_nm;
    if v.iter().flatten().any(|&x| x != 0.0) {
        s.cell = Some(v.map(|row| row.map(|x| x * 10.0)));
    }
    Ok(vec![s])
}

fn hin(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_hin_record(text).map_err(err)?;
    let elements: Vec<Element> = r.atoms().iter().map(|a| a.element).collect();
    let bonds: Vec<_> = r
        .bonds()
        .iter()
        .map(|b| (b.atom1, b.atom2, b.order))
        .collect();
    let pos: Vec<[f64; 3]> = r.atoms().iter().map(|a| a.coordinates).collect();
    let mut m = stereo_from_3d(file_graph(&elements, &bonds)?, &pos);
    ez_of_a_drawing(&mut m, &pos);
    let mut s = HubStructure::from_molecule(m, Some(pos), "");
    s.partial_charges = Some(r.atoms().iter().map(|a| a.partial_charge).collect());
    Ok(vec![s])
}

fn alchemy(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_alchemy(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            crate::alchemy_type_element(&a.atom_type)
                .ok_or_else(|| format!("atom type {:?} names no element", a.atom_type))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let index = |serial: u32| {
        r.atoms
            .iter()
            .position(|a| a.serial == serial)
            .ok_or_else(|| format!("bond names missing atom {serial}"))
    };
    let mut bonds = Vec::new();
    for b in &r.bonds {
        let order = match b.kind {
            crate::AlchemyBondKind::Single => BondOrder::Single,
            crate::AlchemyBondKind::Double => BondOrder::Double,
            crate::AlchemyBondKind::Triple => BondOrder::Triple,
            crate::AlchemyBondKind::Aromatic => BondOrder::Aromatic,
        };
        bonds.push((index(b.atoms[0])?, index(b.atoms[1])?, order));
    }
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let mut s = with_graph(&elements, pos, "", Some(bonds))?;
    if r.charges != 0 {
        s.partial_charges = Some(r.atoms.iter().map(|a| a.charge).collect());
    }
    Ok(vec![s])
}

fn chem3d(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_chem3d(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            crate::chem3d_symbol_element(&a.symbol)
                .ok_or_else(|| format!("symbol {:?} names no element", a.symbol))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = r.atoms.iter().map(|a| a.position).collect();
    Ok(vec![HubStructure::from_atoms(&elements, pos, "")])
}

fn cssr(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_cssr(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            crate::cssr_label_element(&a.label)
                .ok_or_else(|| format!("label {:?} names no element", a.label))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut s = HubStructure::from_atoms(&elements, r.cartesian_positions(), r.title.trim());
    if r.cell_lengths.iter().all(|&x| x > 0.0) && r.cell_lengths != [1.0, 1.0, 1.0] {
        s.cell = Some(cell_vectors(r.cell_lengths, r.cell_angles));
    }
    if r.atoms.iter().any(|a| a.charge.is_some_and(|q| q != 0.0)) {
        s.partial_charges = Some(r.atoms.iter().map(|a| a.charge.unwrap_or(0.0)).collect());
    }
    Ok(vec![s])
}

fn car(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_biosym_car(text).map_err(err)?;
    let atoms: Vec<_> = r.molecules.iter().flatten().collect();
    let elements = atoms
        .iter()
        .map(|a| {
            crate::biosym_car_element(&a.element)
                .or_else(|| {
                    element_from_label(
                        &a.name
                            .chars()
                            .take_while(char::is_ascii_alphabetic)
                            .collect::<String>(),
                    )
                })
                .ok_or_else(|| format!("atom {:?} names no element", a.name))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = atoms.iter().map(|a| a.position).collect();
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.partial_charges = Some(atoms.iter().map(|a| a.charge).collect());
    if let Some(c) = &r.cell {
        s.cell = Some(cell_vectors(c.lengths, c.angles));
    }
    Ok(vec![s])
}

fn gpr(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_gpr(text).map_err(err)?;
    let z: Vec<u8> = r.atoms.iter().map(|a| a.atomic_number).collect();
    let elements = numbers(&z)?;
    let index = |id: u32| {
        r.atoms
            .iter()
            .position(|a| a.id == id)
            .ok_or_else(|| format!("names missing atom {id}"))
    };
    let mut bonds = Vec::new();
    for b in &r.bonds {
        let order = match b.order {
            crate::GprBondOrder::S => BondOrder::Single,
            crate::GprBondOrder::D => BondOrder::Double,
            crate::GprBondOrder::T => BondOrder::Triple,
            crate::GprBondOrder::C => BondOrder::Aromatic,
        };
        bonds.push((index(b.atoms[0])?, index(b.atoms[1])?, order));
    }
    let mut pos = vec![[0.0; 3]; elements.len()];
    for c in &r.coordinates {
        pos[index(c.atom_id)?] = f64s(&c.position_nm)?.map(|x| x * 10.0);
    }
    let mut s = with_graph(&elements, pos, "", Some(bonds))?;
    if let Some(q) = &r.partial_charges {
        let mut charges = vec![0.0; elements.len()];
        for c in q {
            charges[index(c.atom_id)?] = c
                .value
                .trim()
                .parse()
                .map_err(|_| format!("invalid charge {:?}", c.value))?;
        }
        s.partial_charges = Some(charges);
    }
    Ok(vec![s])
}

fn bgf(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_bgf(text).map_err(err)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            let ff: String = a
                .force_field_type
                .chars()
                .take_while(|c| *c != '_')
                .collect();
            element_from_label(&ff)
                .or_else(|| {
                    element_from_label(
                        &a.name
                            .chars()
                            .take_while(char::is_ascii_alphabetic)
                            .collect::<String>(),
                    )
                })
                .ok_or_else(|| format!("atom {:?} names no element", a.name))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let index = |id: u32| {
        r.atoms
            .iter()
            .position(|a| a.id == id)
            .ok_or_else(|| format!("connectivity names missing atom {id}"))
    };
    let has_orders = r.connectivity.iter().any(|c| c.orders.is_some());
    let mut bonds = Vec::new();
    for c in &r.connectivity {
        let a = index(c.atom)?;
        for (k, &n) in c.neighbors.iter().enumerate() {
            let order = match c.orders.as_ref().and_then(|o| o.get(k)) {
                Some(2) => BondOrder::Double,
                Some(3) => BondOrder::Triple,
                _ => BondOrder::Single,
            };
            bonds.push((a, index(n)?, order));
        }
    }
    let pos = r.atoms.iter().map(|a| a.position_angstrom).collect();
    let title = r.description.clone().unwrap_or_default();
    let mut s = with_graph(&elements, pos, title, has_orders.then_some(bonds))?;
    s.partial_charges = Some(r.atoms.iter().map(|a| a.partial_charge).collect());
    Ok(vec![s])
}

/// Keep the first `keep` whitespace tokens of line `line` (0-based).
fn short_header(text: &str, line: usize, keep: usize) -> String {
    let mut out = String::with_capacity(text.len());
    for (k, l) in text.lines().enumerate() {
        if k == line {
            out.push_str(
                &l.split_whitespace()
                    .take(keep)
                    .collect::<Vec<_>>()
                    .join(" "),
            );
        } else {
            out.push_str(l);
        }
        out.push('\n');
    }
    out
}

/// CAR `PBC` lines may end with a space-group symbol (`P4`).
fn pbc_without_space_group(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for l in text.lines() {
        if l.starts_with("PBC") && !l.starts_with("PBC=") {
            let fields: Vec<&str> = l.split_whitespace().take(7).collect();
            out.push_str(&fields.join(" "));
        } else {
            out.push_str(l);
        }
        out.push('\n');
    }
    out
}

/// Open Babel writes Cartesian coordinates under `_atom_site_fract_*` when the
/// structure has no cell, and reads them back as Cartesian.
fn cif_cartesian_fallback(text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    if !text.contains("_atom_site_fract_") || text.contains("_cell_length_a") {
        return None;
    }
    Some(cif(&text.replace("_atom_site_fract_", "_atom_site_Cartn_")))
}

/// Element-and-XYZ rows between a line starting with `start` and one
/// starting with `end` (case-insensitive): the Open Babel reading of NWChem
/// and Jaguar decks that the strict parsers refuse.
fn tolerant_block(
    text: &str,
    start: &str,
    end: &str,
    strict_error: String,
) -> Result<Vec<HubStructure>, String> {
    let mut inside = false;
    let mut bohr = false;
    let mut elements = Vec::new();
    let mut pos = Vec::new();
    let mut charge = None;
    let mut multiplicity = None;
    for line in text.lines() {
        let t = line.trim();
        let lower = t.to_ascii_lowercase();
        if let Some(v) = lower
            .strip_prefix("molchg")
            .and_then(|r| r.trim_start_matches([' ', '=']).split_whitespace().next())
        {
            charge = v.parse().ok();
        }
        if let Some(v) = lower
            .strip_prefix("multip")
            .and_then(|r| r.trim_start_matches([' ', '=']).split_whitespace().next())
        {
            multiplicity = v.parse().ok();
        }
        if !inside {
            if lower.starts_with(start) {
                inside = true;
                let units = lower
                    .split_once("units")
                    .and_then(|(_, r)| r.split_whitespace().next());
                bohr = matches!(units, Some("au" | "a.u." | "bohr" | "atomic"));
                if !matches!(
                    units,
                    None | Some(
                        "au" | "a.u."
                            | "bohr"
                            | "atomic"
                            | "an"
                            | "ang"
                            | "angs"
                            | "angstrom"
                            | "angstroms"
                    )
                ) {
                    return Err(strict_error);
                }
            }
            continue;
        }
        if lower.starts_with(end) {
            break;
        }
        let f: Vec<&str> = t.split_whitespace().collect();
        if f.len() < 4 {
            continue;
        }
        let letters: String = f[0].chars().take_while(char::is_ascii_alphabetic).collect();
        if letters.eq_ignore_ascii_case("bq") || letters.eq_ignore_ascii_case("x") {
            continue;
        }
        let xyz: Option<Vec<f64>> = f[1..4].iter().map(|v| v.parse().ok()).collect();
        let (Some(xyz), Some(e)) = (
            xyz,
            Element::from_symbol(&letters).or_else(|| element_from_label(&letters)),
        ) else {
            return Err(strict_error);
        };
        elements.push(e);
        let k = if bohr { 0.529_177_210_903 } else { 1.0 };
        pos.push([xyz[0] * k, xyz[1] * k, xyz[2] * k]);
    }
    if elements.is_empty() {
        return Err(strict_error);
    }
    let mut s = HubStructure::from_atoms(&elements, pos, "");
    s.charge = charge;
    s.multiplicity = multiplicity;
    Ok(vec![s])
}

/// HyperChem files carry force-field, view and system directives around the
/// molecule records; the molecule reader takes only `mol`/`atom`/`endmol`.
fn hin_records_only(text: &str) -> String {
    let mut out = String::new();
    let mut first = true;
    for l in text.lines() {
        let t = l.trim_start();
        let keep = t.starts_with("mol ") || t.starts_with("atom ") || t.starts_with("endmol");
        if keep && (first || !t.starts_with("mol ")) {
            first &= !t.starts_with("endmol");
            out.push_str(l);
            out.push('\n');
        }
        if t.starts_with("endmol") {
            break;
        }
    }
    out
}
