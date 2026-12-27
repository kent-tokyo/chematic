//! Hub writers.

use std::fmt::Write as _;

use chematic_core::Molecule;

use super::graph::{
    coords3d, elements, graph, oversized_v2000_atom_map, positions, positions_or_layout, tuples2,
    tuples3,
};
use super::write_more::charge_multiplicity;
use super::{HubOptions, HubStructure};

/// Formats with no notation for a dummy atom: writing one would turn the
/// placeholder into a real carbon.
const NO_DUMMY_ATOM: [&str; 12] = [
    "cac", "cif", "cof", "ct", "inchi", "inchikey", "k", "mna", "mpd", "paint", "rinchi", "xed",
];

fn refuse_dummy_atoms(id: &str, all: &[HubStructure]) -> Result<(), String> {
    if !NO_DUMMY_ATOM.contains(&id) {
        return Ok(());
    }
    let dummy = all.iter().any(|s| {
        s.atomic_numbers.contains(&0)
            || s.molecule
                .as_ref()
                .is_some_and(|m| m.atoms().any(|(_, a)| a.wildcard))
    });
    if dummy {
        return Err(format!("{id} cannot represent a dummy (*) atom"));
    }
    Ok(())
}

pub(super) fn write(id: &str, all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    refuse_dummy_atoms(id, all)?;
    match id {
        "smi" | "can" => smiles(all, o, id == "can"),
        // Open Babel's `fix`: the SMILES alone, atoms in input order.
        "fix" => smiles(all, o, false).map(|t| {
            t.lines()
                .map(|l| format!("{}\n", l.split('\t').next().unwrap_or_default()))
                .collect()
        }),
        "mae" => super::mae::write(all, o),
        "crd" => single(all, "crd", |s| super::crd::write(s, o)),
        "rdjson" => super::rdjson::write(all, o),
        "selfies" => super::selfies::write(all, o),
        "rsmi" => super::reaction::write_rsmi(all, o),
        "rxn" => super::reaction::write_rxn(all, o),
        "cmlr" => super::cmlr::write(all, o),
        "svg" => super::simple::write_svg(all, o),
        "sdf" => sdf(all, o),
        "inchi" | "inchikey" => super::inchi::write(all, o, id == "inchikey"),
        "k" => super::inchi::compare(all, o),
        "rinchi" => super::inchi::rinchi(all, o),
        "mol2" => each(all, |s| super::mol2_out::write(s, o)),
        "cml" => each(all, |s| {
            let m = graph(s, o)?;
            Ok(with_atom_maps(&m, cml(s, o)?))
        }),
        "cjson" => single(all, "cjson", |s| {
            let m = graph(s, o)?;
            let (p, _) = positions_or_layout(s, &m)?;
            Ok(crate::write_cjson(&m, &tuples3(&p)))
        }),
        "cdxml" if super::reaction::has_reaction_tags(all) => super::reaction::write_cdxml(all, o),
        "cdxml" => single(all, "cdxml", |s| {
            let (m, p) = chemdraw(s, &*graph(s, o)?)?;
            // Å, y up -> CDXML points (14.4 pt bonds for 1.5 Å), y down.
            let k = 14.4 / 1.5;
            let pts: Vec<(f64, f64)> = p.iter().map(|q| (q.0 * k, -q.1 * k)).collect();
            Ok(crate::write_cdxml(&m, &pts))
        }),
        "cdx" if super::reaction::has_reaction_tags(all) => {
            Err("CDX reaction export is unsupported; use CDXML".into())
        }
        "cdx" => {
            let cdxml = write("cdxml", all, o)?;
            Ok(super::cdx::base64_encode(&super::cdx::from_cdxml(&cdxml)?))
        }
        "pdb" => pdb(all, o),
        "pdbqt" => single(all, "pdbqt", |s| {
            let m = graph(s, o)?;
            let p = positions(s)?;
            let charges = s
                .partial_charges
                .clone()
                .unwrap_or_else(|| vec![0.0; s.atom_count()]);
            let name = if s.title.is_empty() { "LIG" } else { &s.title };
            // The checked writer refuses elements without an AutoDock type
            // instead of writing `X`, which no reader accepts.
            let coords = tuples3(p);
            crate::write_pdbqt_checked(&m, &coords, &charges, name)
                .or_else(|_| crate::write_pdbqt_checked(&m, &coords, &charges, "LIG"))
                .map_err(|e| e.to_string())
        }),
        other => write_coordinates(other, all, o),
    }
}

/// Writers of coordinate-only formats.
fn write_coordinates(id: &str, all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    match id {
        "extxyz" => each(all, |s| match super::extxyz::writer(id) {
            Some(f) => f(s, o),
            None => Err(format!("no writer for '{id}'")),
        }),
        "xyz" => each(all, |s| {
            let p = positions(s)?;
            let frame = crate::XyzFrame {
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::XyzAtom {
                        element,
                        x: q[0],
                        y: q[1],
                        z: q[2],
                    })
                    .collect(),
                comment: one_line(&s.title),
                lattice: None,
                properties: Vec::new(),
                info: Vec::new(),
            };
            Ok(crate::write_xyz(&frame))
        }),
        "exyz" => each(all, |s| {
            let p = positions(s)?;
            let g = crate::ExyzGeometry {
                header: one_line(&s.title),
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::ExyzAtom {
                        element,
                        position_angstrom: *q,
                        virtual_atom: false,
                    })
                    .collect(),
                cell: s.cell.map(|c| crate::ExyzCell {
                    lattice_angstrom: c,
                    offset_angstrom: [0.0; 3],
                }),
                source_text: String::new(),
            };
            crate::write_exyz(&g).map_err(|e| e.to_string())
        }),
        "gjf" => single(all, "gjf", |s| {
            let p = positions(s)?;
            let options = crate::GjfWriteOptions {
                charge: charge_multiplicity(s, o).0,
                multiplicity: charge_multiplicity(s, o).1,
                units: crate::GjfCoordinateUnits::Angstrom,
                title: if s.title.trim().is_empty() {
                    "Title".to_string()
                } else {
                    one_line(&s.title)
                },
                route: "#Put Keywords Here, check Charge and Multiplicity.".into(),
            };
            crate::write_gjf_cartesian(&elements(s)?, p, &vec![None; p.len()], &options)
                .map_err(|e| e.to_string())
        }),
        other => write_inputs(other, all, o),
    }
}

/// Writers of quantum-chemistry input geometries.
fn write_inputs(id: &str, all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    match id {
        "tmol" => single(all, "tmol", |s| {
            let p = positions(s)?;
            let g = crate::TurbomoleGeometry {
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::TurbomoleAtom {
                        element,
                        position_angstrom: *q,
                        frozen: false,
                    })
                    .collect(),
                lattice_angstrom: s.cell,
                source_text: String::new(),
            };
            crate::write_turbomole(&g).map_err(|e| e.to_string())
        }),
        "mop" => single(all, "mop", |s| {
            let p = positions(s)?;
            let g = crate::MopacCartesianGeometry {
                keywords: s
                    .property("mopac_keywords")
                    .unwrap_or("PUT KEYWORDS HERE")
                    .to_string(),
                title: one_line(&s.title),
                comment: String::new(),
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::MopacAtom {
                        element,
                        label: None,
                        row: crate::MopacCartesianRow {
                            position_angstrom: *q,
                            optimization_flags: None,
                        },
                    })
                    .collect(),
                translation_vectors: Vec::new(),
                source_text: String::new(),
            };
            crate::write_mopac_cartesian(&g).map_err(|e| e.to_string())
        }),
        "dmol" => single(all, "dmol", |s| {
            let p = positions(s)?;
            let k = 1.0 / crate::DMOL3_BOHR_ANGSTROM;
            let g = crate::Dmol3Geometry {
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::Dmol3Atom {
                        element,
                        position_bohr: q.map(|v| v * k),
                    })
                    .collect(),
                cell_bohr: s.cell.map(|c| c.map(|r| r.map(|v| v * k))),
                source_text: String::new(),
            };
            crate::write_dmol3(&g).map_err(|e| e.to_string())
        }),
        "fhiaims" => single(all, "fhiaims", |s| {
            let p = positions(s)?;
            let g = crate::FhiaimsGeometry {
                atoms: elements(s)?
                    .into_iter()
                    .zip(p)
                    .map(|(element, q)| crate::FhiaimsAtom {
                        element,
                        coordinates: crate::FhiaimsCoordinates::Cartesian(*q),
                        constraints: [false; 3],
                        initial_charge: None,
                        initial_moment: None,
                    })
                    .collect(),
                lattice_vectors: s
                    .cell
                    .map(|c| {
                        c.iter()
                            .map(|v| crate::FhiaimsLatticeVector {
                                vector_angstrom: *v,
                                constraints: [false; 3],
                            })
                            .collect()
                    })
                    .unwrap_or_default(),
                source_text: String::new(),
            };
            crate::write_fhiaims(&g).map_err(|e| e.to_string())
        }),
        other => match super::extxyz::writer(other)
            .or_else(|| super::dftin::writer(other))
            .or_else(|| super::write_more::writer(other))
        {
            Some(f) => single(all, other, |s| f(s, o)),
            None => super::reports::write(other, all, o)
                .unwrap_or_else(|| Err(format!("no writer for '{other}'"))),
        },
    }
}

fn one_line(text: &str) -> String {
    text.lines().next().unwrap_or("").trim().to_string()
}

fn each(
    all: &[HubStructure],
    f: impl Fn(&HubStructure) -> Result<String, String>,
) -> Result<String, String> {
    let mut out = String::new();
    for (k, s) in all.iter().enumerate() {
        out.push_str(&f(s).map_err(|e| prefix(all.len(), k, e))?);
    }
    Ok(out)
}

fn single(
    all: &[HubStructure],
    id: &str,
    f: impl Fn(&HubStructure) -> Result<String, String>,
) -> Result<String, String> {
    if all.len() > 1 {
        return Err(format!(
            "{} structures given; a {id} file holds one (write each separately, or keep only the last frame)",
            all.len()
        ));
    }
    f(&all[0])
}

fn prefix(total: usize, k: usize, e: String) -> String {
    if total > 1 {
        format!("structure {}: {e}", k + 1)
    } else {
        e
    }
}

/// The graph SMILES are written from: hydrogens that can be implicit are
/// removed when the option asks for it.
pub(super) fn smiles_graph(s: &HubStructure, o: &HubOptions) -> Result<Molecule, String> {
    let m = graph(s, o)?.into_owned();
    let m = if o.smiles_implicit_hydrogens {
        chematic_chem::remove_hydrogens(&m)
    } else {
        m
    };
    // Aromatic SMILES, as Open Babel and RDKit write them. Ring perception
    // on a metal-bridged network (ionic crystals, frameworks) is exponential
    // and such rings cannot be aromatic: those stay Kekulé.
    if metal_network(&m) {
        return Ok(m);
    }
    Ok(chematic_perception::apply_aromaticity(&m))
}

/// Whether bonds to metals close more than a handful of rings.
pub(super) fn metal_network(m: &Molecule) -> bool {
    let metal = |z: u8| {
        !matches!(
            z,
            1..=2 | 5..=10 | 14..=18 | 32..=36 | 51..=54 | 84..=86
        )
    };
    let metal_bonds = m
        .bonds()
        .filter(|(_, b)| {
            [b.atom1, b.atom2]
                .iter()
                .any(|&i| metal(m.atom(i).element.atomic_number()))
        })
        .count();
    metal_bonds > 0 && m.bond_count() as i64 - m.atom_count() as i64 > 16
}

fn smiles(all: &[HubStructure], o: &HubOptions, canonical: bool) -> Result<String, String> {
    let mut out = String::new();
    for (k, s) in all.iter().enumerate() {
        let m = smiles_graph(s, o).map_err(|e| prefix(all.len(), k, e))?;
        let text = super::cx_records::write(s, &m).unwrap_or_else(|| {
            if canonical {
                chematic_smiles::canonical_smiles(&m)
            } else {
                chematic_smiles::write(&m)
            }
        });
        out.push_str(&text);
        let title = one_line(&s.title);
        if !title.is_empty() {
            out.push('\t');
            out.push_str(&title);
        }
        out.push('\n');
    }
    Ok(out)
}

fn sdf(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    for (k, s) in all.iter().enumerate() {
        let m = graph(s, o).map_err(|e| prefix(all.len(), k, e))?;
        let meta = crate::MolMetadata {
            name: one_line(&s.title),
            ..crate::MolMetadata::default()
        };
        // V3000 carries dative bonds and atom maps wider than three digits.
        let needs_v3000 = m
            .bonds()
            .any(|(_, bond)| bond.order == chematic_core::BondOrder::Dative)
            || oversized_v2000_atom_map(&m).is_some();
        // No coordinates: chematic's own drawing, which marks double bonds
        // without declared E/Z "either" so the drawing does not assign one.
        // Graphs needing V3000 take the layout path below.
        if s.positions.is_none() && !needs_v3000 {
            out.push_str(&crate::write_laid_out_mol(&m, &meta).0);
            sdf_tail(&mut out, s);
            continue;
        }
        let (p, flat) = positions_or_layout(s, &m).map_err(|e| prefix(all.len(), k, e))?;
        let block = if needs_v3000 && flat {
            crate::mol3000::write_mol_v3000_with_file_coords(&m, &meta, &tuples2(&p))
        } else if needs_v3000 {
            crate::write_mol_v3000_with_conformer(&m, &meta, &coords3d(&p))
        } else if flat {
            crate::write_mol_with_coords(&m, &meta, &tuples2(&p))
        } else {
            crate::write_mol_with_conformer(&m, &meta, &coords3d(&p))
        };
        out.push_str(&block);
        sdf_tail(&mut out, s);
    }
    Ok(out)
}

/// `m` drawn as ChemDraw draws it: wedges from the stereocentres (not
/// SMILES bond directions), Kekulé rings (Open Babel's CDX reader loses
/// hydrogens on aromatic bonds) and hydrogen counts on labelled atoms.
///
/// A 3D conformer is not projected onto the page: its XY shadow can stack
/// a stereocentre's neighbours until no wedge reads unambiguously, so 3D
/// input is laid out as a fresh 2D drawing instead.
fn chemdraw(s: &HubStructure, m: &Molecule) -> Result<(Molecule, Vec<(f64, f64)>), String> {
    let is_3d = !s.two_dimensional
        && s.positions
            .as_ref()
            .is_some_and(|p| p.iter().any(|q| q[2] != 0.0));
    let (mut m, p) = if is_3d {
        Ok(crate::stereo_depiction::drawn(m, None))
    } else {
        drawing(s, m)
    }?;
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let labelled: Vec<_> = m
        .atoms()
        .filter(|(_, a)| a.element != chematic_core::Element::C && !a.wildcard)
        .filter(|(_, a)| a.hydrogen_count.is_none())
        .map(|(i, _)| i)
        .collect();
    for i in labelled {
        let h = m.implicit_hydrogen_count(i);
        m.set_hydrogen_count(i, Some(h));
    }
    Ok((m, p))
}

/// `m` drawn for a 2D format: wedges from the stereocentres, and with no
/// coordinates chematic's layout with undeclared double bonds unspecified.
pub(super) fn drawing(
    s: &HubStructure,
    m: &chematic_core::Molecule,
) -> Result<(chematic_core::Molecule, Vec<(f64, f64)>), String> {
    let given = match &s.positions {
        Some(_) => Some(tuples2(positions(s)?)),
        None => None,
    };
    Ok(crate::stereo_depiction::drawn(m, given.as_deref()))
}

fn sdf_tail(out: &mut String, s: &HubStructure) {
    for (key, value) in &s.properties {
        if super::cx_records::is_private(key) {
            continue;
        }
        let _ = write!(out, "> <{key}>\n{value}\n\n");
    }
    out.push_str("$$$$\n");
}

fn pdb(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    let models = all.len() > 1;
    if all.len() > 9_999 {
        return Err("PDB MODEL numbers cannot exceed 9999".into());
    }
    for (k, s) in all.iter().enumerate() {
        let p = positions(s).map_err(|e| prefix(all.len(), k, e))?;
        validate_pdb_fields(s, p).map_err(|e| prefix(all.len(), k, e))?;
        let m = graph(s, o).map_err(|e| prefix(all.len(), k, e))?;
        validate_pdb_graph(s, &m, p).map_err(|e| prefix(all.len(), k, e))?;
        if models {
            let _ = writeln!(out, "MODEL     {:>4}", k + 1);
        } else if !s.title.trim().is_empty() {
            let _ = writeln!(out, "COMPND    {}", one_line(&s.title));
        }
        pdb_atoms(&mut out, s, &m, p);
        let kekule = chematic_core::kekulize(&m)
            .map_err(|e| prefix(all.len(), k, format!("PDB aromatic bonds: {e}")))?;
        conect(&mut out, &m, &kekule).map_err(|e| prefix(all.len(), k, e))?;
        if models {
            out.push_str("ENDMDL\n");
        }
    }
    out.push_str("END\n");
    Ok(out)
}

/// Refuse values that would spill into another fixed-width PDB column.
fn validate_pdb_fields(s: &HubStructure, p: &[[f64; 3]]) -> Result<(), String> {
    if p.len() > 99_999 {
        return Err("PDB atom serial numbers cannot exceed 99999".into());
    }
    for (i, xyz) in p.iter().enumerate() {
        for value in xyz {
            if !value.is_finite() || format!("{value:.3}").len() > 8 {
                return Err(format!(
                    "atom {} has a coordinate outside the PDB 8.3 field",
                    i + 1
                ));
            }
        }
    }
    if let Some(residues) = &s.residues {
        if residues.len() != p.len() {
            return Err(format!(
                "{} residue entries for {} atoms",
                residues.len(),
                p.len()
            ));
        }
        for (i, residue) in residues.iter().enumerate() {
            for (name, value, width) in [
                ("atom name", residue.atom_name.as_str(), 4),
                ("residue name", residue.residue_name.as_str(), 3),
                ("chain identifier", residue.chain.as_str(), 1),
            ] {
                if value.len() > width || !value.bytes().all(|c| (b' '..=b'~').contains(&c)) {
                    return Err(format!("atom {} has an invalid PDB {name}", i + 1));
                }
            }
            if format!("{}", residue.residue_number).len() > 4 {
                return Err(format!(
                    "atom {} has a residue number outside the PDB field",
                    i + 1
                ));
            }
        }
    }
    Ok(())
}

fn validate_pdb_graph(s: &HubStructure, m: &Molecule, p: &[[f64; 3]]) -> Result<(), String> {
    if m.atom_count() != p.len() {
        return Err(format!(
            "{} graph atoms for {} coordinates",
            m.atom_count(),
            p.len()
        ));
    }
    for (i, (_, atom)) in m.atoms().enumerate() {
        let z = if atom.wildcard {
            0
        } else {
            atom.element.atomic_number()
        };
        if s.atomic_numbers[i] != z {
            return Err(format!(
                "atom {} element differs between graph and structure",
                i + 1
            ));
        }
        if !(-9..=9).contains(&atom.charge) {
            return Err(format!(
                "atom {} charge does not fit the PDB charge field",
                i + 1
            ));
        }
    }
    Ok(())
}

/// ATOM/HETATM records: residue names and atom names from the source when
/// it has them, else `HETATM` lines of one `UNL` residue named by element.
fn pdb_atoms(out: &mut String, s: &HubStructure, m: &Molecule, p: &[[f64; 3]]) {
    let residues = s.residues.as_ref().filter(|r| r.len() == p.len());
    for (i, (_, atom)) in m.atoms().enumerate() {
        let symbol = if atom.wildcard {
            "Du"
        } else {
            atom.element.symbol()
        };
        let (record, name, res, chain, number) = match residues {
            Some(r) => {
                let a = &r[i];
                (
                    if a.hetero { "HETATM" } else { "ATOM  " },
                    a.atom_name.clone(),
                    a.residue_name.clone(),
                    a.chain.clone(),
                    a.residue_number,
                )
            }
            None => (
                "HETATM",
                if symbol.len() == 1 {
                    format!(" {symbol:<3}")
                } else {
                    format!("{symbol:<4}")
                },
                "UNL".to_string(),
                String::new(),
                1,
            ),
        };
        let name: String = format!("{name:<4}").chars().take(4).collect();
        let chain = chain.chars().next().unwrap_or(' ');
        let charge = match atom.charge {
            0 => String::new(),
            c if c > 0 => format!("{c}+"),
            c => format!("{}-", -c),
        };
        let q = p[i];
        let _ = writeln!(
            out,
            "{record}{:>5} {name} {res:>3} {chain}{number:>4}    {:>8.3}{:>8.3}{:>8.3}  1.00  0.00          {:>2}{charge:<2}",
            i + 1,
            q[0],
            q[1],
            q[2],
            symbol.to_ascii_uppercase(),
        );
    }
}

/// CONECT records (up to four partners per line; a double bond is listed
/// twice, as Open Babel does).
fn conect(
    out: &mut String,
    m: &Molecule,
    kekule: &chematic_core::KekuleResult,
) -> Result<(), String> {
    let n = m.atom_count();
    let mut partners: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (idx, b) in m.bonds() {
        let (a, c) = (b.atom1.0 as usize, b.atom2.0 as usize);
        let times = match kekule.get(&idx).copied().unwrap_or(b.order) {
            chematic_core::BondOrder::Double => 2,
            chematic_core::BondOrder::Triple => 3,
            chematic_core::BondOrder::Quadruple => 4,
            chematic_core::BondOrder::Single
            | chematic_core::BondOrder::Up
            | chematic_core::BondOrder::Down => 1,
            order => {
                return Err(format!(
                    "PDB CONECT cannot represent {order:?} bond between atoms {} and {}",
                    a + 1,
                    c + 1
                ));
            }
        };
        for _ in 0..times {
            partners[a].push(c);
            partners[c].push(a);
        }
    }
    for (i, list) in partners.iter_mut().enumerate() {
        list.sort_unstable();
        for chunk in list.chunks(4) {
            let _ = write!(out, "CONECT{:>5}", i + 1);
            for j in chunk {
                let _ = write!(out, "{:>5}", j + 1);
            }
            out.push('\n');
        }
    }
    Ok(())
}

/// Hub CML: Kekulé bonds, as Open Babel writes CML (its reader takes order
/// "A" with hydrogenCount as radicals); stereo as parities, and wedges on a
/// drawing.
fn cml(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let name = (!s.title.is_empty()).then_some(s.title.as_str());
    if let Some(p) = s.positions.as_ref().filter(|_| !s.two_dimensional) {
        let xyz = tuples3(p);
        return Ok(crate::cml::write_cml_stereo(
            &m,
            None,
            Some(&xyz),
            name,
            Some(&m),
        ));
    }
    if s.positions.is_none() {
        // No coordinates, as Open Babel writes SMILES input: a
        // laid-out drawing would fix every undeclared double bond's
        // E/Z for the reader. Stereo goes as parities.
        return Ok(crate::cml::write_cml_stereo(&m, None, None, name, Some(&m)));
    }
    let (d, xy) = drawing(s, &m)?;
    Ok(crate::cml::write_cml_stereo(
        &m,
        Some(&xy),
        None,
        name,
        Some(&d),
    ))
}

/// Atom maps as Marvin's `mrvMap` attribute: CML has none of its own, and
/// the hub's CML reader takes it back.
fn with_atom_maps(m: &Molecule, cml: String) -> String {
    let mut out = cml;
    for (i, a) in m.atoms() {
        if let Some(map) = a.atom_map {
            let id = format!("<atom id=\"a{}\" ", i.0 + 1);
            out = out.replacen(&id, &format!("{id}mrvMap=\"{map}\" "), 1);
        }
    }
    out
}
