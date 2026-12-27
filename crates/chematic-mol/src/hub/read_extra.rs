//! Hub readers for formats whose chematic modules hold richer records:
//! cube, LAMMPS data, DL_POLY HISTORY, MDFF, ORCA and DALTON inputs, SHELX,
//! PubChem JSON/XML, PCModel and FASTA.

use chematic_core::{BondOrder, Element};

use super::graph::{arrays, graph_by_parts};
use super::read::{coordinate_structure, element_from_label, select};
use super::read_more::with_graph;
use super::{HubOptions, HubStructure};

const BOHR: f64 = 0.529_177_210_903;

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "cube" => cube(text),
        "lmpdat" => lammps(text),
        "history" => history(text, o),
        "mdff" => mdff(text),
        "orcainp" => orca_input(text),
        "dalmol" => dalton(text),
        "ins" => shelx(text, o),
        // Open Babel writes `atoms.aids` where PubChem has `atoms.aid`.
        "pcjson" => pubchem_json(text)
            .or_else(|e| pubchem_json(&text.replace("\"aids\"", "\"aid\"")).map_err(|_| e)),
        "pc" => pubchem_xml(text),
        "pcm" => pcmodel(text),
        "fasta" => fasta(text),
        "gzmat" => zmatrix(text),
        _ => return super::misc::read(id, text, o),
    })
}

fn err(e: impl ToString) -> String {
    e.to_string()
}

fn cube(text: &str) -> Result<Vec<HubStructure>, String> {
    let g = crate::parse_cube(text).map_err(err)?;
    let k = match g.units {
        crate::GridUnits::Bohr => BOHR,
        crate::GridUnits::Angstrom => 1.0,
    };
    let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
    let pos = g.atoms.iter().map(|a| a.position.map(|x| x * k)).collect();
    Ok(vec![HubStructure::from_atoms(&elements, pos, "")])
}

/// Element of a LAMMPS atom type: the `# C` comment of its `Masses` line
/// when present, else the element whose standard mass is nearest.
pub(super) fn lammps_element(mass: f64, comment: Option<&str>) -> Option<Element> {
    if let Some(e) = comment.and_then(|c| element_from_label(c.trim())) {
        return Some(e);
    }
    (1..=118u8)
        .filter_map(Element::from_atomic_number)
        .map(|e| (e, (e.atomic_mass() - mass).abs()))
        .filter(|&(_, d)| d < 0.6)
        .min_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(e, _)| e)
}

fn lammps(text: &str) -> Result<Vec<HubStructure>, String> {
    // The `Atoms # style` comment names the style; Open Babel writes `full`
    // without the comment.
    let style = text
        .lines()
        .find_map(|l| l.trim().strip_prefix("Atoms"))
        .and_then(|r| r.split('#').nth(1))
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let style = match style {
        Some("atomic") => crate::LammpsAtomStyle::Atomic,
        Some("charge") => crate::LammpsAtomStyle::Charge,
        Some("molecular") => crate::LammpsAtomStyle::Molecular,
        _ => crate::LammpsAtomStyle::Full,
    };
    let d = crate::parse_lammps_data(text, style).map_err(err)?;
    let comments: std::collections::HashMap<i64, &str> = text
        .lines()
        .skip_while(|l| l.trim() != "Masses")
        .skip(1)
        .take_while(|l| !l.trim().chars().next().is_some_and(char::is_alphabetic))
        .filter_map(|l| {
            let (data, comment) = l.split_once('#')?;
            Some((data.split_whitespace().next()?.parse().ok()?, comment))
        })
        .collect();
    let mut elements = Vec::with_capacity(d.atoms.len());
    for a in &d.atoms {
        let mass = d
            .masses
            .iter()
            .find(|m| m.atom_type == a.atom_type)
            .ok_or_else(|| format!("atom type {} has no mass", a.atom_type))?;
        let e = lammps_element(mass.mass, comments.get(&a.atom_type).copied())
            .ok_or_else(|| format!("atom type {} names no element", a.atom_type))?;
        elements.push(e);
    }
    let pos = d.atoms.iter().map(|a| [a.x, a.y, a.z]).collect();
    let mut s = HubStructure::from_atoms(&elements, pos, "");
    let b = &d.simulation_box;
    let [xy, xz, yz] = b.tilt.unwrap_or([0.0; 3]);
    s.cell = Some([
        [b.hi[0] - b.lo[0], 0.0, 0.0],
        [xy, b.hi[1] - b.lo[1], 0.0],
        [xz, yz, b.hi[2] - b.lo[2]],
    ]);
    s.partial_charges = d.atoms.iter().map(|a| a.charge).collect();
    Ok(vec![s])
}

fn history(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let h = crate::parse_dlpoly_history(text).map_err(err)?;
    let mut out = Vec::with_capacity(h.frames.len());
    for f in &h.frames {
        let elements = f
            .atoms
            .iter()
            .map(|a| {
                let letters: String = a
                    .name
                    .chars()
                    .take_while(char::is_ascii_alphabetic)
                    .collect();
                element_from_label(&letters)
                    .ok_or_else(|| format!("atom {:?} names no element", a.name))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let pos = f.atoms.iter().map(|a| a.position).collect();
        let mut s = HubStructure::from_atoms(&elements, pos, h.title.trim());
        s.cell = f.cell_vectors;
        s.partial_charges = Some(f.atoms.iter().map(|a| a.charge).collect());
        out.push(s);
    }
    Ok(select(out, o))
}

fn mdff(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_mdff(text)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            r.types
                .get(a.type_index)
                .and_then(|&z| Element::from_atomic_number(z))
                .ok_or_else(|| format!("type {} names no element", a.type_index))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = r
        .atoms
        .iter()
        .map(|a| {
            if r.fractional {
                let f = a.position;
                [0, 1, 2].map(|k| (0..3).map(|i| f[i] * r.cell[i][k]).sum())
            } else {
                a.position
            }
        })
        .collect();
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.cell = Some(r.cell);
    Ok(vec![s])
}

fn orca_input(text: &str) -> Result<Vec<HubStructure>, String> {
    let (m, c, charge, multiplicity) = crate::parse_orca_input(text)
        .map_err(err)?
        .coords
        .and_then(|c| c.to_molecule())
        .ok_or("no Cartesian geometry (* xyz block) in the input")?;
    let mut s = coordinate_structure(&m, arrays(&c), "");
    s.charge = Some(charge);
    s.multiplicity = Some(multiplicity);
    Ok(vec![s])
}

fn dalton(text: &str) -> Result<Vec<HubStructure>, String> {
    let d = crate::parse_dalton_input(text)?;
    let k = if d.angstrom { 1.0 } else { BOHR };
    let mut elements = Vec::new();
    let mut pos = Vec::new();
    for t in &d.atom_types {
        let e = Element::from_atomic_number(t.atomic_number)
            .ok_or_else(|| format!("charge {} names no element", t.atomic_number))?;
        for a in &t.atoms {
            elements.push(e);
            pos.push(a.position.map(|x| x * k));
        }
    }
    let mut s = HubStructure::from_atoms(&elements, pos, d.title.trim());
    s.charge = Some(d.charge);
    Ok(vec![s])
}

fn shelx(text: &str, options: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let d = crate::parse_shelx(text).map_err(err)?;
    let g = d.geometry().map_err(err)?;
    let mut s = HubStructure::from_atoms(&g.elements, g.positions, d.title.unwrap_or_default());
    s.cell = Some(g.lattice);
    let parts: Vec<i32> = d.atoms.iter().map(|a| a.part).collect();
    if options.perceive_bonds && has_alternative_parts(&parts) {
        s.molecule = Some(graph_by_parts(&s, &parts, options.bond_tolerance));
    }
    Ok(vec![s])
}

/// Whether two atoms lie in different non-zero `PART`s, which are
/// alternative positions of one group and never bonded to each other.
fn has_alternative_parts(parts: &[i32]) -> bool {
    let mut nonzero = parts.iter().filter(|&&p| p != 0);
    nonzero
        .next()
        .is_some_and(|first| nonzero.any(|p| p != first))
}

fn pubchem(c: &crate::PubchemCompound) -> Result<HubStructure, String> {
    let m = c.to_molecule().map_err(err)?;
    let title = c.cid.map(|v| v.to_string()).unwrap_or_default();
    // Prefer a 3D conformer; a 2D one is a drawing.
    let conf = c
        .conformers
        .iter()
        .find(|k| !k.two_d)
        .or_else(|| c.conformers.first())
        .filter(|k| k.positions.len() == m.atom_count());
    let mut s = HubStructure::from_molecule(m, conf.map(|k| k.positions.clone()), title);
    s.two_dimensional = conf.is_some_and(|k| k.two_d);
    s.charge = c.total_charge.map(|q| q as i32);
    Ok(s)
}

fn pubchem_json(text: &str) -> Result<Vec<HubStructure>, String> {
    crate::parse_pubchem_json(text)
        .map_err(err)?
        .iter()
        .map(pubchem)
        .collect()
}

fn pubchem_xml(text: &str) -> Result<Vec<HubStructure>, String> {
    crate::parse_pubchem_xml(text)?
        .compounds
        .into_iter()
        .map(|c| {
            pubchem(&crate::PubchemCompound {
                cid: c.cid,
                atoms: c.atoms,
                bonds: c.bonds,
                total_charge: c.total_charge,
                conformers: c
                    .conformers
                    .into_iter()
                    .map(|k| crate::PubchemConformer {
                        two_d: k.two_d,
                        positions: k.positions,
                    })
                    .collect(),
                source: serde_json::Value::Null,
            })
        })
        .collect()
}

fn pcmodel(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_pcmodel(text)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            mmx_element(a.atom_type)
                .ok_or_else(|| format!("MMX type {} names no element", a.atom_type))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut bonds = Vec::new();
    for (i, a) in r.atoms.iter().enumerate() {
        for b in &a.bonds {
            let j = b.atom as usize - 1;
            if j > i {
                let order = match b.order {
                    2 => BondOrder::Double,
                    3 => BondOrder::Triple,
                    _ => BondOrder::Single,
                };
                bonds.push((i, j, order));
            }
        }
    }
    let pos = r.atoms.iter().map(|a| a.position).collect();
    let mut s = with_graph(&elements, pos, r.title.trim(), Some(bonds))?;
    s.partial_charges = Some(r.atoms.iter().map(|a| a.partial_charge).collect());
    Ok(vec![s])
}

/// Element of a PCModel MMX atom type (the MM2 numbering for common types).
pub(super) fn mmx_element(t: u32) -> Option<Element> {
    Some(match t {
        1..=4 | 22 | 29 | 30 | 40 | 48 | 49 | 50 | 56 | 57 | 58 => Element::C,
        5 | 21 | 23 | 24 | 28 | 36 | 44 | 45 | 70 | 73 => Element::H,
        6 | 7 | 41 | 42 | 47 | 66 | 77 | 78 | 79 | 80 | 81 | 82 => Element::O,
        8..=10 | 37 | 39 | 43 | 46 | 55 | 61 | 64 | 65 | 72 | 76 => Element::N,
        11 => Element::F,
        12 => Element::CL,
        13 => Element::BR,
        14 => Element::I,
        15..=18 | 38 | 74 | 75 => Element::S,
        19 => Element::SI,
        25 | 60 => Element::P,
        26 => Element::B,
        _ => return None,
    })
}

fn fasta(text: &str) -> Result<Vec<HubStructure>, String> {
    let docs =
        crate::read_annotated_fasta(text, crate::SequenceFlavor::default(), 0).map_err(err)?;
    Ok(docs
        .into_iter()
        .map(|d| {
            let title = d
                .properties()
                .iter()
                .find(|(k, _)| k == "_Name")
                .map(|(_, v)| v.clone())
                .unwrap_or_default();
            let prop = |i: usize, key: &str| {
                d.atom_property(chematic_core::AtomIdx(i as u32), key)
                    .unwrap_or_default()
                    .to_string()
            };
            let residues = (0..d.molecule().atom_count())
                .map(|i| super::HubResidueAtom {
                    atom_name: prop(i, crate::fasta::ATOM_NAME_PROPERTY),
                    residue_name: prop(i, crate::fasta::RESIDUE_NAME_PROPERTY),
                    residue_number: prop(i, crate::fasta::RESIDUE_NUMBER_PROPERTY)
                        .parse()
                        .unwrap_or(1),
                    chain: prop(i, crate::fasta::CHAIN_ID_PROPERTY),
                    hetero: false,
                })
                .collect();
            let mut s = HubStructure::from_molecule(d.into_molecule(), None, title);
            s.residues = Some(residues);
            s
        })
        .collect())
}

/// `name= value` / `name value` definitions after the Z-matrix rows.
fn zmatrix_variables(lines: &[&str]) -> std::collections::HashMap<String, f64> {
    let mut vars = std::collections::HashMap::new();
    for l in lines {
        let f: Vec<&str> = l
            .split(|c: char| c.is_whitespace() || c == '=')
            .filter(|v| !v.is_empty())
            .collect();
        if let [name, value, ..] = f[..]
            && let Ok(v) = value.parse::<f64>()
        {
            vars.insert(name.to_string(), v);
        }
    }
    vars
}

/// Gaussian Z-matrix input: rows `El [ref dist [ref angle [ref torsion]]]`
/// after the charge/multiplicity line, values as numbers or as variables
/// defined after the rows (`name= value` or `name value`).
pub(super) fn zmatrix(text: &str) -> Result<Vec<HubStructure>, String> {
    let lines: Vec<&str> = text.lines().collect();
    // Charge/multiplicity: the first line of exactly two integers after the
    // route (`#`) section and title.
    let start = lines
        .iter()
        .position(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            f.len() == 2 && f.iter().all(|v| v.parse::<i32>().is_ok())
        })
        .ok_or("no charge and multiplicity line")?;
    let cm: Vec<i32> = lines[start]
        .split_whitespace()
        .map(|v| v.parse().unwrap_or(0))
        .collect();
    let mut rows: Vec<(String, Vec<String>)> = Vec::new();
    let mut k = start + 1;
    while k < lines.len() {
        let t = lines[k].trim();
        if t.is_empty() || t.to_ascii_lowercase().starts_with("variables") {
            break;
        }
        let f: Vec<String> = t
            .split(|c: char| c.is_whitespace() || c == ',')
            .filter(|v| !v.is_empty())
            .map(str::to_string)
            .collect();
        rows.push((f[0].clone(), f[1..].to_vec()));
        k += 1;
    }
    let vars = zmatrix_variables(&lines[k..]);
    let labels: Vec<&str> = rows.iter().map(|(l, _)| l.as_str()).collect();
    let mut zrows = Vec::with_capacity(rows.len());
    for (i, (label, f)) in rows.iter().enumerate() {
        let letters: String = label
            .chars()
            .take_while(char::is_ascii_alphabetic)
            .collect();
        let element = element_from_label(&letters)
            .ok_or_else(|| format!("row {}: {label:?} names no element", i + 1))?;
        if f.len() != 2 * i.min(3) {
            return Err(format!("row {}: expected {} fields", i + 1, 2 * i.min(3)));
        }
        let mut references = Vec::new();
        let mut values = Vec::new();
        for pair in f.chunks(2) {
            let r = pair[0]
                .parse::<usize>()
                .ok()
                .and_then(|r| r.checked_sub(1))
                .or_else(|| labels[..i].iter().position(|l| *l == pair[0]))
                .ok_or_else(|| format!("row {}: unknown reference {:?}", i + 1, pair[0]))?;
            let (sign, name) = match pair[1].strip_prefix('-') {
                Some(n) if n.parse::<f64>().is_err() => (-1.0, n),
                _ => (1.0, pair[1].as_str()),
            };
            let v = name
                .parse::<f64>()
                .ok()
                .or_else(|| vars.get(name).copied())
                .ok_or_else(|| format!("row {}: undefined variable {name:?}", i + 1))?;
            references.push(r);
            // Open Babel writes torsions in [0, 360).
            let v = sign * v;
            values.push(if values.len() == 2 && v > 180.0 {
                v - 360.0
            } else {
                v
            });
        }
        zrows.push(crate::ZMatrixRow {
            element,
            references,
            values,
        });
    }
    let pos = crate::zmatrix_to_cartesian(&zrows).map_err(err)?;
    let elements: Vec<Element> = zrows.iter().map(|r| r.element).collect();
    let mut s = HubStructure::from_atoms(&elements, pos, "");
    s.charge = cm.first().copied();
    s.multiplicity = cm.get(1).map(|&m| m.max(1) as u32);
    Ok(vec![s])
}
