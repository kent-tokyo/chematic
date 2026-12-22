//! Older program formats Open Babel writes: CAChe MolStruct (`cac`), XED
//! (`xed`), Fenske-Hall Z-matrices (`fh`), MSMS sphere input (`msms`) and
//! Culgi object files (`cof`, read and write).

use std::fmt::Write as _;

use chematic_core::{BondOrder, Element, Molecule};

use super::graph::{graph, positions_or_layout};
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

/// Every structure in turn, as Open Babel writes these formats; `None`
/// when `id` is not one of them.
pub(super) fn write(
    id: &str,
    all: &[HubStructure],
    o: &HubOptions,
) -> Option<Result<String, String>> {
    let f: Writer = match id {
        "cac" => write_cac,
        "cof" => write_cof,
        "fh" => write_fh,
        "msms" => write_msms,
        "xed" => write_xed,
        _ => return super::surface::write(id, all, o),
    };
    Some(all.iter().map(|s| f(s, o)).collect())
}

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "cof").then(|| read_cof(text))
}

/// C's `%g`: six significant digits, trailing zeros dropped.
pub(super) fn g6(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return if x.is_finite() {
            "0".into()
        } else {
            x.to_string()
        };
    }
    let exp = x.abs().log10().floor() as i32;
    if !(-4..6).contains(&exp) {
        let s = format!("{x:.5e}");
        let (mantissa, e) = s.split_once('e').unwrap_or((&s, "0"));
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        let e: i32 = e.parse().unwrap_or(0);
        let sign = if e < 0 { '-' } else { '+' };
        return format!("{mantissa}e{sign}{:02}", e.abs());
    }
    let s = format!("{x:.*}", (5 - exp).max(0) as usize);
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

/// Graph and coordinates (laid out in 2D when the source has none), with
/// Kekulé bonds.
fn kekule(s: &HubStructure, o: &HubOptions) -> Result<(Molecule, Vec<[f64; 3]>), String> {
    let mut m = graph(s, o)?.into_owned();
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let p = match &s.positions {
        Some(p) => p.clone(),
        None => positions_or_layout(s, &m)?.0,
    };
    Ok((m, p))
}

fn order_number(o: BondOrder) -> u8 {
    match o {
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        _ => 1,
    }
}

// ---------------------------------------------------------------- CAChe

const CAC_HEADER: &str = "molstruct88_Apr_30_1993_11:02:29 <molecule> 0x1d00
Written by Molecular Editor on <date>
Using data dictionary         9/9/93  4:47 AM
Version 6
local_transform
0.100000 0.000000 0.000000 0.000000
0.000000 0.100000 0.000000 0.000000
0.000000 0.000000 0.100000 0.000000
0.000000 0.000000 0.000000 1.000000
object_class atom
property xyz_coordinates MoleculeEditor angstrom 6 3 FLOAT
property anum MoleculeEditor unit 0 1 INTEGER
property sym MoleculeEditor noUnit 0 2 STRING
property chrg MoleculeEditor charge_au 0 1 INTEGER
property rflag MoleculeEditor noUnit 0 1 HEX
ID xyz_coordinates             anum sym\tchrg rflag
";

const CAC_BONDS: &str = "property_flags:
object_class bond
property rflag MoleculeEditor noUnit 0 1 HEX
property type MoleculeEditor noUnit 0 1 NAME
property bond_order MoleculeEditor noUnit 4 1 FLOAT
ID rflag type bond_order
";

const CAC_CONNECTORS: &str = "property_flags:
object_class connector
property dflag MoleculeEditor noUnit 0 1 HEX
property objCls1 MoleculeEditor noUnit 0 1 NAME
property objCls2 MoleculeEditor noUnit 0 1 NAME
property objID1 MoleculeEditor noUnit 0 1 INTEGER
property objID2 MoleculeEditor noUnit 0 1 INTEGER
ID dflag objCls1 objCls2 objID1 objID2
";

/// CAChe MolStruct: atoms, Kekulé bonds by name, and the two connectors
/// that tie each bond to its atoms.
fn write_cac(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (m, p) = kekule(s, o)?;
    let mut out = String::from(CAC_HEADER);
    for (a, atom) in m.atoms() {
        let q = p[a.0 as usize];
        let _ = writeln!(
            out,
            "{:>3} {:>10.6} {:>10.6} {:>10.6} {:>2} {:>2} {:>2} 0x7052",
            a.0 + 1,
            q[0],
            q[1],
            q[2],
            atom.element.atomic_number(),
            atom.element.symbol(),
            atom.charge
        );
    }
    out.push_str(CAC_BONDS);
    for (b, bond) in m.bonds() {
        let name =
            ["single", "double", "triple", "quadruple"][order_number(bond.order) as usize - 1];
        let _ = writeln!(out, "{:>3} 0x7005 {name}", b.0 + 1);
    }
    out.push_str(CAC_CONNECTORS);
    for (b, bond) in m.bonds() {
        let k = 2 * b.0 + 1;
        let _ = writeln!(
            out,
            "{k:>3} 0xa1 atom bond {} {}",
            bond.atom1.0 + 1,
            b.0 + 1
        );
        let _ = writeln!(
            out,
            "{:>3} 0xa1 atom bond {} {}",
            k + 1,
            bond.atom2.0 + 1,
            b.0 + 1
        );
    }
    out.push_str("property_flags:\n");
    Ok(out)
}

// ---------------------------------------------------------------- XED

/// The XED force-field type of an Open Babel atom type; 0 when it has
/// none.
pub(super) fn xed_type(t: &str) -> u8 {
    match t {
        "C3" => 1,
        "C2" | "C-" | "Cac" | "C+" => 2,
        "Car" => 3,
        "C1" => 4,
        "Ng+" | "N3+" | "N4" => 5,
        "N3" | "Nox" => 6,
        "N2" | "Ntr" | "Nar" | "Nam" => 8,
        "Npl" => 9,
        "O3" => 10,
        "O2" => 11,
        "S3" | "S3+" | "Sac" | "So2" | "Sox" => 12,
        "S2" => 13,
        "P3" | "P3+" | "Pac" => 14,
        "H" | "HO" => 15,
        "F" => 16,
        "Cl" => 17,
        "Br" => 18,
        "I" => 19,
        "Li" | "Na" | "Al" | "Si" | "K" | "Ca" | "V" | "Mn" | "Fe" | "Ni" | "Cu" | "Zn" | "Ge"
        | "Se" | "Pd" | "Sn" | "Te" | "W" | "Pt" | "Pb" | "B" | "B2" | "B3" => 20,
        "N1" => 23,
        "O-" | "O.co2" => 26,
        _ => 0,
    }
}

/// XED: counts, bond pairs ten numbers to a line, then atoms with their
/// XED types and partial charges.
fn write_xed(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (m, p) = kekule(s, o)?;
    let types = super::ob_types::types(&m);
    let mut out = format!(
        "{:>10.3}{:>10}{:>10}\nFile conversion by Open Babel\n",
        0.0,
        m.atom_count(),
        m.bond_count()
    );
    let ends: Vec<u32> = m
        .bonds()
        .flat_map(|(_, b)| [b.atom1.0 + 1, b.atom2.0 + 1])
        .collect();
    for line in ends.chunks(10) {
        for v in line {
            let _ = write!(out, "{v:>8}");
        }
        out.push('\n');
    }
    for (a, atom) in m.atoms() {
        let k = a.0 as usize;
        let q = p[k];
        let charge = s
            .partial_charges
            .as_ref()
            .and_then(|c| c.get(k))
            .copied()
            .unwrap_or(0.0);
        let _ = writeln!(
            out,
            "{:>6}{:>15.6}{:>15.6}{:>15.6}{:>6}{charge:>12.4}",
            atom.element.atomic_number(),
            q[0],
            q[1],
            q[2],
            xed_type(&types[k])
        );
    }
    out.push_str("    1         0.0000    0         0.0000\n");
    Ok(out)
}

// ---------------------------------------------------------------- Fenske-Hall

/// Fenske-Hall Z-matrix: a blank line, the atom count, then each atom
/// with its bond, angle and torsion references (torsions 0-360°).
fn write_fh(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let rows = super::write_extra::zmatrix_rows(s, o)?;
    let mut out = format!("\n{}\n", rows.len());
    for (i, row) in rows.iter().enumerate() {
        let _ = write!(out, "{:<2}", row.element.symbol());
        match row.references.as_slice() {
            [] => {
                let _ = write!(out, "{:>3}", i + 1);
            }
            refs => {
                for (k, (&r, &v)) in refs.iter().zip(&row.values).enumerate() {
                    let _ = match k {
                        0 => write!(out, "{:>3}{v:>6.3}", r + 1),
                        1 => write!(out, "{:>3}{v:>8.3}", r + 1),
                        _ => write!(out, "{:>3}{:>6.1}", r + 1, v.rem_euclid(360.0)),
                    };
                }
            }
        }
        out.push('\n');
    }
    Ok(out)
}

// ---------------------------------------------------------------- MSMS

/// MSMS input: `x y z radius` per atom, van der Waals radii (hydrogen
/// 1.1 Å as MSMS and Open Babel use).
fn write_msms(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (m, p) = kekule(s, o)?;
    let mut out = String::new();
    for (a, atom) in m.atoms() {
        let q = p[a.0 as usize];
        let r = if atom.element == Element::H {
            1.1
        } else {
            f64::from(atom.element.vdw_radius())
        };
        let r = (r * 1000.0).round() / 1000.0;
        let _ = writeln!(out, "{}\t{}\t{}\t{}", g6(q[0]), g6(q[1]), g6(q[2]), g6(r));
    }
    Ok(out)
}

// ---------------------------------------------------------------- Culgi

const COF_HEADER: &str = "@CulgiVersion: 10.0.0
# Culgi Object File
# Generated by Open Babel

moleculekeys
\tname
\tid
end_moleculekeys

atomkeys
\tindex
\tname
\telement_type
\tforce_field_type
\tcharge
\tfixed
\tx
\ty
\tz
\tvelocity_x
\tvelocity_y
\tvelocity_z
\tvelocity_const_x
\tvelocity_const_y
\tvelocity_const_z
end_atomkeys

bondkeys
\tatom1_index
\tatom2_index
\tbond_order
end_bondkeys

";

/// Culgi object file: atoms named by element and running count, with
/// partial charges (Gasteiger when the source has none), and bond orders
/// (1.5 for perceived aromatic bonds).
fn write_cof(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?.into_owned();
    let m = if super::write::metal_network(&m) {
        m
    } else {
        chematic_perception::apply_aromaticity(&m)
    };
    let p = match &s.positions {
        Some(p) => p.clone(),
        None => positions_or_layout(s, &m)?.0,
    };
    let charges = match &s.partial_charges {
        Some(c) if c.len() == m.atom_count() => c.clone(),
        _ => chematic_chem::gasteiger_charges(&m),
    };
    let mut out = String::from(COF_HEADER);
    let charged: Vec<(usize, i8)> = m
        .atoms()
        .filter(|(_, a)| a.charge != 0)
        .map(|(a, atom)| (a.0 as usize, atom.charge))
        .collect();
    if !charged.is_empty() {
        out.push_str("formalqkeys\n\tatom_index\n\tformal_charge\nend_formalqkeys\n\n");
    }
    let _ = writeln!(out, "molecule\t{}\t0", first_line(&s.title));
    let mut seen = std::collections::HashMap::new();
    for (a, atom) in m.atoms() {
        let k = a.0 as usize;
        let symbol = atom.element.symbol();
        let n = seen.entry(symbol).or_insert(0);
        *n += 1;
        let q = p[k];
        let _ = writeln!(
            out,
            "atom\t{k}\t{symbol}{n}\t{symbol}\tX\t{}\t0\t{}\t{}\t{}\t0.00000\t0.00000\t0.00000\t0\t0\t0",
            g6(charges[k]),
            g6(q[0]),
            g6(q[1]),
            g6(q[2])
        );
    }
    // Kekulé orders where 1.5 would lose an aromatic atom's H (pyrrole).
    let kekule = crate::mol2000::kekule_orders_for_writing(&m);
    for (idx, bond) in m.bonds() {
        let written = kekule.as_ref().and_then(|k| k.get(&idx).copied());
        let order = match written.unwrap_or(bond.order) {
            BondOrder::Aromatic => "1.5".to_string(),
            o => format!("{:.1}", f64::from(order_number(o))),
        };
        let _ = writeln!(out, "bond\t{}\t{}\t{order}", bond.atom1.0, bond.atom2.0);
    }
    for (k, q) in charged {
        let _ = writeln!(out, "formalq\t{k}\t{q}");
    }
    out.push_str("end_molecule\n");
    Ok(out)
}

/// Each `molecule ... end_molecule` block: atom lines by the `atomkeys`
/// order Open Babel writes (index, name, element, type, charge, fixed, x,
/// y, z), bond lines `atom1 atom2 order`, formal charges `formalq atom
/// charge`.
fn read_cof(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    let mut block: Option<(String, Vec<&str>)> = None;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').map(str::trim).collect();
        match f[0] {
            "molecule" => block = Some((f.get(1).unwrap_or(&"").to_string(), Vec::new())),
            "end_molecule" => {
                let (title, lines) = block.take().ok_or("Culgi: end_molecule without molecule")?;
                out.push(cof_molecule(&title, &lines)?);
            }
            _ => {
                if let Some((_, lines)) = block.as_mut() {
                    lines.push(line);
                }
            }
        }
    }
    if out.is_empty() {
        return Err("Culgi: no molecule block".into());
    }
    Ok(out)
}

/// One Culgi molecule block's records.
#[derive(Default)]
struct CofBlock {
    atoms: Vec<Element>,
    pos: Vec<[f64; 3]>,
    charges: Vec<f64>,
    bonds: Vec<(usize, usize, BondOrder)>,
    formal: Vec<(usize, i8)>,
}

fn cof_order(x: f64) -> BondOrder {
    match x {
        x if (x - 1.5).abs() < 1e-6 => BondOrder::Aromatic,
        x if (x - 2.0).abs() < 1e-6 => BondOrder::Double,
        x if (x - 3.0).abs() < 1e-6 => BondOrder::Triple,
        _ => BondOrder::Single,
    }
}

fn cof_records(lines: &[&str]) -> Result<CofBlock, String> {
    let mut c = CofBlock::default();
    for line in lines {
        let f: Vec<&str> = line.split_whitespace().collect();
        let num = |k: usize| -> Result<f64, String> {
            f.get(k)
                .and_then(|v| v.parse().ok())
                .ok_or_else(|| format!("Culgi: bad field {} in {line:?}", k + 1))
        };
        match f.first() {
            Some(&"atom") => {
                let symbol = f
                    .get(3)
                    .ok_or_else(|| format!("Culgi: short atom line {line:?}"))?;
                let e = super::read::element_from_label(symbol)
                    .ok_or_else(|| format!("Culgi: unknown element {symbol:?}"))?;
                c.atoms.push(e);
                c.charges.push(num(5)?);
                c.pos.push([num(7)?, num(8)?, num(9)?]);
            }
            Some(&"formalq") => c.formal.push((num(1)? as usize, num(2)? as i8)),
            Some(&"bond") => {
                let (i, j) = (num(1)? as usize, num(2)? as usize);
                if i >= c.atoms.len() || j >= c.atoms.len() || i == j {
                    return Err(format!("Culgi: bond {i}-{j} out of range"));
                }
                c.bonds.push((i, j, cof_order(num(3)?)));
            }
            _ => {}
        }
    }
    Ok(c)
}

fn cof_molecule(title: &str, lines: &[&str]) -> Result<HubStructure, String> {
    let CofBlock {
        atoms,
        pos,
        charges,
        bonds,
        formal,
    } = cof_records(lines)?;
    let mut m =
        super::read_more::explicit_graph(&atoms, &bonds).map_err(|e| format!("Culgi: {e}"))?;
    if !atoms.contains(&Element::H) {
        // No hydrogen atoms: the file left them implicit, as Open Babel
        // writes structures read from SMILES.
        m = implicit_hydrogens(&m);
    }
    // Without stated formal charges: onium atoms from their valence,
    // aromatic ones from what the ring needs to be kekulized.
    if formal.is_empty() {
        super::simple::ct_charges(&mut m);
        aromatic_cations(&mut m);
    }
    for (k, q) in formal {
        if k >= atoms.len() {
            return Err(format!("Culgi: formal charge on missing atom {k}"));
        }
        m.set_charge(chematic_core::AtomIdx(k as u32), q);
    }
    let m = super::read_more::stereo_from_3d(m, &pos);
    let mut s = HubStructure::from_molecule(m, Some(pos), title);
    s.partial_charges = Some(charges);
    Ok(s)
}

/// Charges the fewest three-connected aromatic nitrogens (up to three)
/// that let the rings be kekulized, as pyridinium-like cations; leaves
/// the graph alone when it already kekulizes or nothing does.
fn aromatic_cations(m: &mut Molecule) {
    let kekulizes = |m: &Molecule| chematic_perception::kekulize_inplace(&mut m.clone()).is_ok();
    if kekulizes(m) {
        return;
    }
    let candidates: Vec<chematic_core::AtomIdx> = m
        .atoms()
        .filter(|(a, atom)| {
            atom.element == Element::N && atom.aromatic && atom.charge == 0 && m.degree(*a) == 3
        })
        .map(|(a, _)| a)
        .collect();
    let n = candidates.len();
    let subsets = (1..=n.min(3))
        .flat_map(|k| (0..1u32 << n.min(16)).filter(move |bits| bits.count_ones() as usize == k));
    for bits in subsets {
        let mut trial = m.clone();
        for (i, &a) in candidates.iter().enumerate() {
            if bits >> i & 1 == 1 {
                trial.set_charge(a, 1);
            }
        }
        if kekulizes(&trial) {
            *m = trial;
            return;
        }
    }
}

/// `m` with every atom's hydrogens left to its valence.
fn implicit_hydrogens(m: &Molecule) -> Molecule {
    let mut b = chematic_core::MoleculeBuilder::new();
    for (_, atom) in m.atoms() {
        let mut atom = atom.clone();
        atom.hydrogen_count = None;
        b.add_atom(atom);
    }
    for (_, bond) in m.bonds() {
        let _ = b.add_bond(bond.atom1, bond.atom2, bond.order);
    }
    b.build()
}
