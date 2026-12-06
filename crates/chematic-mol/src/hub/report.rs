//! Open Babel's `report` format: formula and masses, the interatomic
//! distance matrix, partial charges, and every bond angle and torsion.

use std::fmt::Write as _;

use chematic_core::{AtomIdx, Molecule};

use super::graph::{graph, positions_or_layout};
use super::write_more::first_line;
use super::{HubOptions, HubStructure, ob_types, reports::ob_formula};

/// Electron rest mass in Da: Open Babel's exact mass ignores charge.
const ELECTRON: f64 = 0.000_548_579_91;

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Angle a-b-c in degrees.
fn angle(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let (u, v) = (sub(a, b), sub(c, b));
    let cos = dot(u, v) / (dot(u, u) * dot(v, v)).sqrt();
    cos.clamp(-1.0, 1.0).acos().to_degrees()
}

/// Dihedral a-b-c-d in degrees (IUPAC sign).
fn torsion(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let (b1, b2, b3) = (sub(b, a), sub(c, b), sub(d, c));
    let (n1, n2) = (cross(b1, b2), cross(b2, b3));
    let y = dot(b2, b2).sqrt() * dot(b1, n2);
    y.atan2(dot(n1, n2)).to_degrees()
}

/// Neighbours in bond order, as Open Babel visits them.
fn neighbors(m: &Molecule, a: AtomIdx) -> Vec<AtomIdx> {
    m.neighbors(a).map(|(n, _)| n).collect()
}

pub(super) fn write(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let p = match &s.positions {
        Some(p) => p.clone(),
        None => positions_or_layout(s, &m)?.0,
    };
    let charge: i32 = m.atoms().map(|(_, a)| i32::from(a.charge)).sum();
    let mut out = String::new();
    let _ = writeln!(out, "FILENAME: {}", first_line(&s.title));
    let formula = ob_formula(&chematic_chem::calc_mol_formula(&m));
    let _ = writeln!(out, "FORMULA: {formula}");
    let _ = writeln!(out, "MASS: {:.4}", chematic_chem::molecular_weight(&m));
    let exact = chematic_chem::exact_mass(&m) + f64::from(charge) * ELECTRON;
    let _ = writeln!(out, "EXACT MASS: {exact:.7}");
    if charge != 0 {
        let _ = writeln!(out, "TOTAL CHARGE: {charge}");
    }
    if let Some(spin) = s.multiplicity.filter(|&x| x > 1) {
        let _ = writeln!(out, "TOTAL SPIN: {spin}");
    }
    let symbols: Vec<&str> = m.atoms().map(|(_, a)| a.element.symbol()).collect();
    distances(&mut out, &symbols, &p);
    out.push_str("ATOMIC CHARGES\n");
    for (k, q) in chematic_chem::gasteiger_charges(&m).iter().enumerate() {
        let _ = writeln!(out, "{:>4}{:>4}{q:>16.10}", symbols[k], k + 1);
    }
    out.push_str("\n\nBOND ANGLES\n");
    let types = ob_types::types(&m);
    for (b, _) in m.atoms() {
        let n = neighbors(&m, b);
        for (i, &a) in n.iter().enumerate() {
            for &c in &n[i + 1..] {
                // The lower-numbered end first.
                let (a, c) = (a.min(c), a.max(c));
                let (ka, kb, kc) = (a.0 as usize, b.0 as usize, c.0 as usize);
                let _ = writeln!(
                    out,
                    "{:>4} {:>4} {:>4} {:>4} {:>4} {:>4} {:>10.3}",
                    ka + 1,
                    kb + 1,
                    kc + 1,
                    types[ka],
                    types[kb],
                    types[kc],
                    angle(p[ka], p[kb], p[kc])
                );
            }
        }
    }
    out.push_str("\n\nTORSION ANGLES\n");
    for (_, bond) in m.bonds() {
        let (b, c) = (bond.atom1, bond.atom2);
        for a in neighbors(&m, b).into_iter().filter(|&a| a != c) {
            for d in neighbors(&m, c).into_iter().filter(|&d| d != b && d != a) {
                let k = [a, b, c, d].map(|x| x.0 as usize);
                let _ = writeln!(
                    out,
                    "{:>4} {:>4} {:>4} {:>4} {:>10.3}",
                    k[0] + 1,
                    k[1] + 1,
                    k[2] + 1,
                    k[3] + 1,
                    torsion(p[k[0]], p[k[1]], p[k[2]], p[k[3]])
                );
            }
        }
    }
    out.push_str("\n\n");
    Ok(out)
}

/// The lower triangle of the distance matrix, six columns per block.
fn distances(out: &mut String, symbols: &[&str], p: &[[f64; 3]]) {
    out.push_str("INTERATOMIC DISTANCES\n\n");
    let n = p.len();
    for start in (0..n).step_by(6) {
        let end = (start + 6).min(n);
        out.push_str("        ");
        for (j, sym) in symbols.iter().enumerate().take(end).skip(start) {
            let _ = write!(out, "   {sym:>4}{:>4}", j + 1);
        }
        let _ = writeln!(out, "\n              {}", "-".repeat(11 * (end - start)));
        for i in start..n {
            let _ = write!(out, "{:>4}{:>4}", symbols[i], i + 1);
            for j in start..end.min(i + 1) {
                let d = sub(p[i], p[j]);
                let _ = write!(out, "{:>10.4} ", dot(d, d).sqrt());
            }
            out.push('\n');
        }
        out.push('\n');
    }
    out.push_str("\n\n");
}
