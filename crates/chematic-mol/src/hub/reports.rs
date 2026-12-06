//! Text reports written from structures: fingerprints as chemfp's FPS
//! (`fps`), Open Babel's similarity listing (`fpt`) and its per-atom
//! molecule report (`molreport`), its MNA and MolPrint2D descriptors
//! (`mna`, `mpd`), titles (`txt`), nothing (`nul`) and bounding box (`box`).

use std::fmt::Write as _;

use chematic_core::{AtomIdx, BondOrder, Element};
use chematic_fp::{FpsHeader, FpsWriter, RdkitMorganConfig, rdkit_morgan_bitvec};

use super::graph::{graph, positions_or_layout};
use super::ob_types;
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

/// chemfp's type string for RDKit's Morgan fingerprint at these settings.
const MORGAN_TYPE: &str =
    "RDKit-Morgan/1 radius=2 fpSize=2048 useFeatures=0 useChirality=0 useBondTypes=1";

/// `None` when `id` is not one of these formats.
pub(super) fn write(
    id: &str,
    all: &[HubStructure],
    o: &HubOptions,
) -> Option<Result<String, String>> {
    Some(match id {
        "fps" => fps(all, o),
        "fpt" => fpt(all, o),
        "molreport" => all.iter().map(|s| molreport(s, o)).collect(),
        // Open Babel separates the molecules with `$$$$`.
        "mna" => all
            .iter()
            .map(|s| mna(s, o))
            .collect::<Result<Vec<_>, _>>()
            .map(|v| v.join("$$$$\n")),
        "mpd" => all.iter().map(|s| mpd(s, o)).collect(),
        // Open Babel boxes the first structure only.
        "box" => all.first().map_or(Ok(String::new()), |s| corners(s, o)),
        "report" => all.iter().map(|s| super::report::write(s, o)).collect(),
        "txt" => Ok(all
            .iter()
            .map(|s| format!("{}\n", first_line(&s.title)))
            .collect()),
        "nul" => Ok(String::new()),
        _ => return super::legacy_out::write(id, all, o),
    })
}

/// The structure's title, or `fallback` when it has none.
fn title(s: &HubStructure, fallback: usize) -> String {
    let t = first_line(&s.title);
    if t.is_empty() {
        format!("mol{fallback}")
    } else {
        t.to_string()
    }
}

/// RDKit's Morgan bits (radius 2, 2048 bits), bit-exact.
fn morgan(s: &HubStructure, o: &HubOptions) -> Result<chematic_fp::BitVecN, String> {
    let m = graph(s, o)?;
    rdkit_morgan_bitvec(&m, &RdkitMorganConfig::default()).map_err(|e| e.to_string())
}

fn fps(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut header = FpsHeader::new(2048).with_type(MORGAN_TYPE);
    header.extra.push("FPS1".into());
    let header = header.with_software(concat!("chematic/", env!("CARGO_PKG_VERSION")));
    let mut out = Vec::new();
    let mut w = FpsWriter::new(&mut out, &header).map_err(|e| e.to_string())?;
    for (k, s) in all.iter().enumerate() {
        // FPS identifiers end at a tab or newline.
        let id = title(s, k + 1).replace('\t', " ");
        w.write_record(&id, &morgan(s, o)?)
            .map_err(|e| e.to_string())?;
    }
    String::from_utf8(out).map_err(|e| e.to_string())
}

/// Tanimoto similarity of every structure to the first, as Open Babel
/// lists it, on RDKit's Morgan bits.
fn fpt(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    let mut out = String::new();
    let mut first: Option<(String, chematic_fp::BitVecN)> = None;
    for (k, s) in all.iter().enumerate() {
        let (name, fp) = (title(s, k + 1), morgan(s, o)?);
        match &first {
            None => {
                let _ = writeln!(out, ">{name}");
                first = Some((name, fp));
            }
            Some((reference, rfp)) => {
                let t = rfp.tanimoto(&fp);
                let _ = writeln!(out, ">{name}   Tanimoto from {reference} = {t:.6}");
            }
        }
    }
    Ok(out)
}

/// Open Babel writes a formula's charge as repeated signs (`C2H8N2++`).
pub(super) fn ob_formula(f: &str) -> String {
    let Some(k) = f.rfind(['+', '-']) else {
        return f.to_string();
    };
    let n = f[k + 1..].parse::<usize>().unwrap_or(1);
    format!("{}{}", &f[..k], f[k..=k].repeat(n))
}

fn molreport(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let mut out = String::new();
    let _ = writeln!(out, "TITLE: {}", first_line(&s.title));
    let _ = writeln!(
        out,
        "FORMULA: {}",
        ob_formula(&chematic_chem::calc_mol_formula(&m))
    );
    let _ = writeln!(out, "MASS: {:.4}", chematic_chem::molecular_weight(&m));
    let charges = chematic_chem::gasteiger_charges(&m);
    let hyb = chematic_chem::hybridization_per_atom(&m);
    let types = ob_types::types(&m);
    for (a, atom) in m.atoms() {
        let k = a.0 as usize;
        let _ = writeln!(
            out,
            "ATOM: {:>9} {:>3} TYPE: {:<6} HYB: {:>2} CHARGE: {:>8.4}",
            k + 1,
            atom.element.symbol(),
            types[k],
            ob_types::hybridization(hyb.get(k).copied().unwrap_or(0)),
            charges.get(k).copied().unwrap_or(0.0),
        );
    }
    for (b, bond) in m.bonds() {
        let order = match bond.order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            BondOrder::Aromatic => 5,
            _ => 1,
        };
        let _ = writeln!(
            out,
            "BOND: {:>9} START: {:>9} END: {:>9} ORDER: {:>3}",
            b.0,
            bond.atom1.0 + 1,
            bond.atom2.0 + 1,
            order
        );
    }
    Ok(out)
}

/// Multilevel Neighbourhoods of Atoms (level 2), one line per atom with
/// hydrogens added: `-` marks an atom outside rings, and neighbours are
/// listed ring atoms first, then by atomic number.
fn mna(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = chematic_chem::add_hydrogens(&*graph(s, o)?);
    let order = written_order(&m, s.positions.is_none());
    let ring: Vec<bool> = chematic_perception::ring_membership(&m)
        .iter()
        .map(|r| !r.is_empty())
        .collect();
    let label = |a: AtomIdx| {
        let dash = if ring[a.0 as usize] { "" } else { "-" };
        format!("{dash}{}", m.atom(a).element.symbol())
    };
    let sorted = |a: AtomIdx| {
        let mut v = order[a.0 as usize].clone();
        v.sort_by_key(|n| (!ring[n.0 as usize], m.atom(*n).element.atomic_number()));
        v
    };
    let level1 = |a: AtomIdx| {
        let inner: String = sorted(a).into_iter().map(label).collect();
        format!("{}({inner})", label(a))
    };
    let mut out = format!("# Title = {}\n", first_line(&s.title));
    for (a, _) in m.atoms() {
        let inner: String = sorted(a).into_iter().map(level1).collect();
        let _ = writeln!(out, "{}({inner})", label(a));
    }
    Ok(out)
}

/// Each atom's neighbours in Open Babel's order: bond order, except that a
/// structure read from SMILES (`smiles`) lists a ring-closure partner where
/// its digit stands, after the atom it hangs from and before its branches.
fn written_order(m: &chematic_core::Molecule, smiles: bool) -> Vec<Vec<AtomIdx>> {
    let n = m.atom_count();
    // The bond that brought each atom into the SMILES string.
    let mut tree = vec![None; n];
    for (b, bond) in m.bonds() {
        let (lo, hi) = (bond.atom1.min(bond.atom2), bond.atom1.max(bond.atom2));
        if tree[hi.0 as usize].is_none() && smiles {
            tree[hi.0 as usize] = Some((b, lo));
        }
    }
    (0..n)
        .map(|k| {
            let a = AtomIdx(k as u32);
            let mut v: Vec<(u8, chematic_core::BondIdx, AtomIdx)> = m
                .neighbors(a)
                .map(|(x, b)| {
                    let rank = match (tree[k], tree[x.0 as usize]) {
                        _ if !smiles => 0,
                        (Some((t, _)), _) if t == b => 0,
                        (_, Some((t, _))) if t == b => 2,
                        _ => 1,
                    };
                    (rank, b, x)
                })
                .collect();
            v.sort();
            v.into_iter().map(|(_, _, x)| x).collect()
        })
        .collect()
}

/// MolPrint2D: for each heavy atom its type number, then how many heavy
/// atoms of each type lie one and two bonds away (`distance-count-type`),
/// counting each two-bond path.
fn mpd(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let numbers: Vec<u8> = ob_types::types(&m)
        .iter()
        .map(|t| ob_types::mpd_number(t))
        .collect();
    let heavy = |a: AtomIdx| m.atom(a).element != Element::H;
    let mut out = first_line(&s.title).to_string();
    out.push('\t');
    for (a, _) in m.atoms().filter(|&(a, _)| heavy(a)) {
        let mut groups = std::collections::BTreeMap::new();
        let mut count = |d: u8, x: AtomIdx| {
            *groups.entry((d, numbers[x.0 as usize])).or_insert(0usize) += 1;
        };
        for (n, _) in m.neighbors(a).filter(|&(n, _)| heavy(n)) {
            count(1, n);
            // Open Babel walks every path: a ring neighbour two bonds
            // away through another neighbour counts again.
            for (x, _) in m.neighbors(n).filter(|&(x, _)| x != a && heavy(x)) {
                count(2, x);
            }
        }
        let _ = write!(out, "{};", numbers[a.0 as usize]);
        for ((d, t), c) in groups {
            let _ = write!(out, "{d}-{c}-{t};");
        }
        out.push('\t');
    }
    out.push('\n');
    Ok(out)
}

/// The eight corners of the structure's bounding box, 1 Å clear of every
/// atom, as PDB `ATOM` records joined by `CONECT` edges.
fn corners(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let p = match &s.positions {
        Some(p) => p.clone(),
        None => positions_or_layout(s, &*graph(s, o)?)?.0,
    };
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for q in &p {
        for k in 0..3 {
            lo[k] = lo[k].min(q[k] - 1.0);
            hi[k] = hi[k].max(q[k] + 1.0);
        }
    }
    if p.is_empty() {
        (lo, hi) = ([-1.0; 3], [1.0; 3]);
    }
    let mut out = String::from("HEADER    CORNERS OF BOX\n");
    let center: Vec<f64> = (0..3).map(|k| (lo[k] + hi[k]) / 2.0).collect();
    let _ = writeln!(
        out,
        "{:<29}{:>11.3}{:>11.3}{:>11.3}",
        "REMARK    CENTER (X Y Z)", center[0], center[1], center[2]
    );
    let _ = writeln!(
        out,
        "{:<29}{:>11.3}{:>11.3}{:>11.3}",
        "REMARK    DIMENSIONS (X Y Z)",
        hi[0] - lo[0],
        hi[1] - lo[1],
        hi[2] - lo[2]
    );
    let pick = |x: bool, k: usize| if x { hi[k] } else { lo[k] };
    let box_corners = [
        (0, 0, 0),
        (1, 0, 0),
        (1, 0, 1),
        (0, 0, 1),
        (0, 1, 0),
        (1, 1, 0),
        (1, 1, 1),
        (0, 1, 1),
    ];
    for (k, &(x, y, z)) in box_corners.iter().enumerate() {
        let _ = writeln!(
            out,
            "ATOM  {:>5}  DUA BOX     1    {:>8.3}{:>8.3}{:>8.3}",
            k + 1,
            pick(x == 1, 0),
            pick(y == 1, 1),
            pick(z == 1, 2)
        );
    }
    for (k, nbrs) in [
        [2, 4, 5],
        [1, 3, 6],
        [2, 4, 7],
        [1, 3, 8],
        [1, 6, 8],
        [2, 5, 7],
        [3, 6, 8],
        [4, 5, 7],
    ]
    .iter()
    .enumerate()
    {
        let _ = writeln!(
            out,
            "CONECT{:>5}{:>5}{:>5}{:>5}",
            k + 1,
            nbrs[0],
            nbrs[1],
            nbrs[2]
        );
    }
    Ok(out)
}
