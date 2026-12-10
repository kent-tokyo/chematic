//! Disorder the CIF does not resolve by its group tags: alternative
//! positions left untagged, mixed sites, and disorder across a symmetry
//! element (a molecule overlapping its own symmetry image).

use std::collections::{BTreeMap, BTreeSet};

use chematic_core::Element;
use chematic_crystal::Lattice;

use super::{CellAtom, CellList, MIN_BOND, Row, norm};

/// Atoms closer than this fraction of their covalent radius sum occupy the
/// same space: they cannot both be present.
const CLASH_FRACTION: f64 = 0.7;
/// Two untagged partial sites are alternatives when their occupancies add up
/// to at most one (with refinement slack).
const ALTERNATIVE_OCCUPANCY_SUM: f64 = 1.05;

/// Which partial atoms exclude each other. Images of one disorder group
/// under different symmetry operations exclude each other where they
/// overlap (and, for a SHELX negative part, where they would bond).
/// Untagged partial rows whose occupancies add up to at most one exclude
/// each other where they overlap, or where two equal heteroatoms would
/// bond (two half-occupied water sites 1.3 Å apart, for example). The
/// image of the later symmetry operation, or the row with the lower
/// occupancy (later row on a tie), is removed.
pub(super) fn resolve_clashes(
    atoms: Vec<CellAtom>,
    rows: &[Row],
    lattice: &Lattice,
    tolerance: f64,
    mut dropped: Vec<String>,
) -> (Vec<CellAtom>, Vec<String>) {
    let partial: Vec<bool> = atoms.iter().map(|a| is_partial(&rows[a.row])).collect();
    if !partial.iter().any(|&p| p) {
        return (atoms, dropped);
    }
    let radius = |a: &CellAtom| f64::from(rows[a.row].element.covalent_radius());
    let rmax = atoms.iter().map(radius).fold(0.0, f64::max);
    let cells = CellList::new(lattice, &atoms, 2.0 * rmax + tolerance);
    let m = lattice.matrix();
    let mut row_conflicts: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut image_conflicts: BTreeMap<Key, BTreeSet<(usize, usize)>> = BTreeMap::new();
    for i in (0..atoms.len()).filter(|&i| partial[i]) {
        for (j, shift) in cells.candidates(atoms[i].fractional) {
            if j <= i || !partial[j] {
                continue;
            }
            let n = shift.map(f64::from);
            let v = [0, 1, 2].map(|k| {
                atoms[j].cartesian[k] - atoms[i].cartesian[k]
                    + n[0] * m[0][k]
                    + n[1] * m[1][k]
                    + n[2] * m[2][k]
            });
            let d = norm(v);
            let sum = radius(&atoms[i]) + radius(&atoms[j]);
            let contact = Contact {
                clash: d < CLASH_FRACTION * sum,
                bond: d > MIN_BOND && d <= sum + tolerance,
            };
            classify_contact(
                &atoms[i],
                &atoms[j],
                rows,
                contact,
                &mut row_conflicts,
                &mut image_conflicts,
            );
        }
    }
    let dropped_rows = losing_rows(&row_conflicts, rows);
    let dropped_images: BTreeSet<(Key, usize)> = image_conflicts
        .into_iter()
        .flat_map(|(key, pairs)| {
            losing_ops(&pairs)
                .into_iter()
                .map(move |op| (key.clone(), op))
        })
        .collect();
    for &r in &dropped_rows {
        if !dropped.contains(&rows[r].label) {
            dropped.push(rows[r].label.clone());
        }
    }
    let kept = atoms
        .into_iter()
        .filter(|a| {
            !dropped_rows.contains(&a.row) && !dropped_images.contains(&(key(&rows[a.row]), a.op))
        })
        .collect();
    (kept, dropped)
}

#[derive(Clone, Copy)]
struct Contact {
    clash: bool,
    bond: bool,
}

/// Disorder class of a partial row: its tagged group, or for an untagged
/// row its occupancy in hundredths.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Group(String, String),
    Untagged(i64),
}

fn key(row: &Row) -> Key {
    match &row.group {
        Some((a, g)) => Key::Group(a.clone(), g.clone()),
        None => Key::Untagged((row.occupancy * 100.0).round() as i64),
    }
}

fn is_partial(row: &Row) -> bool {
    row.negative_group || row.occupancy < 0.995
}

fn classify_contact(
    a: &CellAtom,
    b: &CellAtom,
    rows: &[Row],
    contact: Contact,
    row_conflicts: &mut BTreeSet<(usize, usize)>,
    image_conflicts: &mut BTreeMap<Key, BTreeSet<(usize, usize)>>,
) {
    let (ra, rb) = (&rows[a.row], &rows[b.row]);
    let same_key = key(ra) == key(rb);
    if same_key && a.op != b.op {
        let exclusive = contact.clash || (ra.negative_group && contact.bond);
        if exclusive {
            image_conflicts
                .entry(key(ra))
                .or_default()
                .insert((a.op.min(b.op), a.op.max(b.op)));
        }
        return;
    }
    if a.row == b.row || ra.occupancy + rb.occupancy > ALTERNATIVE_OCCUPANCY_SUM {
        return;
    }
    let untagged = ra.group.is_none() && rb.group.is_none();
    let paired_heteroatoms = untagged
        && ra.element == rb.element
        && !matches!(ra.element, Element::C | Element::H)
        && contact.bond;
    if contact.clash || paired_heteroatoms {
        row_conflicts.insert((a.row.min(b.row), a.row.max(b.row)));
    }
}

/// For each pair of overlapping alternatives, the rows to remove: the
/// whole disorder group of a tagged row (groups the file left in separate
/// assemblies), else the row itself.
fn losing_rows(conflicts: &BTreeSet<(usize, usize)>, rows: &[Row]) -> BTreeSet<usize> {
    let unit = |r: usize| -> Vec<usize> {
        match &rows[r].group {
            Some(g) => (0..rows.len())
                .filter(|&k| rows[k].group.as_ref() == Some(g))
                .collect(),
            None => vec![r],
        }
    };
    let mut lost = BTreeSet::new();
    for &(x, y) in conflicts {
        if lost.contains(&x) || lost.contains(&y) {
            continue;
        }
        // Lower occupancy loses; on a tie the later row.
        let loser = if rows[x].occupancy < rows[y].occupancy {
            x
        } else {
            y
        };
        lost.extend(unit(loser));
    }
    lost
}

/// Keep symmetry images in operation order; drop any that overlaps an image
/// already kept.
fn losing_ops(pairs: &BTreeSet<(usize, usize)>) -> BTreeSet<usize> {
    let mut ops: Vec<usize> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
    ops.sort_unstable();
    ops.dedup();
    let mut kept: Vec<usize> = Vec::new();
    let mut lost = BTreeSet::new();
    for op in ops {
        if kept
            .iter()
            .any(|&k| pairs.contains(&(k.min(op), k.max(op))))
        {
            lost.insert(op);
        } else {
            kept.push(op);
        }
    }
    lost
}
