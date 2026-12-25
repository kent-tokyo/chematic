//! `FusedRingNumberer`: the peripheral numbering of a fused ring system
//! (FR-5), with the smallest rings found as OPSIN's `SSSRFinder` finds them.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use super::super::Error;
use super::super::chem::{AtomId, BondId, FragId, Molecule};
use super::super::valency;

type Result<T> = std::result::Result<T, Error>;

/// Largest ring systems numbered; names beyond this are refused.
const MAX_RING_SYSTEM_ATOMS: usize = 400;
/// Most alternative ring layouts considered.
const MAX_LAYOUTS: usize = 20_000;

fn unnumbered(why: &str) -> Error {
    Error::new(format!("Unable to number fused ring system: {why}"))
}

struct Ring {
    atoms: Vec<AtomId>,
    bonds: Vec<BondId>,
    /// Fusion bonds with the ring on the other side.
    neighbours: Vec<(BondId, usize)>,
    cyclic: Option<(Vec<BondId>, Vec<AtomId>)>,
}

impl Ring {
    fn new(mol: &Molecule, bonds: Vec<BondId>) -> Result<Ring> {
        let mut atoms = Vec::new();
        for &b in &bonds {
            let bond = mol.bond(b);
            for atom in [bond.from, bond.to] {
                if !atoms.contains(&atom) {
                    atoms.push(atom);
                }
            }
        }
        if atoms.is_empty() || atoms.len() != bonds.len() {
            return Err(unnumbered("not a simple ring"));
        }
        Ok(Ring {
            atoms,
            bonds,
            neighbours: Vec::new(),
            cyclic: None,
        })
    }

    fn size(&self) -> usize {
        self.atoms.len()
    }

    fn add_neighbour(&mut self, bond: BondId, ring: usize) {
        match self.neighbours.iter_mut().find(|(b, _)| *b == bond) {
            Some(entry) => entry.1 = ring,
            None => self.neighbours.push((bond, ring)),
        }
    }

    fn is_neighbour(&self, ring: usize) -> bool {
        self.neighbours.iter().any(|&(_, r)| r == ring)
    }

    fn cyclic_bonds(&self) -> Result<&[BondId]> {
        self.cyclic
            .as_ref()
            .map(|c| c.0.as_slice())
            .ok_or_else(|| unnumbered("ring not yet ordered"))
    }

    fn cyclic_atoms(&self) -> Result<&[AtomId]> {
        self.cyclic
            .as_ref()
            .map(|c| c.1.as_slice())
            .ok_or_else(|| unnumbered("ring not yet ordered"))
    }

    fn bond_index(&self, bond: BondId) -> Result<usize> {
        self.cyclic_bonds()?
            .iter()
            .position(|&b| b == bond)
            .ok_or_else(|| unnumbered("bond not in ring"))
    }

    fn make_cyclic(&mut self, mol: &Molecule, start: BondId, start_atom: AtomId) -> Result<()> {
        if self.cyclic.is_some() {
            return Ok(());
        }
        let mut bonds = vec![start];
        let mut atoms = vec![start_atom];
        let mut atom = start_atom;
        for _ in 1..self.size() {
            for &b in &self.bonds {
                if bonds.contains(&b) {
                    continue;
                }
                let bond = mol.bond(b);
                if bond.from == atom || bond.to == atom {
                    bonds.push(b);
                    atom = bond.other(atom);
                    atoms.push(atom);
                }
            }
        }
        if bonds.len() != self.size() {
            return Err(unnumbered("ring is not a single cycle"));
        }
        self.cyclic = Some((bonds, atoms));
        Ok(())
    }
}

// ------------------------------------------------- smallest rings

fn symmetric_difference(a: &[BondId], b: &[BondId]) -> Vec<BondId> {
    let first: HashSet<BondId> = a.iter().copied().collect();
    let second: HashSet<BondId> = b.iter().copied().collect();
    a.iter()
        .filter(|x| !second.contains(x))
        .chain(b.iter().filter(|x| !first.contains(x)))
        .copied()
        .collect()
}

#[allow(clippy::needless_range_loop)] // the list changes inside the loops
fn smallest_rings(mol: &Molecule, frag: FragId) -> Result<Vec<Ring>> {
    let root = mol.first_atom(frag)?;
    let size = mol.atoms.len();
    let mut parent: Vec<Option<AtomId>> = vec![None; size];
    let mut used = vec![false; size];
    let mut links: Vec<BondId> = Vec::new();
    // Depth first, each atom's neighbours in bond order.
    let mut stack: Vec<(AtomId, Option<AtomId>, usize)> = vec![(root, None, 0)];
    used[root.index()] = true;
    while let Some(&(atom, from, next)) = stack.last() {
        let Some(&bond) = mol.atom(atom).bonds.get(next) else {
            stack.pop();
            continue;
        };
        if let Some(top) = stack.last_mut() {
            top.2 += 1;
        }
        let other = mol.bond(bond).other(atom);
        if Some(other) == from {
            continue;
        }
        if used[other.index()] {
            if !links.contains(&bond) {
                links.push(bond);
            }
        } else {
            used[other.index()] = true;
            parent[other.index()] = Some(atom);
            stack.push((other, Some(atom), 0));
        }
    }
    if links.len() > MAX_RING_SYSTEM_ATOMS / 4 {
        return Err(unnumbered("too many rings"));
    }
    let ancestors = |mut atom: AtomId| -> Result<Vec<BondId>> {
        let mut found = Vec::new();
        while let Some(up) = parent[atom.index()] {
            let bond = mol
                .bond_between(atom, up)
                .ok_or_else(|| unnumbered("broken ring"))?;
            if found.contains(&bond) {
                break;
            }
            found.push(bond);
            atom = up;
        }
        Ok(found)
    };
    let mut rings = Vec::new();
    for &link in &links {
        let bond = mol.bond(link);
        let mut merged = symmetric_difference(&ancestors(bond.from)?, &ancestors(bond.to)?);
        merged.push(link);
        rings.push(Ring::new(mol, merged)?);
    }
    if rings.len() > 1 {
        let mut change = true;
        while change {
            change = false;
            for i in 0..rings.len() {
                let bonds = rings[i].bonds.clone();
                let mut own = Some(i);
                for j in 0..rings.len() {
                    if Some(j) == own {
                        continue;
                    }
                    let merged = symmetric_difference(&rings[j].bonds, &bonds);
                    if merged.len() < rings[j].size() {
                        rings[j] = Ring::new(mol, merged)?;
                        change = true;
                        // A replaced ring is no longer the one compared with.
                        if j == i {
                            own = None;
                        }
                    }
                }
            }
        }
    }
    Ok(rings)
}

fn set_up_neighbours(rings: &mut [Ring]) {
    for i in 0..rings.len() {
        for bond in rings[i].bonds.clone() {
            if let Some(j) = (i + 1..rings.len()).find(|&j| rings[j].bonds.contains(&bond)) {
                rings[j].add_neighbour(bond, i);
                rings[i].add_neighbour(bond, j);
            }
        }
    }
}

// ------------------------------------------------- ring layouts

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shape {
    LeftHouse,
    TopLeftHouse,
    TopRightHouse,
    RightHouse,
    LeftSeven,
    TopSeven,
    RightSeven,
    BottomRightSeven,
    BottomLeftSeven,
    Standard,
}

#[derive(Clone, Default)]
struct Table {
    /// Ring, its shape, the neighbouring ring and the direction to it.
    entries: Vec<(usize, Shape, usize, i32)>,
    used: Vec<usize>,
}

fn distance(first: BondId, second: BondId, ring: &Ring) -> Result<i32> {
    let a = ring.bond_index(first)?;
    let b = ring.bond_index(second)?;
    Ok(((ring.size() + b - a) % ring.size()) as i32)
}

fn direction_from_distance(shape: Shape, size: usize, dist: i32) -> Result<i32> {
    let impossible = || unnumbered("impossible distance between bonds");
    let pick = |values: &[i32]| {
        usize::try_from(dist - 1)
            .ok()
            .and_then(|i| values.get(i).copied())
            .ok_or_else(impossible)
    };
    let size_i = size as i32;
    Ok(match size {
        3 => pick(&[-1, 1])?,
        4 => pick(&[-2, 0, 2])?,
        5 => match shape {
            Shape::LeftHouse => pick(&[-2, 0, 1, 3])?,
            Shape::TopLeftHouse | Shape::TopRightHouse => pick(&[-3, -1, 1, 3])?,
            Shape::RightHouse => pick(&[-3, -1, 0, 2])?,
            _ => return Err(unnumbered("unrecognised ring shape")),
        },
        7 => match shape {
            Shape::LeftSeven => pick(&[-3, -1, 0, 1, 2, 3])?,
            Shape::TopSeven => pick(&[-3, -2, -1, 1, 2, 3])?,
            Shape::RightSeven => pick(&[-3, -2, -1, 0, 1, 3])?,
            Shape::BottomRightSeven => pick(&[-3, -2, -1, 0, 1, 3])?,
            Shape::BottomLeftSeven => pick(&[-3, -1, 0, 1, 2, 3])?,
            _ => return Err(unnumbered("unrecognised ring shape")),
        },
        _ if size.is_multiple_of(2) => {
            if dist == 1 {
                -3
            } else if dist == size_i - 1 {
                3
            } else {
                let dir = dist - size_i / 2;
                if dir.abs() > 2 && size >= 8 {
                    -2 * dir.signum()
                } else {
                    dir
                }
            }
        }
        _ => {
            if dist == 1 {
                -3
            } else if dist == size_i / 2 || dist == size_i / 2 + 1 {
                0
            } else if dist == size_i - 1 {
                3
            } else if dist < size_i / 2 {
                -2
            } else {
                2
            }
        }
    })
}

fn opposite(dir: i32) -> i32 {
    match dir.abs() {
        0 => 4,
        4 => 0,
        2 => -2 * dir.signum(),
        1 => -3 * dir.signum(),
        _ => -dir.signum(),
    }
}

fn absolute_direction(size: usize, relative: i32, previous: i32) -> i32 {
    let mut dir = if previous.abs() == 4 {
        if relative == 0 {
            4
        } else {
            relative - 4 * relative.signum()
        }
    } else {
        relative + previous
    };
    if dir.abs() > 4 {
        dir = -(8 - dir.abs()) * dir.signum();
    }
    if dir.abs() == 2 && (size.is_multiple_of(2) || size == 5 || size == 7) {
        let (r, p) = (relative.abs(), previous.abs());
        if (r == 1 && p == 3) || (r == 3 && p == 1) {
            dir = dir.signum();
        } else if (r == 1 && p == 1) || (r == 3 && p == 3) {
            dir = 3 * dir.signum();
        }
    }
    if dir == -4 {
        dir = 4;
    }
    dir
}

fn remove_degenerate(shapes: &mut Vec<Shape>, distances: &[i32], size: usize) -> Result<()> {
    let mut distances = distances.to_vec();
    if let Some(zero) = distances.iter().position(|&d| d == 0) {
        distances.remove(zero);
    }
    let mut i = shapes.len();
    while i > 0 {
        i -= 1;
        let mut same = false;
        for j in (0..i).rev() {
            let mut different = false;
            for &d in &distances {
                if direction_from_distance(shapes[i], size, d)?
                    != direction_from_distance(shapes[j], size, d)?
                {
                    different = true;
                    break;
                }
            }
            if !different {
                same = true;
                break;
            }
        }
        if same {
            shapes.remove(i);
        }
    }
    Ok(())
}

fn allowed_shapes(ring: &Ring, start: BondId) -> Result<Vec<Shape>> {
    let size = ring.size();
    let fused = ring.neighbours.len();
    let distances = || {
        ring.neighbours
            .iter()
            .map(|&(b, _)| distance(start, b, ring))
            .collect::<Result<Vec<i32>>>()
    };
    let mut shapes = Vec::new();
    match size {
        5 => match fused {
            1 => shapes.push(Shape::LeftHouse),
            2..=4 => {
                let d = distances()?;
                if !d.contains(&1) {
                    shapes.push(Shape::LeftHouse);
                }
                if !d.contains(&4) {
                    shapes.push(Shape::RightHouse);
                }
                if !d.contains(&2) {
                    shapes.push(Shape::TopLeftHouse);
                } else if !d.contains(&3) {
                    shapes.push(Shape::TopRightHouse);
                }
                remove_degenerate(&mut shapes, &d, 5)?;
            }
            5 => shapes.extend([Shape::LeftHouse, Shape::RightHouse, Shape::TopLeftHouse]),
            _ => {}
        },
        7 => {
            if fused == 1 {
                shapes.push(Shape::LeftSeven);
            } else {
                let d = distances()?;
                for (shape, a, b) in [
                    (Shape::LeftSeven, 4, 6),
                    (Shape::TopSeven, 1, 6),
                    (Shape::RightSeven, 1, 3),
                    (Shape::BottomRightSeven, 2, 4),
                    (Shape::BottomLeftSeven, 3, 5),
                ] {
                    if !d.contains(&a) && !d.contains(&b) {
                        shapes.push(shape);
                    }
                }
                remove_degenerate(&mut shapes, &d, 7)?;
            }
        }
        _ => shapes.push(Shape::Standard),
    }
    Ok(shapes)
}

fn fusion_bond(one: &Ring, two: &Ring) -> Result<BondId> {
    one.bonds
        .iter()
        .copied()
        .find(|b| two.bonds.contains(b))
        .ok_or_else(|| unnumbered("no fusion bond"))
}

/// A horizontal row of rings: its direction and the rings.
type Row = (i32, Vec<usize>);

struct Layouts<'a> {
    mol: &'a Molecule,
    rings: Vec<Ring>,
    tables: Vec<Table>,
    steps: usize,
}

struct Visit {
    ring: usize,
    previous: Option<usize>,
    previous_dir: i32,
    previous_bond: BondId,
    atom: AtomId,
}

impl Layouts<'_> {
    /// Extend `table` through the rings reachable from `visit`, returning the
    /// alternative tables created on the way.
    fn build(&mut self, visit: Visit, table: usize) -> Result<Vec<usize>> {
        self.steps += 1;
        if self.steps > MAX_LAYOUTS || self.tables.len() > MAX_LAYOUTS {
            return Err(unnumbered("too many possible layouts"));
        }
        let current = visit.ring;
        self.rings[current].make_cyclic(self.mol, visit.previous_bond, visit.atom)?;
        let shapes = allowed_shapes(&self.rings[current], visit.previous_bond)?;
        if shapes.is_empty() {
            return Err(unnumbered("unsupported ring size"));
        }
        let mut generated = Vec::new();
        self.tables[table].used.push(current);
        for i in (0..shapes.len()).rev() {
            let mine = if i == 0 {
                table
            } else {
                self.tables.push(self.tables[table].clone());
                let copy = self.tables.len() - 1;
                generated.push(copy);
                copy
            };
            let shape = shapes[i];
            let mut expand = vec![mine];
            let neighbours: Vec<usize> = self.rings[current]
                .neighbours
                .iter()
                .map(|&(_, r)| r)
                .collect();
            for neighbour in neighbours {
                let bond = fusion_bond(&self.rings[current], &self.rings[neighbour])?;
                let dir = if visit.previous.is_none() && self.rings[current].neighbours.len() == 1 {
                    0
                } else if Some(neighbour) == visit.previous {
                    opposite(visit.previous_dir)
                } else {
                    let ring = &self.rings[current];
                    let dist = distance(visit.previous_bond, bond, ring)?;
                    if dist == 0 {
                        return Err(unnumbered("no distance between bonds"));
                    }
                    let relative = direction_from_distance(shape, ring.size(), dist)?;
                    absolute_direction(ring.size(), relative, visit.previous_dir)
                };
                for &t in &expand {
                    self.tables[t]
                        .entries
                        .push((current, shape, neighbour, dir));
                }
                if !self.tables[mine].used.contains(&neighbour) {
                    let mut new = Vec::new();
                    for &t in &expand {
                        let ring = &self.rings[current];
                        let index = ring.bond_index(bond)?;
                        let atom = ring.cyclic_atoms()?[(index + ring.size() - 1) % ring.size()];
                        new.extend(self.build(
                            Visit {
                                ring: neighbour,
                                previous: Some(current),
                                previous_dir: dir,
                                previous_bond: bond,
                                atom,
                            },
                            t,
                        )?);
                    }
                    expand.extend(&new);
                    generated.extend(new);
                }
            }
        }
        Ok(generated)
    }

    /// A non-fused bond of a terminal ring to start from.
    fn starting_bond(&self, ring: usize) -> Option<BondId> {
        let ring = &self.rings[ring];
        let mut bonds = ring.bonds.clone();
        for &(fused, _) in &ring.neighbours {
            let b = self.mol.bond(fused);
            for atom in [b.from, b.to] {
                let touching = &self.mol.atom(atom).bonds;
                bonds.retain(|x| !touching.contains(x));
            }
        }
        bonds.first().copied().or_else(|| {
            ring.bonds
                .iter()
                .copied()
                .find(|&b| !ring.neighbours.iter().any(|&(f, _)| f == b))
        })
    }

    /// Keep the tables with the fewest rings drawn inconsistently.
    fn remove_distorted(&mut self) -> Result<()> {
        let mut work = 0usize;
        let mut counts = Vec::with_capacity(self.tables.len());
        for table in &self.tables {
            let entries = &table.entries;
            work += entries.len() * entries.len();
            if work > 50_000_000 {
                return Err(unnumbered("too many possible layouts"));
            }
            let mut distorted = 0;
            for (i, &(r1, _, r2, dir)) in entries.iter().enumerate() {
                for &(other, _, back, other_dir) in &entries[i + 1..] {
                    if other == r2 && back == r1 && opposite(dir) != other_dir {
                        distorted += 1;
                    }
                }
            }
            counts.push(distorted);
        }
        let least = counts.iter().copied().min().unwrap_or(0);
        let mut i = 0;
        self.tables.retain(|_| {
            let keep = counts[i] <= least;
            i += 1;
            keep
        });
        Ok(())
    }

    /// For each table, its longest horizontal rows of rings.
    fn longest_chains(&self) -> Result<(Vec<Vec<Row>>, usize)> {
        let mut chains: Vec<Vec<Row>> = vec![Vec::new(); self.tables.len()];
        let mut longest = 0;
        for (t, table) in self.tables.iter().enumerate() {
            for &(start, _, first, dir) in &table.entries {
                let mut neighbour = first;
                let mut rows = vec![start, neighbour];
                for _ in 0..=table.used.len() {
                    let from = table
                        .entries
                        .iter()
                        .position(|e| e.0 == neighbour)
                        .ok_or_else(|| unnumbered("ring missing from table"))?;
                    let next = table.entries[from..]
                        .iter()
                        .find(|e| e.0 == neighbour && e.3 == dir);
                    let Some(&(_, _, after, _)) = next else {
                        break;
                    };
                    neighbour = after;
                    rows.push(neighbour);
                }
                if rows.len() > table.used.len() {
                    return Err(unnumbered("ring layout contained a loop"));
                }
                if rows.len() >= longest {
                    if rows.len() > longest {
                        chains.iter_mut().for_each(Vec::clear);
                    }
                    let known = chains[t].iter().any(|(d, other)| {
                        (*d == dir && *other == rows)
                            || (*d == opposite(dir) && other.iter().rev().eq(rows.iter()))
                    });
                    let length = rows.len();
                    if length > longest || !known {
                        chains[t].push((dir, rows));
                    }
                    longest = length;
                }
            }
        }
        Ok((chains, longest))
    }
}

/// Rings by position: x in half ring widths, then y.
type Map = Vec<Vec<Option<usize>>>;

fn ring_map(table: &Table, directions: &[i32], row: &[usize]) -> Result<Option<Map>> {
    let count = table.used.len();
    if row.len() < 2 || row.len() > count {
        return Err(unnumbered("invalid horizontal row"));
    }
    let mut placed: Vec<(usize, i32, i32)> = Vec::with_capacity(count);
    for (i, &ring) in row.iter().enumerate() {
        if placed.iter().any(|p| p.0 == ring) {
            return Err(unnumbered("ring repeated in row"));
        }
        placed.push((ring, 2 * i as i32, 0));
    }
    for tr in 0..count - 1 {
        let &(current, x, y) = placed.get(tr).ok_or_else(|| unnumbered("unplaced ring"))?;
        let from = table
            .entries
            .iter()
            .position(|e| e.0 == current)
            .ok_or_else(|| unnumbered("ring missing from table"))?;
        for (&(ring, _, neighbour, _), &dir) in table.entries.iter().zip(directions).skip(from) {
            if ring != current || placed.iter().any(|p| p.0 == neighbour) {
                continue;
            }
            // Twice the sideways movement.
            let dx = match dir.abs() {
                1 => 1,
                3 => -1,
                0 => 2,
                4 => -2,
                _ => 0,
            };
            let dy = if dir.abs() != 4 { dir.signum() } else { 0 };
            if placed.len() >= count {
                return Err(unnumbered("too many rings placed"));
            }
            placed.push((neighbour, x + dx, y + dy));
        }
    }
    if placed.len() != count {
        return Err(unnumbered("not all rings were positioned"));
    }
    let min_x = placed.iter().map(|p| p.1).min().unwrap_or(0).min(0);
    let max_x = placed.iter().map(|p| p.1).max().unwrap_or(0).max(0);
    let min_y = placed.iter().map(|p| p.2).min().unwrap_or(0).min(0);
    let max_y = placed.iter().map(|p| p.2).max().unwrap_or(0).max(0);
    let mut map: Map = vec![vec![None; (max_y - min_y + 1) as usize]; (max_x - min_x + 1) as usize];
    for &(ring, x, y) in &placed {
        let cell = &mut map[(x - min_x) as usize][(y - min_y) as usize];
        if cell.is_some() {
            return Ok(None);
        }
        *cell = Some(ring);
    }
    Ok(Some(map))
}

/// Length, first column and row of the longest horizontal rows.
#[allow(clippy::needless_range_loop)] // rows cut across the columns
fn longest_rows(map: &Map, rings: &[Ring]) -> Vec<(usize, usize, usize)> {
    let width = map.len();
    let height = map.first().map_or(0, Vec::len);
    let mut found = Vec::new();
    let mut longest = 0;
    for y in 0..height {
        for x in 0..width {
            let Some(mut current) = map[x][y] else {
                continue;
            };
            let mut length = 1;
            while x + 2 * length < width {
                match map[x + 2 * length][y] {
                    Some(next) if rings[current].is_neighbour(next) => current = next,
                    _ => break,
                }
                length += 1;
            }
            if length > longest {
                found.clear();
                longest = length;
            }
            if length == longest {
                found.push((length, x, y));
            }
        }
    }
    found
}

/// Ring counts in the four quadrants, in quarters of a ring.
fn quadrants(map: &Map, mid_x: usize, row: usize) -> [u32; 4] {
    let mut q = [0u32; 4];
    for (x, column) in map.iter().enumerate() {
        for (y, ring) in column.iter().enumerate() {
            if ring.is_none() {
                continue;
            }
            let add: [u32; 4] = match (x.cmp(&mid_x), y.cmp(&row)) {
                (Ordering::Equal, Ordering::Equal) => [1, 1, 1, 1],
                (Ordering::Equal, Ordering::Greater) => [2, 2, 0, 0],
                (Ordering::Equal, Ordering::Less) => [0, 0, 2, 2],
                (Ordering::Less, Ordering::Equal) => [0, 2, 2, 0],
                (Ordering::Greater, Ordering::Equal) => [2, 0, 0, 2],
                (Ordering::Greater, Ordering::Greater) => [4, 0, 0, 0],
                (Ordering::Less, Ordering::Greater) => [0, 4, 0, 0],
                (Ordering::Less, Ordering::Less) => [0, 0, 4, 0],
                (Ordering::Greater, Ordering::Less) => [0, 0, 0, 4],
            };
            for (total, more) in q.iter_mut().zip(add) {
                *total += more;
            }
        }
    }
    q
}

/// FR-5.1 rules b to d: which quadrants may go to the upper right.
fn upper_right(chains: &[[u32; 4]]) -> Vec<Vec<usize>> {
    let most = chains.iter().flatten().copied().max().unwrap_or(0);
    let mut allowed: Vec<Vec<usize>> = chains
        .iter()
        .map(|q| (0..4).filter(|&j| q[j] == most).collect())
        .collect();
    let least = allowed
        .iter()
        .zip(chains)
        .flat_map(|(a, q)| a.iter().map(move |&j| q[(j + 2) % 4]))
        .min();
    for (a, q) in allowed.iter_mut().zip(chains) {
        a.retain(|&j| Some(q[(j + 2) % 4]) == least);
    }
    let above = |q: &[u32; 4], j: usize| q[j] + q[j ^ 1];
    let most_above = allowed
        .iter()
        .zip(chains)
        .flat_map(|(a, q)| a.iter().map(move |&j| above(q, j)))
        .max();
    for (a, q) in allowed.iter_mut().zip(chains) {
        a.retain(|&j| Some(above(q, j)) == most_above);
    }
    allowed
}

fn turned(map: &Map, quadrant: usize) -> Map {
    let mut out = map.clone();
    if quadrant == 1 || quadrant == 2 {
        out.reverse();
    }
    if quadrant == 2 || quadrant == 3 {
        out.iter_mut().for_each(|column| column.reverse());
    }
    out
}

fn position(map: &Map, ring: usize) -> Result<(usize, usize)> {
    map.iter()
        .enumerate()
        .find_map(|(x, column)| Some((x, column.iter().position(|&r| r == Some(ring))?)))
        .ok_or_else(|| unnumbered("ring not found in map"))
}

fn order_atoms(
    mol: &Molecule,
    rings: &[Ring],
    map: &Map,
    inverse: bool,
    atom_count: usize,
) -> Result<Vec<AtomId>> {
    let top = map.first().map_or(0, Vec::len).saturating_sub(1);
    let mut corner = map
        .iter()
        .rev()
        .find_map(|column| column.get(top).copied().flatten())
        .ok_or_else(|| unnumbered("upper right ring not found"))?;
    corner = upper_right_corner(mol, rings, map, corner)?;
    let mut best = (usize::MAX, 0);
    let mut before = None;
    for &(_, ring) in &rings[corner].neighbours {
        let (x, y) = position(map, ring)?;
        if y > best.1 || (y == best.1 && x < best.0) {
            best = (x, y);
            before = Some(ring);
        }
    }
    let before = before.ok_or_else(|| unnumbered("no upper left neighbour"))?;
    let mut previous_bond = fusion_bond(&rings[corner], &rings[before])?;
    let mut current = corner;
    let mut path: Vec<AtomId> = Vec::new();
    let mut next_bond = None;
    'walk: for _ in 0..=atom_count {
        let ring = &rings[current];
        let size = ring.size();
        let start = ring.bond_index(previous_bond)?;
        let cyclic = ring.cyclic_bonds()?;
        let fused = |b: BondId| ring.neighbours.iter().any(|&(f, _)| f == b);
        let found = (0..size)
            .map(|step| {
                if inverse {
                    cyclic[(start + size - step - 1) % size]
                } else {
                    cyclic[(start + step + 1) % size]
                }
            })
            .find(|&b| fused(b));
        next_bond = found.or(next_bond);
        let bond = next_bond.ok_or_else(|| unnumbered("no fused bond in ring"))?;
        let following = ring
            .neighbours
            .iter()
            .find(|&&(b, _)| b == bond)
            .map(|&(_, r)| r)
            .ok_or_else(|| unnumbered("fused bond without neighbour"))?;
        let end = ring.bond_index(bond)?;
        let atoms = ring.cyclic_atoms()?;
        if !add_ring_periphery(&mut path, atoms, [start, end], size, inverse) {
            break 'walk;
        }
        previous_bond = bond;
        current = following;
    }
    Ok(path)
}
/// Moves from `corner` until the ring has an atom that is not a fusion atom.
fn upper_right_corner(
    mol: &Molecule,
    rings: &[Ring],
    map: &Map,
    mut corner: usize,
) -> Result<usize> {
    let mut visited = vec![corner];
    // e.g. cyclopropa[de]anthracene
    while rings[corner]
        .atoms
        .iter()
        .all(|&a| mol.atom(a).bonds.len() >= 3)
    {
        let mut best = (0, 0);
        let mut next = None;
        for &(_, ring) in &rings[corner].neighbours {
            if visited.contains(&ring) {
                continue;
            }
            let (x, y) = position(map, ring)?;
            if x > best.0 || (x == best.0 && y > best.1) {
                best = (x, y);
                next = Some(ring);
            }
        }
        corner = next.ok_or_else(|| unnumbered("no ring without fusion atoms"))?;
        visited.push(corner);
    }
    Ok(corner)
}
/// Adds the atoms of one ring between its two fusion bonds; false once an
/// atom comes round again.
fn add_ring_periphery(
    path: &mut Vec<AtomId>,
    atoms: &[AtomId],
    [start, end]: [usize; 2],
    size: usize,
    inverse: bool,
) -> bool {
    if !inverse {
        if (end + size - start) % size != 1 {
            let first = (start + 1) % size;
            let mut last = (end + size - 1) % size;
            if first > last {
                last += size;
            }
            for j in first..=last {
                let atom = atoms[j % size];
                if path.contains(&atom) {
                    return false;
                }
                path.push(atom);
            }
        }
    } else if (start + size - end) % size != 1 {
        let mut first = (start + size - 2) % size;
        let last = end % size;
        if first < last {
            first += size;
        }
        for j in (last..=first).rev() {
            let atom = atoms[j % size];
            if path.contains(&atom) {
                return false;
            }
            path.push(atom);
        }
    }
    true
}

// ------------------------------------------------- choosing a numbering

fn heteroatom_rank(element: u8) -> u32 {
    // Hg Tl In Ga Al B Pb Sn Ge Si Bi Sb As P N Te Se S O I Br Cl F
    const ORDER: [u8; 23] = [
        80, 81, 49, 31, 13, 5, 82, 50, 32, 14, 83, 51, 33, 15, 7, 52, 34, 16, 8, 53, 35, 17, 9,
    ];
    ORDER
        .iter()
        .position(|&e| e == element)
        .map_or(0, |i| i as u32 + 2)
}

fn compare(mol: &Molecule, a: &[AtomId], b: &[AtomId]) -> Ordering {
    if a.len() != b.len() {
        return Ordering::Equal;
    }
    let carbon = valency::atomic_number("C").unwrap_or(6);
    let hetero = |x: AtomId| mol.atom(x).element != carbon;
    let fusion = |x: AtomId| mol.atom(x).bonds.len() >= 3;
    let interior_carbon = |x: AtomId| !hetero(x) && fusion(x);
    let peripheral = |s: &[AtomId]| -> Vec<AtomId> {
        s.iter().copied().filter(|&x| !interior_carbon(x)).collect()
    };
    // Low locants to heteroatoms, then to the preferred heteroatoms.
    let (pa, pb) = (peripheral(a), peripheral(b));
    for (&x, &y) in pa.iter().zip(&pb) {
        match (hetero(x), hetero(y)) {
            (true, false) => return Ordering::Less,
            (false, true) => return Ordering::Greater,
            _ => {}
        }
    }
    for (&x, &y) in pa.iter().zip(&pb) {
        let ranks = heteroatom_rank(mol.atom(x).element).cmp(&heteroatom_rank(mol.atom(y).element));
        if ranks != Ordering::Equal {
            return ranks.reverse();
        }
    }
    // Low locants to fusion carbon atoms, then to fusion atoms.
    for test in [&interior_carbon as &dyn Fn(AtomId) -> bool, &fusion] {
        for (&x, &y) in a.iter().zip(b) {
            match (test(x), test(y)) {
                (true, false) => return Ordering::Less,
                (false, true) => return Ordering::Greater,
                _ => {}
            }
        }
    }
    Ordering::Equal
}

impl Molecule {
    /// The bonds of a ring system that belong to one ring only.
    pub(crate) fn periphery_bonds(&self, frag: FragId) -> Result<HashSet<BondId>> {
        let rings = smallest_rings(self, frag)?;
        let mut uses: HashMap<BondId, usize> = HashMap::new();
        for ring in &rings {
            for &bond in &ring.bonds {
                *uses.entry(bond).or_default() += 1;
            }
        }
        Ok(uses
            .into_iter()
            .filter_map(|(bond, n)| (n == 1).then_some(bond))
            .collect())
    }

    fn clear_all_locants(&mut self, atoms: &[AtomId]) {
        for &atom in atoms {
            self.clear_locants(atom);
        }
    }

    pub(crate) fn number_fused_ring(&mut self, frag: FragId) -> Result<()> {
        let atoms = self.frag(frag).atoms.clone();
        if atoms.len() > MAX_RING_SYSTEM_ATOMS {
            return Err(unnumbered("ring system too large"));
        }
        let mut rings = smallest_rings(self, frag)?;
        if rings.len() < 2 {
            return Err(unnumbered("less than 2 rings"));
        }
        set_up_neighbours(&mut rings);
        if rings.iter().any(|r| r.size() <= 2) {
            return Err(unnumbered("invalid ring size"));
        }
        if rings.iter().any(|r| r.size() > 8 && r.neighbours.len() > 2) {
            self.clear_all_locants(&atoms);
            return Ok(());
        }
        let mut sequences = possible_orders(self, rings, atoms.len())?;
        if sequences.is_empty() {
            self.clear_all_locants(&atoms);
            return Ok(());
        }
        for path in &mut sequences {
            let on_path: HashSet<AtomId> = path.iter().copied().collect();
            path.extend(atoms.iter().copied().filter(|a| !on_path.contains(a)));
        }
        let mut best = 0;
        for i in 1..sequences.len() {
            if compare(self, &sequences[i], &sequences[best]) == Ordering::Less {
                best = i;
            }
        }
        let order = sequences.swap_remove(best);
        self.clear_all_locants(&order);
        let mut number = 0;
        let mut letter = b'a';
        for &atom in &order {
            let a = self.atom(atom);
            if a.element != valency::atomic_number("C").unwrap_or(6) || a.bonds.len() < 3 {
                number += 1;
                letter = b'a';
                self.add_locant(atom, number.to_string());
            } else {
                self.add_locant(atom, format!("{number}{}", letter as char));
                letter = letter.saturating_add(1);
            }
        }
        if order.len() != atoms.len() {
            return Err(unnumbered("atom list does not match the fragment"));
        }
        self.frag_mut(frag).atoms = order;
        Ok(())
    }
}

fn possible_orders(
    mol: &Molecule,
    rings: Vec<Ring>,
    atom_count: usize,
) -> Result<Vec<Vec<AtomId>>> {
    let fewest = rings.iter().map(|r| r.neighbours.len()).min().unwrap_or(0);
    let terminal: Vec<usize> = (0..rings.len())
        .filter(|&i| rings[i].neighbours.len() == fewest)
        .collect();
    let mut layouts = Layouts {
        mol,
        rings,
        tables: Vec::new(),
        steps: 0,
    };
    for ring in terminal {
        let bond = layouts
            .starting_bond(ring)
            .ok_or_else(|| unnumbered("no non-fused bond"))?;
        layouts.tables.push(Table::default());
        let table = layouts.tables.len() - 1;
        layouts.build(
            Visit {
                ring,
                previous: None,
                previous_dir: 0,
                previous_bond: bond,
                atom: mol.bond(bond).from,
            },
            table,
        )?;
    }
    layouts.remove_distorted()?;
    let (chains, longest) = layouts.longest_chains()?;
    let mut maps = Vec::new();
    let mut work = 0usize;
    for (table, rows) in layouts.tables.iter().zip(&chains) {
        for (row_dir, row) in rows {
            work += table.entries.len() * table.used.len();
            if work > 5_000_000 {
                return Err(unnumbered("too many possible layouts"));
            }
            let directions: Vec<i32> = table
                .entries
                .iter()
                .map(|&(ring, _, _, dir)| {
                    absolute_direction(layouts.rings[ring].size(), dir, -row_dir)
                })
                .collect();
            if let Some(map) = ring_map(table, &directions, row)? {
                maps.push(map);
            }
        }
    }
    if maps.is_empty() {
        return Err(unnumbered("overlapping rings, as in helices"));
    }
    let mut counts = Vec::new();
    let mut map_of = Vec::new();
    for (m, map) in maps.iter().enumerate() {
        let rows = longest_rows(map, &layouts.rings);
        if rows.first().map(|r| r.0) != Some(longest) {
            return Err(unnumbered("unexpected longest row"));
        }
        for (length, start, y) in rows {
            counts.push(quadrants(map, length + start - 1, y));
            map_of.push(m);
        }
    }
    let mut paths = Vec::new();
    let mut seen = HashSet::new();
    for (chain, allowed) in upper_right(&counts).into_iter().enumerate() {
        for quadrant in allowed {
            let map = turned(&maps[map_of[chain]], quadrant);
            let inverse = quadrant == 2 || quadrant == 0;
            let path = order_atoms(mol, &layouts.rings, &map, inverse, atom_count)?;
            // Equal paths rank equally; keep the first.
            if seen.insert(path.clone()) {
                paths.push(path);
            }
            if paths.len() > MAX_LAYOUTS {
                return Err(unnumbered("too many possible layouts"));
            }
        }
    }
    Ok(paths)
}
