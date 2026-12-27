//! Hub reader for LAMMPS dump files (`lammpstrj`, `dump`).
//!
//! Elements come from an `element` column, else from a `mass` column; a dump
//! with only atom types does not say what the atoms are and is refused.

use super::read_extra::lammps_element;
use super::{HubFrames, HubOptions, HubStructure};

/// `None` when `id` is not this format.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    (id == "lammpstrj").then(|| frames(text, o))
}

struct Box3 {
    lo: [f64; 3],
    length: [f64; 3],
    /// xy, xz, yz
    tilt: [f64; 3],
}

fn numbers(line: &str) -> Option<Vec<f64>> {
    line.split_whitespace()
        .map(|t| t.parse().ok().filter(|v: &f64| v.is_finite()))
        .collect()
}

fn box_bounds<'a>(header: &str, lines: &mut impl Iterator<Item = &'a str>) -> Result<Box3, String> {
    if header.contains("abc origin") {
        return Err("lammpstrj: general triclinic boxes are not supported".into());
    }
    let triclinic = header.contains("xy xz yz");
    let mut rows = [[0.0; 3]; 3];
    for row in &mut rows {
        let line = lines.next().ok_or("lammpstrj: truncated box bounds")?;
        let v = numbers(line)
            .filter(|v| v.len() >= if triclinic { 3 } else { 2 })
            .ok_or_else(|| format!("lammpstrj: bad box bounds {line:?}"))?;
        row[..v.len().min(3)].copy_from_slice(&v[..v.len().min(3)]);
    }
    let tilt = if triclinic {
        [rows[0][2], rows[1][2], rows[2][2]]
    } else {
        [0.0; 3]
    };
    let [xy, xz, yz] = tilt;
    // The bounds enclose the tilted box.
    let shift = |a: [f64; 4]| {
        (
            a.iter().copied().fold(f64::INFINITY, f64::min),
            a.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    };
    let (x0, x1) = shift([0.0, xy, xz, xy + xz]);
    let (y0, y1) = (yz.min(0.0), yz.max(0.0));
    let lo = [rows[0][0] - x0, rows[1][0] - y0, rows[2][0]];
    let hi = [rows[0][1] - x1, rows[1][1] - y1, rows[2][1]];
    let length = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    if length.iter().any(|&l| l < 0.0) {
        return Err("lammpstrj: box bounds are reversed".into());
    }
    Ok(Box3 { lo, length, tilt })
}

/// The coordinate columns and whether they are fractions of the box.
fn coordinate_columns(columns: &[&str]) -> Result<([usize; 3], bool), String> {
    let find = |names: [&str; 3]| {
        let at = names.map(|n| columns.iter().position(|c| *c == n));
        Some([at[0]?, at[1]?, at[2]?])
    };
    for (names, scaled) in [
        (["x", "y", "z"], false),
        (["xu", "yu", "zu"], false),
        (["xs", "ys", "zs"], true),
        (["xsu", "ysu", "zsu"], true),
    ] {
        if let Some(at) = find(names) {
            return Ok((at, scaled));
        }
    }
    Err("lammpstrj: no x y z, xu yu zu or xs ys zs columns".into())
}

fn frame<'a>(
    count: usize,
    bounds: &Box3,
    columns: &[&str],
    lines: &mut impl Iterator<Item = &'a str>,
) -> Result<HubStructure, String> {
    let at = |name: &str| columns.iter().position(|c| *c == name);
    let (xyz, scaled) = coordinate_columns(columns)?;
    let (id, element, mass, charge) = (at("id"), at("element"), at("mass"), at("q"));
    if element.is_none() && mass.is_none() {
        return Err("lammpstrj: no element or mass column, so the elements are unknown".into());
    }
    // (id, element, position, charge)
    let mut atoms = Vec::new();
    for _ in 0..count {
        let line = lines.next().ok_or("lammpstrj: truncated atom list")?;
        let f: Vec<&str> = line.split_whitespace().collect();
        if f.len() != columns.len() {
            return Err(format!("lammpstrj: bad atom line {line:?}"));
        }
        let number = |k: usize| {
            f[k].parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("lammpstrj: bad number in {line:?}"))
        };
        let e = match element {
            Some(k) => super::read::element_from_label(f[k]),
            None => lammps_element(number(mass.unwrap_or_default())?, None),
        }
        .ok_or_else(|| format!("lammpstrj: no element for {line:?}"))?;
        let v = [number(xyz[0])?, number(xyz[1])?, number(xyz[2])?];
        let p = if scaled {
            let [xy, xz, yz] = bounds.tilt;
            [
                bounds.lo[0] + v[0] * bounds.length[0] + v[1] * xy + v[2] * xz,
                bounds.lo[1] + v[1] * bounds.length[1] + v[2] * yz,
                bounds.lo[2] + v[2] * bounds.length[2],
            ]
        } else {
            v
        };
        let order = match id {
            Some(k) => number(k)?,
            None => atoms.len() as f64,
        };
        let q = charge.map(number).transpose()?;
        atoms.push((order, e, p, q));
    }
    atoms.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut s = HubStructure::from_atoms(
        &atoms.iter().map(|a| a.1).collect::<Vec<_>>(),
        atoms.iter().map(|a| a.2).collect(),
        "",
    );
    let [xy, xz, yz] = bounds.tilt;
    s.cell = Some([
        [bounds.length[0], 0.0, 0.0],
        [xy, bounds.length[1], 0.0],
        [xz, yz, bounds.length[2]],
    ]);
    s.partial_charges = atoms.iter().map(|a| a.3).collect();
    Ok(s)
}

fn frames(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let mut out: Vec<HubStructure> = Vec::new();
    let mut lines = text.lines().map(str::trim);
    let mut step = String::new();
    let mut count = None;
    let mut bounds = None;
    while let Some(line) = lines.next() {
        if let Some(item) = line.strip_prefix("ITEM:") {
            let item = item.trim();
            if item == "TIMESTEP" {
                step = lines.next().unwrap_or_default().to_string();
                (count, bounds) = (None, None);
            } else if item == "NUMBER OF ATOMS" {
                count = lines.next().and_then(|l| l.parse::<usize>().ok());
            } else if item.starts_with("BOX BOUNDS") {
                bounds = Some(box_bounds(item, &mut lines)?);
            } else if let Some(columns) = item.strip_prefix("ATOMS") {
                let columns: Vec<&str> = columns.split_whitespace().collect();
                let (Some(n), Some(b)) = (count.filter(|&n| n > 0), bounds.as_ref()) else {
                    return Err("lammpstrj: atoms before their count and box".into());
                };
                let mut s = frame(n, b, &columns, &mut lines)?;
                s.title = format!("timestep {step}");
                if o.frames != HubFrames::All {
                    out.clear();
                }
                out.push(s);
            } else {
                // TIME, UNITS and the like have one value line.
                lines.next();
            }
        } else if !line.is_empty() {
            return Err(format!("lammpstrj: unexpected line {line:?}"));
        }
    }
    if out.is_empty() {
        return Err("lammpstrj: no atoms".into());
    }
    Ok(out)
}
