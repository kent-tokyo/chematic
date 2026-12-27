//! Hub reader and writer for ASE extended XYZ (`extxyz`) and DFTB+ `gen`.
//!
//! `extxyz` is the `Lattice=` / `Properties=` dialect of ASE, not the ORCA
//! `exyz` profile. `gen` covers the `C` (cluster), `S` (supercell) and `F`
//! (fractional) geometry types. Lengths are in Å; extended-XYZ energies are
//! in eV.

use std::fmt::Write as _;

use chematic_core::Element;

use super::graph::{elements, positions};
use super::read::{element_from_label, select};
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

const EV_PER_HARTREE: f64 = 27.211_386_245_988;

type Cell = [[f64; 3]; 3];
type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "extxyz" => read_extxyz(text),
        "gen" => read_gen(text).map(|s| select(vec![s], o)),
        _ => return None,
    })
}

fn info<'a>(info: &'a [(String, String)], key: &str) -> Option<&'a str> {
    info.iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(key))
        .map(|(_, v)| v.as_str())
}

/// Every frame, as ASE reads a multi-frame file.
fn read_extxyz(text: &str) -> Result<Vec<HubStructure>, String> {
    let frames = crate::parse_extxyz_all(text).map_err(|e| e.to_string())?;
    Ok(frames
        .into_iter()
        .map(|f| {
            let elements: Vec<Element> = f.atoms.iter().map(|a| a.element).collect();
            let pos = f.atoms.iter().map(|a| [a.x, a.y, a.z]).collect();
            let mut s = HubStructure::from_atoms(&elements, pos, "");
            s.cell = f
                .lattice
                .map(|l| [[l[0], l[1], l[2]], [l[3], l[4], l[5]], [l[6], l[7], l[8]]]);
            s.charge = info(&f.info, "charge").and_then(|v| v.parse().ok());
            s.energy_hartree = info(&f.info, "energy")
                .or_else(|| info(&f.info, "free_energy"))
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|e| e.is_finite())
                .map(|e| e / EV_PER_HARTREE);
            s.title = info(&f.info, "title").unwrap_or_default().to_string();
            s
        })
        .collect())
}

fn write_extxyz(s: &HubStructure) -> Result<String, String> {
    let p = positions(s)?;
    let e = elements(s)?;
    let mut out = format!("{}\n", e.len());
    if let Some(c) = s.cell {
        let flat: Vec<String> = c.iter().flatten().map(|v| format!("{v:.10}")).collect();
        let _ = write!(out, "Lattice=\"{}\" ", flat.join(" "));
    }
    out.push_str("Properties=species:S:1:pos:R:3");
    if let Some(en) = s.energy_hartree {
        let _ = write!(out, " energy={:.10}", en * EV_PER_HARTREE);
    }
    if let Some(q) = s.charge {
        let _ = write!(out, " charge={q}");
    }
    let title = first_line(&s.title).replace(['"', '\\'], "'");
    if !title.is_empty() {
        let _ = write!(out, " title=\"{title}\"");
    }
    out.push_str(if s.cell.is_some() {
        " pbc=\"T T T\"\n"
    } else {
        " pbc=\"F F F\"\n"
    });
    for (el, q) in e.iter().zip(p) {
        let _ = writeln!(
            out,
            "{:<3} {:16.8} {:16.8} {:16.8}",
            el.symbol(),
            q[0],
            q[1],
            q[2]
        );
    }
    Ok(out)
}

fn three(line: &str, what: &str) -> Result<[f64; 3], String> {
    let v: Vec<f64> = line
        .split_whitespace()
        .take(3)
        .map(|t| t.parse::<f64>().ok().filter(|x| x.is_finite()))
        .collect::<Option<_>>()
        .ok_or_else(|| format!("gen: bad {what} {line:?}"))?;
    <[f64; 3]>::try_from(v).map_err(|_| format!("gen: short {what} line {line:?}"))
}

fn fractional(f: [f64; 3], cell: &Cell) -> [f64; 3] {
    std::array::from_fn(|k| (0..3).map(|i| f[i] * cell[i][k]).sum())
}

fn read_gen(text: &str) -> Result<HubStructure, String> {
    let mut lines = text
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
        .filter(|l| !l.is_empty());
    let mut next = || {
        lines
            .next()
            .ok_or_else(|| "gen: file ends early".to_string())
    };
    let head: Vec<&str> = next()?.split_whitespace().collect();
    let [count, kind] = head.as_slice() else {
        return Err("gen: the first line must hold the atom count and C, S or F".into());
    };
    let count: usize = count.parse().map_err(|_| "gen: bad atom count")?;
    let kind = kind.to_ascii_uppercase();
    if !matches!(kind.as_str(), "C" | "S" | "F") {
        return Err(format!("gen: unsupported geometry type {kind:?}"));
    }
    let species = next()?
        .split_whitespace()
        .map(|t| element_from_label(t).ok_or_else(|| format!("gen: {t:?} names no element")))
        .collect::<Result<Vec<_>, _>>()?;
    let mut elements = Vec::new();
    let mut rows = Vec::new();
    for _ in 0..count {
        let line = next()?;
        let mut f = line.split_whitespace();
        let _ = f.next();
        let k: usize = f
            .next()
            .and_then(|t| t.parse().ok())
            .ok_or_else(|| format!("gen: bad atom line {line:?}"))?;
        let element = k
            .checked_sub(1)
            .and_then(|i| species.get(i))
            .ok_or_else(|| format!("gen: species index {k} is not listed"))?;
        elements.push(*element);
        rows.push(three(&f.collect::<Vec<_>>().join(" "), "coordinate")?);
    }
    if elements.is_empty() {
        return Err("gen: no atoms".into());
    }
    let mut cell = None;
    if kind != "C" {
        let _origin = three(next()?, "origin")?;
        let mut c = [[0.0; 3]; 3];
        for row in &mut c {
            *row = three(next()?, "lattice vector")?;
        }
        cell = Some(c);
    }
    if kind == "F" {
        let c = cell.unwrap_or_default();
        for r in &mut rows {
            *r = fractional(*r, &c);
        }
    }
    let mut s = HubStructure::from_atoms(&elements, rows, "");
    s.cell = cell;
    Ok(s)
}

fn write_gen(s: &HubStructure) -> Result<String, String> {
    let p = positions(s)?;
    let e = elements(s)?;
    let mut species: Vec<Element> = Vec::new();
    for x in &e {
        if !species.contains(x) {
            species.push(*x);
        }
    }
    let kind = if s.cell.is_some() { "S" } else { "C" };
    let symbols: Vec<&str> = species.iter().map(|x| x.symbol()).collect();
    let mut out = format!("{:5} {kind}\n{}\n", e.len(), symbols.join(" "));
    for (i, (el, q)) in e.iter().zip(p).enumerate() {
        let k = species.iter().position(|x| x == el).unwrap_or(0) + 1;
        let _ = writeln!(
            out,
            "{:5} {k:2} {:20.12E} {:20.12E} {:20.12E}",
            i + 1,
            q[0],
            q[1],
            q[2]
        );
    }
    if let Some(c) = s.cell {
        out.push_str("    0.000000000000E0    0.000000000000E0    0.000000000000E0\n");
        for r in &c {
            let _ = writeln!(out, "{:20.12E} {:20.12E} {:20.12E}", r[0], r[1], r[2]);
        }
    }
    Ok(out)
}

/// `None` when `id` is not one of these formats.
pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "extxyz" => |s, _| write_extxyz(s),
        "gen" => |s, _| write_gen(s),
        _ => return None,
    })
}
