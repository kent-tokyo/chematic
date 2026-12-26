//! Hub reader and writer for VASP POSCAR / CONTCAR structure files.
//!
//! Reading takes VASP 5 files (species line before the counts, symbols such
//! as `Fe_pv` or `Fe/7a1b` as VASP 5.4+ writes them) and VASP 4 files,
//! whose species come from the comment line as ASE and Open Babel read
//! them. The scale factor may be one number, a negative cell volume or
//! three per-axis factors. Selective-dynamics flags and the velocity and
//! predictor-corrector blocks of a CONTCAR are skipped.

use chematic_core::Element;

use super::graph::{elements, positions};
use super::{HubOptions, HubStructure};

type Cell = [[f64; 3]; 3];

/// `None` when `id` is not this format.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    if id != "vasp" {
        return super::reaction::read(id, text);
    }
    Some(read_vasp(text).map(|s| vec![s]))
}

fn numbers(line: &str, n: usize, what: &str) -> Result<Vec<f64>, String> {
    let v: Vec<f64> = line
        .split_whitespace()
        .take(n)
        .map(|t| t.parse::<f64>().map_err(|_| format!("bad {what} {line:?}")))
        .collect::<Result<_, _>>()?;
    if v.len() < n {
        return Err(format!("short {what} line {line:?}"));
    }
    Ok(v)
}

/// The element a species token names: `Fe`, `FE`, `Fe_pv`, `Fe/7a1b`.
pub(super) fn species(token: &str) -> Option<Element> {
    let head: String = token
        .split(['_', '/', '.'])
        .next()?
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    let mut c = head.chars();
    let first = c.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(c.map(|x| x.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

fn determinant(m: &Cell) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// Per-axis factors from the scale line: one number, a negative cell
/// volume, or three numbers.
fn scale_factors(line: &str, raw: &Cell) -> Result<[f64; 3], String> {
    let v: Vec<f64> = line
        .split_whitespace()
        .take(3)
        .map_while(|t| t.parse().ok())
        .collect();
    match v.as_slice() {
        [s, _, _] if v.iter().all(|x| *x > 0.0) => Ok([*s, v[1], v[2]]),
        [s, ..] if *s > 0.0 => Ok([*s; 3]),
        [s, ..] if *s < 0.0 => {
            let volume = determinant(raw).abs();
            if volume == 0.0 {
                return Err("VASP: degenerate lattice".into());
            }
            Ok([(-s / volume).cbrt(); 3])
        }
        _ => Err(format!("VASP: bad scale factor {line:?}")),
    }
}

fn group_elements(names: &[&str], counts: &[usize]) -> Result<Vec<Element>, String> {
    if names.len() != counts.len() {
        return Err("VASP: species names do not match the atom counts".into());
    }
    let mut out = Vec::new();
    for (name, &n) in names.iter().zip(counts) {
        let e = species(name).ok_or_else(|| format!("VASP: {name:?} names no element"))?;
        out.extend(std::iter::repeat_n(e, n));
    }
    Ok(out)
}

/// Species of a VASP 4 file: symbols on the comment line (`Fe P O` or a
/// formula `Fe4P4O16`), else a symbol after each coordinate row.
fn vasp4_elements(title: &str, counts: &[usize], rows: &[&str]) -> Result<Vec<Element>, String> {
    let words: Vec<&str> = title.split_whitespace().collect();
    if let Ok(v) = group_elements(&words[..words.len().min(counts.len())], counts) {
        return Ok(v);
    }
    // A formula: one capitalised symbol per group.
    let mut symbols = Vec::new();
    let mut chars = title.chars().peekable();
    while let Some(c) = chars.next() {
        if c.is_ascii_uppercase() {
            let mut sym = c.to_string();
            if let Some(&l) = chars.peek()
                && l.is_ascii_lowercase()
            {
                sym.push(l);
                chars.next();
            }
            symbols.push(sym);
        }
    }
    let symbols: Vec<&str> = symbols.iter().map(String::as_str).collect();
    if symbols.len() == counts.len()
        && let Ok(v) = group_elements(&symbols, counts)
    {
        return Ok(v);
    }
    let total: usize = counts.iter().sum();
    rows.iter()
        .take(total)
        .map(|r| r.split_whitespace().nth(3).and_then(species))
        .collect::<Option<Vec<_>>>()
        .filter(|v| v.len() == total)
        .ok_or_else(|| {
            "VASP 4 file: no species names on the comment line or coordinate rows".into()
        })
}

/// Species names (empty for VASP 4) and atom counts from line 5 on, with
/// the index of the last counts line. VASP 5 wraps both over several lines
/// when there are many species groups.
fn species_and_counts<'a>(
    line: &dyn Fn(usize) -> Result<&'a str, String>,
) -> Result<(Vec<&'a str>, Vec<usize>, usize), String> {
    let all_ints = |l: &str| l.split_whitespace().all(|t| t.parse::<usize>().is_ok());
    let mut i = 5;
    let mut names: Vec<&str> = Vec::new();
    while !all_ints(line(i)?) {
        names.extend(line(i)?.split_whitespace());
        i += 1;
    }
    let mut counts: Vec<usize> = Vec::new();
    loop {
        counts.extend(
            line(i)?
                .split_whitespace()
                .map_while(|t| t.parse::<usize>().ok()),
        );
        if names.is_empty() || counts.len() >= names.len() {
            return Ok((names, counts, i));
        }
        i += 1;
        if !all_ints(line(i)?) {
            return Err("VASP: fewer atom counts than species".into());
        }
    }
}

/// Refuse lattice vectors that span no volume: they give no fractional
/// coordinates, and the cell angles come out as NaN.
fn check_cell(c: &Cell) -> Result<(), String> {
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let volume = dot(c[0], cross(c[1], c[2])).abs();
    let lengths: f64 = c.iter().map(|&v| dot(v, v).sqrt()).product();
    // The negated test also refuses NaN and overflow.
    if !(volume.is_finite() && volume > lengths * 1e-8) {
        return Err("VASP: the lattice vectors are linearly dependent".into());
    }
    Ok(())
}

fn read_vasp(text: &str) -> Result<HubStructure, String> {
    let lines: Vec<&str> = text.lines().collect();
    let line = |i: usize| -> Result<&str, String> {
        lines
            .get(i)
            .copied()
            .ok_or_else(|| "VASP: file ends early".to_string())
    };
    let title = line(0)?.trim();
    let mut raw: Cell = [[0.0; 3]; 3];
    for (k, row) in raw.iter_mut().enumerate() {
        let v = numbers(line(2 + k)?, 3, "lattice vector")?;
        *row = [v[0], v[1], v[2]];
    }
    let scale = scale_factors(line(1)?, &raw)?;
    let cell: Cell = raw.map(|r| [0, 1, 2].map(|j| r[j] * scale[j]));
    check_cell(&cell)?;
    // VASP 5 puts symbols before the counts (wrapped over several lines
    // for many species groups); VASP 4 has counts only.
    let (names, counts, mut i) = species_and_counts(&line)?;
    // Every atom needs a coordinate row, so larger counts are wrong; this
    // also keeps the declared counts from sizing an allocation.
    if counts
        .iter()
        .try_fold(0usize, |total, &n| total.checked_add(n))
        .is_none_or(|total| total > lines.len())
    {
        return Err("VASP: more atoms declared than coordinate rows".into());
    }
    if counts.iter().sum::<usize>() == 0 {
        return Err("VASP: no atoms".into());
    }
    i += 1;
    if line(i)?.trim_start().starts_with(['S', 's']) {
        i += 1;
    }
    let cartesian = line(i)?.trim_start().starts_with(['C', 'c', 'K', 'k']);
    let element_list = if names.is_empty() {
        vasp4_elements(title, &counts, &lines[i + 1..])?
    } else {
        group_elements(&names, &counts)?
    };
    let mut pos = Vec::with_capacity(element_list.len());
    for k in 0..element_list.len() {
        let v = numbers(line(i + 1 + k)?, 3, "coordinate")?;
        let p = [v[0], v[1], v[2]];
        pos.push(if cartesian {
            [0, 1, 2].map(|j| p[j] * scale[j])
        } else {
            [0, 1, 2].map(|j| (0..3).map(|r| p[r] * cell[r][j]).sum())
        });
    }
    let mut s = HubStructure::from_atoms(&element_list, pos, title);
    s.cell = Some(cell);
    Ok(s)
}

/// VASP 5 POSCAR with Cartesian coordinates; atoms are grouped by element
/// in order of first appearance, as the format requires.
pub(super) fn write(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    use std::fmt::Write as _;
    let cell = s.cell.ok_or("VASP needs a cell")?;
    let p = positions(s)?;
    let e = elements(s)?;
    let mut order: Vec<Element> = Vec::new();
    for x in &e {
        if !order.contains(x) {
            order.push(*x);
        }
    }
    let title = s.title.lines().next().unwrap_or("").trim();
    let mut out = format!(
        "{}\n   1.00000000000000\n",
        if title.is_empty() { "chematic" } else { title }
    );
    for r in &cell {
        let _ = writeln!(out, "  {:20.16} {:20.16} {:20.16}", r[0], r[1], r[2]);
    }
    let symbols: Vec<&str> = order.iter().map(|x| x.symbol()).collect();
    let counts: Vec<String> = order
        .iter()
        .map(|x| e.iter().filter(|y| *y == x).count().to_string())
        .collect();
    let _ = writeln!(out, "   {}", symbols.join("   "));
    let _ = writeln!(out, "   {}", counts.join("   "));
    out.push_str("Cartesian\n");
    for x in &order {
        for (q, _) in p.iter().zip(&e).filter(|(_, y)| *y == x) {
            let _ = writeln!(out, "  {:20.16} {:20.16} {:20.16}", q[0], q[1], q[2]);
        }
    }
    Ok(out)
}
