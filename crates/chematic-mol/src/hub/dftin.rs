//! Hub readers and writers for the structure parts of plane-wave and
//! localized-basis input files: CASTEP `.cell`, Quantum ESPRESSO `pw.x`
//! input (`pwi`), CP2K input (`cp2k`) and SIESTA `fdf`.
//!
//! Only the geometry, cell, charge and multiplicity are read. Anything that
//! would need a guess (a `pw.x` Bravais index other than 0-4, 6 or 8, an unknown
//! unit, a cell given only by another file) is refused.

use std::collections::HashMap;
use std::fmt::Write as _;

use chematic_core::Element;

use super::graph::{elements, positions};
use super::read::element_from_label;
use super::write_more::first_line;
use super::{HubOptions, HubStructure};

const BOHR: f64 = 0.529_177_210_903;

type Cell = [[f64; 3]; 3];
type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    Some(
        match id {
            "cell" => castep_cell(text),
            "pwi" => pwi(text),
            "cp2k" => cp2k(text),
            "fdf" => fdf(text),
            _ => return None,
        }
        .map(|s| vec![s]),
    )
}

/// `None` when `id` is not one of these formats.
pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "cell" => |s, _| write_cell(s),
        "pwi" => |s, _| write_pwi(s),
        "cp2k" => |s, _| write_cp2k(s),
        "fdf" => |s, _| write_fdf(s),
        _ => return None,
    })
}

// ---------------------------------------------------------------- shared

fn num(t: &str) -> Option<f64> {
    crate::numeric_token::parse_fortran_float(t)
        .ok()
        .filter(|v| v.is_finite())
}

fn triple(f: &[&str]) -> Option<[f64; 3]> {
    Some([num(f.first()?)?, num(f.get(1)?)?, num(f.get(2)?)?])
}

fn scaled(v: [f64; 3], k: f64) -> [f64; 3] {
    v.map(|x| x * k)
}

fn fractional(f: [f64; 3], cell: &Cell) -> [f64; 3] {
    std::array::from_fn(|k| (0..3).map(|i| f[i] * cell[i][k]).sum())
}

/// Cell from lengths (Å) and angles α, β, γ (degrees), a along x and b in
/// the xy plane.
fn cell_from_parameters(p: [f64; 6]) -> Result<Cell, String> {
    let [a, b, c, al, be, ga] = p;
    let (ca, cb, cg) = (
        al.to_radians().cos(),
        be.to_radians().cos(),
        ga.to_radians().cos(),
    );
    let sg = ga.to_radians().sin();
    if !(a > 0.0 && b > 0.0 && c > 0.0 && sg.abs() > 1e-8) {
        return Err("degenerate cell parameters".into());
    }
    let cx = c * cb;
    let cy = c * (ca - cb * cg) / sg;
    let cz2 = c * c - cx * cx - cy * cy;
    if cz2.is_nan() || cz2 <= 0.0 {
        return Err("impossible cell angles".into());
    }
    let zero = |x: f64| if x.abs() < 1e-12 { 0.0 } else { x };
    Ok([
        [a, 0.0, 0.0],
        [zero(b * cg), b * sg, 0.0],
        [zero(cx), zero(cy), cz2.sqrt()],
    ])
}

/// An element named by an atom label such as `Fe`, `Fe1`, `O_a` or `26`.
fn labelled(label: &str) -> Result<Element, String> {
    if let Ok(z) = label.split(':').next().unwrap_or(label).parse::<u8>() {
        return Element::from_atomic_number(z).ok_or_else(|| format!("no element {z}"));
    }
    let letters: String = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    element_from_label(&letters).ok_or_else(|| format!("{label:?} names no element"))
}

fn structure(atoms: Vec<(Element, [f64; 3])>, title: &str) -> Result<HubStructure, String> {
    if atoms.is_empty() {
        return Err("no atoms".into());
    }
    let (e, p): (Vec<_>, Vec<_>) = atoms.into_iter().unzip();
    Ok(HubStructure::from_atoms(&e, p, title))
}

fn atoms_of(s: &HubStructure) -> Result<Vec<(Element, [f64; 3])>, String> {
    Ok(elements(s)?
        .into_iter()
        .zip(positions(s)?.iter().copied())
        .collect())
}

fn species(atoms: &[(Element, [f64; 3])]) -> Vec<Element> {
    let mut out: Vec<Element> = Vec::new();
    for (e, _) in atoms {
        if !out.contains(e) {
            out.push(*e);
        }
    }
    out
}

fn row(v: [f64; 3]) -> String {
    format!("{:18.10} {:18.10} {:18.10}", v[0], v[1], v[2])
}

// ---------------------------------------------------------------- CASTEP

/// `%BLOCK name` ... `%ENDBLOCK` contents, keyed by the name without
/// underscores, lower case.
fn blocks(text: &str, comments: &[char]) -> HashMap<String, Vec<String>> {
    let mut out = HashMap::new();
    let mut open: Option<(String, Vec<String>)> = None;
    for raw in text.lines() {
        let l = raw.split(comments).next().unwrap_or("").trim();
        if l.is_empty() {
            continue;
        }
        let lower = l.to_ascii_lowercase();
        if let Some(name) = lower.strip_prefix("%block") {
            open = Some((normal(name), Vec::new()));
        } else if lower.starts_with("%endblock") {
            if let Some((k, v)) = open.take() {
                out.insert(k, v);
            }
        } else if let Some((_, v)) = &mut open {
            v.push(l.to_string());
        }
    }
    out
}

/// fdf and CASTEP names ignore case, `_`, `-` and `.`.
fn normal(name: &str) -> String {
    name.trim()
        .chars()
        .filter(|c| !matches!(c, '_' | '-' | '.'))
        .collect::<String>()
        .to_ascii_lowercase()
}

/// Length factor of a leading unit line of a CASTEP block, and the rest.
fn castep_unit(rows: &[String]) -> Result<(f64, &[String]), String> {
    let Some(first) = rows.first() else {
        return Ok((1.0, rows));
    };
    let f: Vec<&str> = first.split_whitespace().collect();
    if f.len() != 1 {
        return Ok((1.0, rows));
    }
    let k = match f[0].to_ascii_lowercase().as_str() {
        "ang" => 1.0,
        "bohr" | "a0" => BOHR,
        "nm" => 10.0,
        other => return Err(format!("CASTEP cell: unsupported length unit {other:?}")),
    };
    Ok((k, &rows[1..]))
}

fn castep_cell(text: &str) -> Result<HubStructure, String> {
    let b = blocks(text, &['#', '!']);
    let cell = if let Some(rows) = b.get("latticecart") {
        let (k, rows) = castep_unit(rows)?;
        let v = rows
            .iter()
            .map(|r| triple(&r.split_whitespace().collect::<Vec<_>>()).map(|t| scaled(t, k)))
            .collect::<Option<Vec<_>>>()
            .ok_or("CASTEP cell: bad LATTICE_CART row")?;
        Cell::try_from(v).map_err(|_| "CASTEP cell: LATTICE_CART needs 3 rows")?
    } else if let Some(rows) = b.get("latticeabc") {
        let (k, rows) = castep_unit(rows)?;
        let v: Vec<f64> = rows
            .iter()
            .flat_map(|r| r.split_whitespace())
            .filter_map(num)
            .collect();
        let [a, bb, c, al, be, ga] = v[..] else {
            return Err("CASTEP cell: LATTICE_ABC needs 6 numbers".into());
        };
        cell_from_parameters([a * k, bb * k, c * k, al, be, ga])?
    } else {
        return Err("CASTEP cell: no LATTICE_CART or LATTICE_ABC block".into());
    };
    let (rows, frac) = match (b.get("positionsfrac"), b.get("positionsabs")) {
        (Some(r), None) => (r, true),
        (None, Some(r)) => (r, false),
        _ => return Err("CASTEP cell: needs one of POSITIONS_FRAC or POSITIONS_ABS".into()),
    };
    let (k, rows) = if frac {
        (1.0, rows.as_slice())
    } else {
        castep_unit(rows)?
    };
    let atoms = rows
        .iter()
        .map(|r| {
            let f: Vec<&str> = r.split_whitespace().collect();
            let p = triple(f.get(1..).unwrap_or_default())
                .ok_or_else(|| format!("CASTEP cell: bad position row {r:?}"))?;
            let e = labelled(f[0])?;
            Ok((
                e,
                if frac {
                    fractional(p, &cell)
                } else {
                    scaled(p, k)
                },
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut s = structure(atoms, "")?;
    s.cell = Some(cell);
    Ok(s)
}

fn write_cell(s: &HubStructure) -> Result<String, String> {
    let cell = s.cell.ok_or("CASTEP .cell needs a cell")?;
    let mut out = String::from("%BLOCK LATTICE_CART\n");
    for r in cell {
        let _ = writeln!(out, "{}", row(r));
    }
    out.push_str("%ENDBLOCK LATTICE_CART\n\n%BLOCK POSITIONS_ABS\n");
    for (e, p) in atoms_of(s)? {
        let _ = writeln!(out, "{:<3} {}", e.symbol(), row(p));
    }
    out.push_str("%ENDBLOCK POSITIONS_ABS\n");
    Ok(out)
}

// ---------------------------------------------------------------- pw.x

/// `key = value` pairs of every Fortran namelist, keys lower case.
fn namelist(lines: &[&str]) -> HashMap<String, String> {
    let mut out = HashMap::new();
    let mut inside = false;
    for l in lines {
        let t = l.trim();
        if t.starts_with('&') {
            inside = true;
            continue;
        }
        if t.starts_with('/') {
            inside = false;
            continue;
        }
        if !inside {
            continue;
        }
        for pair in t.split(',') {
            if let Some((k, v)) = pair.split_once('=') {
                out.insert(
                    k.trim().to_ascii_lowercase(),
                    v.trim().trim_matches(['\'', '"']).to_string(),
                );
            }
        }
    }
    out
}

/// The card `name`: its unit option and the lines after it.
fn card<'a>(lines: &'a [&'a str], name: &str) -> Option<(String, &'a [&'a str])> {
    lines.iter().enumerate().find_map(|(i, l)| {
        let t = l.trim();
        let head = t
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .next()?;
        head.eq_ignore_ascii_case(name).then(|| {
            let unit = t[head.len()..]
                .trim()
                .trim_matches(['{', '}', '(', ')', ' '])
                .to_ascii_lowercase();
            (unit, &lines[i + 1..])
        })
    })
}

fn pwi_value(n: &HashMap<String, String>, key: &str) -> Option<f64> {
    n.get(key).and_then(|v| num(v))
}

/// The alat length in Å (`celldm(1)` in bohr, or `A`).
fn alat(n: &HashMap<String, String>) -> Option<f64> {
    pwi_value(n, "celldm(1)")
        .map(|v| v * BOHR)
        .or_else(|| pwi_value(n, "a"))
}

fn pwi_cell(lines: &[&str], n: &HashMap<String, String>) -> Result<Cell, String> {
    let ibrav: i32 = n
        .get("ibrav")
        .and_then(|v| v.parse().ok())
        .ok_or("pwi: no ibrav in &SYSTEM")?;
    if ibrav != 0 {
        let a = alat(n).ok_or("pwi: ibrav without celldm(1) or A")?;
        let h = a / 2.0;
        // b/a and c/a: celldm(2), celldm(3) or B/A, C/A.
        let ratio = |celldm: &str, length: &str| {
            pwi_value(n, celldm)
                .or_else(|| Some(pwi_value(n, length)? / pwi_value(n, "a")?))
                .filter(|v| *v > 0.0)
                .ok_or_else(|| format!("pwi: ibrav={ibrav} needs {celldm}"))
        };
        return match ibrav {
            1 => Ok([[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]]),
            2 => Ok([[-h, 0.0, h], [0.0, h, h], [-h, h, 0.0]]),
            3 => Ok([[h, h, h], [-h, h, h], [-h, -h, h]]),
            4 => Ok([
                [a, 0.0, 0.0],
                [-h, h * 3f64.sqrt(), 0.0],
                [0.0, 0.0, a * ratio("celldm(3)", "c")?],
            ]),
            6 => Ok([
                [a, 0.0, 0.0],
                [0.0, a, 0.0],
                [0.0, 0.0, a * ratio("celldm(3)", "c")?],
            ]),
            8 => Ok([
                [a, 0.0, 0.0],
                [0.0, a * ratio("celldm(2)", "b")?, 0.0],
                [0.0, 0.0, a * ratio("celldm(3)", "c")?],
            ]),
            other => Err(format!(
                "pwi: ibrav={other} is not supported; give CELL_PARAMETERS with ibrav=0"
            )),
        };
    }
    let (unit, rows) = card(lines, "CELL_PARAMETERS").ok_or("pwi: no CELL_PARAMETERS")?;
    let k = match unit.as_str() {
        "angstrom" => 1.0,
        "bohr" => BOHR,
        "alat" | "" => alat(n).ok_or("pwi: alat cell without celldm(1) or A")?,
        other => return Err(format!("pwi: unsupported CELL_PARAMETERS unit {other:?}")),
    };
    let v = rows
        .iter()
        .filter(|l| !l.trim().is_empty())
        .take(3)
        .map(|l| triple(&l.split_whitespace().collect::<Vec<_>>()).map(|t| scaled(t, k)))
        .collect::<Option<Vec<_>>>()
        .ok_or("pwi: bad CELL_PARAMETERS row")?;
    Cell::try_from(v).map_err(|_| "pwi: CELL_PARAMETERS needs 3 rows".into())
}

fn pwi(text: &str) -> Result<HubStructure, String> {
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.split(['!', '#']).next().unwrap_or(""))
        .collect();
    let n = namelist(&lines);
    let count: usize = n
        .get("nat")
        .and_then(|v| v.parse().ok())
        .ok_or("pwi: no nat in &SYSTEM")?;
    if count > lines.len() {
        return Err("pwi: nat exceeds the file length".into());
    }
    let cell = pwi_cell(&lines, &n)?;
    let (unit, rows) = card(&lines, "ATOMIC_POSITIONS").ok_or("pwi: no ATOMIC_POSITIONS")?;
    let place = |p: [f64; 3]| -> Result<[f64; 3], String> {
        Ok(match unit.as_str() {
            "angstrom" => p,
            "bohr" => scaled(p, BOHR),
            "crystal" => fractional(p, &cell),
            "alat" | "" => scaled(p, alat(&n).ok_or("pwi: alat without celldm(1) or A")?),
            other => return Err(format!("pwi: unsupported ATOMIC_POSITIONS unit {other:?}")),
        })
    };
    let atoms = rows
        .iter()
        .filter(|l| !l.trim().is_empty())
        .take(count)
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            let p = triple(f.get(1..).unwrap_or_default())
                .ok_or_else(|| format!("pwi: bad position line {l:?}"))?;
            Ok((labelled(f[0])?, place(p)?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    if atoms.len() != count {
        return Err("pwi: fewer positions than nat".into());
    }
    let mut s = structure(atoms, n.get("title").map_or("", String::as_str))?;
    s.cell = Some(cell);
    s.charge = pwi_value(&n, "tot_charge").map(|q| q.round() as i32);
    Ok(s)
}

fn write_pwi(s: &HubStructure) -> Result<String, String> {
    let cell = s.cell.ok_or("pw.x input needs a cell")?;
    let atoms = atoms_of(s)?;
    let kinds = species(&atoms);
    let mut out = String::from("&CONTROL\n  calculation = 'scf'\n");
    let title = first_line(&s.title).replace(['\'', '!', '#', ','], " ");
    if !title.trim().is_empty() {
        let _ = writeln!(out, "  title = '{}'", title.trim());
    }
    let _ = write!(
        out,
        "/\n&SYSTEM\n  ibrav = 0\n  nat = {}\n  ntyp = {}\n",
        atoms.len(),
        kinds.len()
    );
    if let Some(q) = s.charge.filter(|&q| q != 0) {
        let _ = writeln!(out, "  tot_charge = {q}");
    }
    out.push_str("/\n&ELECTRONS\n/\nATOMIC_SPECIES\n");
    for e in &kinds {
        let _ = writeln!(out, "  {:<3} 1.0 {}.UPF", e.symbol(), e.symbol());
    }
    out.push_str("CELL_PARAMETERS angstrom\n");
    for r in cell {
        let _ = writeln!(out, "  {}", row(r));
    }
    out.push_str("ATOMIC_POSITIONS angstrom\n");
    for (e, p) in atoms {
        let _ = writeln!(out, "  {:<3} {}", e.symbol(), row(p));
    }
    Ok(out)
}

// ---------------------------------------------------------------- CP2K

struct Cp2k<'a> {
    /// Section path (upper case, without `&`) and the line's fields.
    lines: Vec<(Vec<String>, Vec<&'a str>)>,
}

impl<'a> Cp2k<'a> {
    fn parse(text: &'a str) -> Self {
        let mut path: Vec<String> = Vec::new();
        let mut lines = Vec::new();
        for raw in text.lines() {
            let l = raw.split(['#', '!']).next().unwrap_or("").trim();
            let f: Vec<&str> = l.split_whitespace().collect();
            let Some(first) = f.first() else { continue };
            if first.eq_ignore_ascii_case("&END") {
                path.pop();
            } else if let Some(name) = first.strip_prefix('&') {
                path.push(name.to_ascii_uppercase());
                lines.push((path.clone(), f));
            } else {
                lines.push((path.clone(), f));
            }
        }
        Self { lines }
    }

    /// Lines directly inside the section ending in `tail`.
    fn section(&self, tail: &[&str]) -> impl Iterator<Item = &Vec<&'a str>> {
        self.lines
            .iter()
            .filter(move |(p, f)| {
                p.len() >= tail.len()
                    && p[p.len() - tail.len()..]
                        .iter()
                        .zip(tail)
                        .all(|(a, b)| a == b)
                    && !f[0].starts_with('&')
            })
            .map(|(_, f)| f)
    }

    fn keyword(&self, tail: &[&str], key: &str) -> Option<&[&'a str]> {
        self.section(tail)
            .find(|f| f[0].eq_ignore_ascii_case(key))
            .map(|f| &f[1..])
    }
}

/// Factor to Å of a CP2K `[unit]` token.
fn cp2k_unit(token: &str) -> Result<f64, String> {
    match token.trim_matches(['[', ']']).to_ascii_lowercase().as_str() {
        "angstrom" => Ok(1.0),
        "bohr" | "au" => Ok(BOHR),
        "nm" => Ok(10.0),
        other => Err(format!("CP2K: unsupported length unit {other:?}")),
    }
}

fn split_unit<'a, 'b>(f: &'b [&'a str]) -> Result<(f64, &'b [&'a str]), String> {
    match f.first() {
        Some(t) if t.starts_with('[') => Ok((cp2k_unit(t)?, &f[1..])),
        _ => Ok((1.0, f)),
    }
}

fn cp2k_cell(c: &Cp2k) -> Result<Cell, String> {
    let cell = ["SUBSYS", "CELL"];
    if let Some(abc) = c.keyword(&cell, "ABC") {
        let (k, abc) = split_unit(abc)?;
        let v = triple(abc).ok_or("CP2K: bad ABC")?;
        let angles = match c.keyword(&cell, "ALPHA_BETA_GAMMA") {
            Some(a) => triple(a).ok_or("CP2K: bad ALPHA_BETA_GAMMA")?,
            None => [90.0; 3],
        };
        return cell_from_parameters([
            v[0] * k,
            v[1] * k,
            v[2] * k,
            angles[0],
            angles[1],
            angles[2],
        ]);
    }
    let mut out = [[0.0; 3]; 3];
    for (row, key) in out.iter_mut().zip(["A", "B", "C"]) {
        let v = c
            .keyword(&cell, key)
            .ok_or("CP2K: no &CELL with ABC or A, B, C")?;
        let (k, v) = split_unit(v)?;
        *row = scaled(triple(v).ok_or("CP2K: bad cell vector")?, k);
    }
    Ok(out)
}

fn cp2k(text: &str) -> Result<HubStructure, String> {
    let c = Cp2k::parse(text);
    let coord = ["SUBSYS", "COORD"];
    let mut factor = 1.0;
    let mut scaled_rows = false;
    let mut rows = Vec::new();
    for f in c.section(&coord) {
        if f[0].eq_ignore_ascii_case("UNIT") {
            factor = cp2k_unit(f.get(1).ok_or("CP2K: UNIT without a value")?)?;
        } else if f[0].eq_ignore_ascii_case("SCALED") {
            scaled_rows = f.get(1).is_none_or(|v| {
                !["F", "FALSE", ".FALSE.", "NO"]
                    .iter()
                    .any(|x| v.eq_ignore_ascii_case(x))
            });
        } else {
            rows.push(f);
        }
    }
    if rows.is_empty() {
        return Err("CP2K: no &COORD section (coordinates in another file are not read)".into());
    }
    let cell = cp2k_cell(&c);
    let cell = match cell {
        Ok(v) => Some(v),
        Err(e) if scaled_rows => return Err(e),
        Err(_) => None,
    };
    let atoms = rows
        .into_iter()
        .map(|f| {
            let p = triple(f.get(1..).unwrap_or_default())
                .ok_or_else(|| format!("CP2K: bad coordinate line {f:?}"))?;
            let p = match (scaled_rows, &cell) {
                (true, Some(c)) => fractional(p, c),
                _ => scaled(p, factor),
            };
            Ok((labelled(f[0])?, p))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let title = c
        .keyword(&["GLOBAL"], "PROJECT")
        .or_else(|| c.keyword(&["GLOBAL"], "PROJECT_NAME"))
        .and_then(|v| v.first().copied())
        .unwrap_or("");
    let mut s = structure(atoms, title)?;
    s.cell = cell;
    let integer = |key: &str| c.keyword(&["DFT"], key)?.first()?.parse::<i32>().ok();
    s.charge = integer("CHARGE");
    s.multiplicity = integer("MULTIPLICITY")
        .or_else(|| integer("MULTIP"))
        .and_then(|m| u32::try_from(m).ok());
    Ok(s)
}

fn write_cp2k(s: &HubStructure) -> Result<String, String> {
    let cell = s.cell.ok_or("CP2K input needs a cell")?;
    let atoms = atoms_of(s)?;
    let project: String = first_line(&s.title)
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
        .collect();
    let project = if project.is_empty() {
        "chematic".to_string()
    } else {
        project
    };
    let mut out = format!("&GLOBAL\n  PROJECT {project}\n&END GLOBAL\n&FORCE_EVAL\n");
    if s.charge.is_some() || s.multiplicity.is_some() {
        out.push_str("  &DFT\n");
        if let Some(q) = s.charge {
            let _ = writeln!(out, "    CHARGE {q}");
        }
        if let Some(m) = s.multiplicity {
            let _ = writeln!(out, "    MULTIPLICITY {m}");
        }
        out.push_str("  &END DFT\n");
    }
    out.push_str("  &SUBSYS\n    &CELL\n");
    for (key, v) in ["A", "B", "C"].iter().zip(cell) {
        let _ = writeln!(out, "      {key} {}", row(v));
    }
    out.push_str("    &END CELL\n    &COORD\n");
    for (e, p) in atoms {
        let _ = writeln!(out, "      {:<3} {}", e.symbol(), row(p));
    }
    out.push_str("    &END COORD\n  &END SUBSYS\n&END FORCE_EVAL\n");
    Ok(out)
}

// ---------------------------------------------------------------- SIESTA

struct Fdf {
    keys: HashMap<String, Vec<String>>,
    blocks: HashMap<String, Vec<String>>,
}

impl Fdf {
    fn parse(text: &str) -> Self {
        let blocks = blocks(text, &['#', '!', ';']);
        let mut keys = HashMap::new();
        let mut inside = false;
        for raw in text.lines() {
            let l = raw.split(['#', '!', ';']).next().unwrap_or("").trim();
            let lower = l.to_ascii_lowercase();
            if lower.starts_with("%block") {
                inside = true;
            } else if lower.starts_with("%endblock") {
                inside = false;
            } else if !inside {
                let mut f = l.split_whitespace();
                if let Some(k) = f.next() {
                    keys.entry(normal(k))
                        .or_insert_with(|| f.map(str::to_string).collect());
                }
            }
        }
        Self { keys, blocks }
    }

    fn word(&self, key: &str) -> Option<&str> {
        self.keys.get(key)?.first().map(String::as_str)
    }
}

fn fdf_length(value: f64, unit: Option<&str>) -> Result<f64, String> {
    match unit.map(str::to_ascii_lowercase).as_deref() {
        Some("ang") => Ok(value),
        Some("bohr") | None => Ok(value * BOHR),
        Some("nm") => Ok(value * 10.0),
        Some(other) => Err(format!("fdf: unsupported length unit {other:?}")),
    }
}

fn fdf_rows(rows: &[String]) -> Result<Vec<[f64; 3]>, String> {
    rows.iter()
        .map(|r| triple(&r.split_whitespace().collect::<Vec<_>>()))
        .collect::<Option<_>>()
        .ok_or_else(|| "fdf: bad vector row".into())
}

fn fdf_cell(f: &Fdf, constant: Option<f64>) -> Result<Option<Cell>, String> {
    if let Some(rows) = f.blocks.get("latticevectors") {
        let a = constant.ok_or("fdf: LatticeVectors without LatticeConstant")?;
        let v: Vec<_> = fdf_rows(rows)?.into_iter().map(|r| scaled(r, a)).collect();
        return Cell::try_from(v)
            .map(Some)
            .map_err(|_| "fdf: LatticeVectors needs 3 rows".into());
    }
    if let Some(rows) = f.blocks.get("latticeparameters") {
        let a = constant.ok_or("fdf: LatticeParameters without LatticeConstant")?;
        let v: Vec<f64> = rows
            .iter()
            .flat_map(|r| r.split_whitespace())
            .filter_map(num)
            .collect();
        let [x, y, z, al, be, ga] = v[..] else {
            return Err("fdf: LatticeParameters needs 6 numbers".into());
        };
        return cell_from_parameters([x * a, y * a, z * a, al, be, ga]).map(Some);
    }
    Ok(None)
}

fn fdf(text: &str) -> Result<HubStructure, String> {
    let f = Fdf::parse(text);
    if f.keys.contains_key("%include") {
        return Err("fdf: %include files are not read".into());
    }
    let constant = match f.word("latticeconstant").map(num) {
        Some(v) => Some(fdf_length(
            v.ok_or("fdf: bad LatticeConstant")?,
            f.keys["latticeconstant"].get(1).map(String::as_str),
        )?),
        None => None,
    };
    let cell = fdf_cell(&f, constant)?;
    let mut kinds: HashMap<usize, Element> = HashMap::new();
    for r in f
        .blocks
        .get("chemicalspecieslabel")
        .ok_or("fdf: no ChemicalSpeciesLabel block")?
    {
        let w: Vec<&str> = r.split_whitespace().collect();
        let [index, z, ..] = w[..] else {
            return Err(format!("fdf: bad species row {r:?}"));
        };
        let index = index
            .parse()
            .map_err(|_| format!("fdf: bad species row {r:?}"))?;
        let z: i32 = z
            .parse()
            .map_err(|_| format!("fdf: bad species row {r:?}"))?;
        // Ghost (negative) and synthetic (> 200) species have no element.
        if let Some(e) = u8::try_from(z).ok().and_then(Element::from_atomic_number) {
            kinds.insert(index, e);
        }
    }
    let format = normal(f.word("atomiccoordinatesformat").unwrap_or("bohr"));
    let convert = |p: [f64; 3]| -> Result<[f64; 3], String> {
        Ok(match format.as_str() {
            "ang" | "notscaledcartesianang" => p,
            "bohr" | "notscaledcartesianbohr" => scaled(p, BOHR),
            "scaledcartesian" | "latticeconstant" => scaled(
                p,
                constant.ok_or("fdf: scaled coordinates need LatticeConstant")?,
            ),
            "fractional" | "scaledbylatticevectors" => {
                fractional(p, &cell.ok_or("fdf: fractional coordinates need a cell")?)
            }
            other => return Err(format!("fdf: unsupported coordinate format {other:?}")),
        })
    };
    let atoms = f
        .blocks
        .get("atomiccoordinatesandatomicspecies")
        .ok_or("fdf: no AtomicCoordinatesAndAtomicSpecies block")?
        .iter()
        .map(|r| {
            let w: Vec<&str> = r.split_whitespace().collect();
            let p = triple(&w).ok_or_else(|| format!("fdf: bad coordinate row {r:?}"))?;
            let e = w
                .get(3)
                .and_then(|k| kinds.get(&k.parse().ok()?))
                .ok_or_else(|| format!("fdf: row {r:?} names no element species"))?;
            Ok((*e, convert(p)?))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let mut s = structure(atoms, f.word("systemname").unwrap_or(""))?;
    s.cell = cell;
    s.charge = f.word("netcharge").and_then(num).map(|q| q.round() as i32);
    Ok(s)
}

fn write_fdf(s: &HubStructure) -> Result<String, String> {
    let atoms = atoms_of(s)?;
    let kinds = species(&atoms);
    let title: String = first_line(&s.title)
        .split(['#', '!', ';'])
        .next()
        .unwrap_or("")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join("_");
    let mut out = String::new();
    if !title.is_empty() {
        let _ = writeln!(out, "SystemName {title}");
    }
    let _ = write!(
        out,
        "NumberOfAtoms {}\nNumberOfSpecies {}\n",
        atoms.len(),
        kinds.len()
    );
    if let Some(q) = s.charge.filter(|&q| q != 0) {
        let _ = writeln!(out, "NetCharge {q}");
    }
    out.push_str("%block ChemicalSpeciesLabel\n");
    for (k, e) in kinds.iter().enumerate() {
        let _ = writeln!(out, "  {} {} {}", k + 1, e.atomic_number(), e.symbol());
    }
    out.push_str("%endblock ChemicalSpeciesLabel\n");
    if let Some(c) = s.cell {
        out.push_str("LatticeConstant 1.0 Ang\n%block LatticeVectors\n");
        for r in c {
            let _ = writeln!(out, "  {}", row(r));
        }
        out.push_str("%endblock LatticeVectors\n");
    }
    out.push_str("AtomicCoordinatesFormat Ang\n%block AtomicCoordinatesAndAtomicSpecies\n");
    for (e, p) in atoms {
        let k = kinds.iter().position(|x| *x == e).unwrap_or(0) + 1;
        let _ = writeln!(out, "  {} {k}", row(p));
    }
    out.push_str("%endblock AtomicCoordinatesAndAtomicSpecies\n");
    Ok(out)
}
