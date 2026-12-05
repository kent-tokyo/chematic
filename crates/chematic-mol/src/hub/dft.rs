//! Hub readers for SIESTA and GULP output files.

use std::collections::HashMap;

use chematic_core::Element;

use super::read::{element_from_label, select};
use super::{HubOptions, HubStructure};

const BOHR: f64 = 0.529_177_210_903;
const EV_PER_HARTREE: f64 = 27.211_386_245_988;

type Cell = [[f64; 3]; 3];

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "siesta" => siesta(text).map(|v| select(v, o)),
        "got" => gulp(text).map(|v| select(v, o)),
        _ => return super::inchi::read(id, text),
    })
}

fn triple(fields: &[&str]) -> Option<[f64; 3]> {
    let v: Vec<f64> = fields
        .iter()
        .take(3)
        .map(|t| t.trim_end_matches('*').parse().ok())
        .collect::<Option<_>>()?;
    <[f64; 3]>::try_from(v).ok()
}

/// Three vector rows after line `i`, skipping blank lines.
fn cell_after(lines: &[&str], i: usize) -> Option<Cell> {
    let rows: Vec<[f64; 3]> = lines[i + 1..]
        .iter()
        .filter(|l| !l.trim().is_empty())
        .take(3)
        .map(|l| triple(&l.split_whitespace().collect::<Vec<_>>()))
        .collect::<Option<_>>()?;
    <Cell>::try_from(rows).ok()
}

fn cartesian(f: [f64; 3], cell: &Cell) -> [f64; 3] {
    std::array::from_fn(|k| (0..3).map(|i| f[i] * cell[i][k]).sum())
}

/// The last `prefix = <number>` value in eV, in hartree.
fn last_energy_ev(text: &str, prefix: &str) -> Option<f64> {
    text.lines()
        .rev()
        .find_map(|l| l.trim_start().strip_prefix(prefix))
        .and_then(|r| r.trim_start_matches([' ', '=']).split_whitespace().next())
        .and_then(|v| v.parse::<f64>().ok())
        .map(|e| e / EV_PER_HARTREE)
}

// ---------------------------------------------------------------- SIESTA

#[derive(Clone, Copy, PartialEq)]
enum Units {
    Angstrom,
    Bohr,
    Fractional,
}

struct Frame {
    line: usize,
    units: Units,
    rows: Vec<([f64; 3], usize)>,
}

/// Species number to element; floating orbitals and ghosts have none.
fn siesta_species(text: &str) -> HashMap<usize, Element> {
    text.lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            match f.as_slice() {
                ["Species", "number:", n, "Atomic", "number:", z, ..] => {
                    let z: i32 = z.parse().ok()?;
                    let e = Element::from_atomic_number(u8::try_from(z).ok()?)?;
                    Some((n.parse().ok()?, e))
                }
                _ => None,
            }
        })
        .collect()
}

/// Rows `x y z species index` after line `i`, up to a blank line.
fn siesta_rows(lines: &[&str], i: usize, prefix: &str) -> Vec<([f64; 3], usize)> {
    lines[i + 1..]
        .iter()
        .map_while(|l| {
            let f: Vec<&str> = l.trim().strip_prefix(prefix)?.split_whitespace().collect();
            Some((triple(&f)?, f.get(3)?.parse().ok()?))
        })
        .collect()
}

fn siesta_frames(lines: &[&str]) -> Vec<Frame> {
    let mut frames: Vec<Frame> = Vec::new();
    for (i, l) in lines.iter().enumerate() {
        let t = l.trim();
        let units = if let Some(head) = t.strip_prefix("outcoor:") {
            if head.contains("(fractional)") {
                Units::Fractional
            } else if head.contains("(Bohr)") {
                Units::Bohr
            } else {
                Units::Angstrom
            }
        } else {
            continue;
        };
        frames.push(Frame {
            line: i,
            units,
            rows: siesta_rows(lines, i, ""),
        });
    }
    if frames.is_empty()
        && let Some(i) = lines.iter().position(|l| {
            l.trim()
                .starts_with("siesta: Atomic coordinates (Bohr) and species")
        })
    {
        frames.push(Frame {
            line: i,
            units: Units::Bohr,
            rows: siesta_rows(lines, i, "siesta:"),
        });
    }
    if frames.is_empty() {
        frames.extend(siesta_fdf_frame(lines));
    }
    frames.retain(|f| !f.rows.is_empty());
    frames
}

/// `name value` of the echoed fdf input (keys are case-insensitive).
fn fdf_value<'a>(lines: &[&'a str], name: &str) -> Option<Vec<&'a str>> {
    lines.iter().find_map(|l| {
        let mut f = l.split_whitespace();
        f.next()
            .filter(|k| k.eq_ignore_ascii_case(name))
            .map(|_| f.take_while(|t| !t.starts_with('#')).collect())
    })
}

/// The echoed `AtomicCoordinatesAndAtomicSpecies` block of a run that
/// stopped before printing coordinates.
fn siesta_fdf_frame(lines: &[&str]) -> Option<Frame> {
    let i = lines.iter().position(|l| {
        l.trim()
            .to_ascii_lowercase()
            .starts_with("%block atomiccoordinatesandatomicspecies")
    })?;
    let format = fdf_value(lines, "AtomicCoordinatesFormat")
        .and_then(|v| v.first().map(|f| f.to_ascii_lowercase()))
        .unwrap_or_else(|| "bohr".into());
    let lattice = fdf_value(lines, "LatticeConstant").and_then(|v| {
        let a: f64 = v.first()?.parse().ok()?;
        Some(
            if v.get(1).is_some_and(|u| u.eq_ignore_ascii_case("bohr")) {
                a * BOHR
            } else {
                a
            },
        )
    });
    let (units, scale) = match format.as_str() {
        "ang" | "notscaledcartesianang" => (Units::Angstrom, 1.0),
        "bohr" | "notscaledcartesianbohr" => (Units::Bohr, 1.0),
        "fractional" | "scaledbylatticevectors" => (Units::Fractional, 1.0),
        "scaledcartesian" => (Units::Angstrom, lattice?),
        _ => return None,
    };
    let rows = siesta_rows(lines, i, "")
        .into_iter()
        .map(|(p, sp)| (p.map(|x| x * scale), sp))
        .collect();
    Some(Frame {
        line: i,
        units,
        rows,
    })
}

fn siesta(text: &str) -> Result<Vec<HubStructure>, String> {
    let species = siesta_species(text);
    if species.is_empty() {
        return Err("SIESTA: no 'Species number: … Atomic number:' lines".into());
    }
    let lines: Vec<&str> = text.lines().collect();
    let cells: Vec<(usize, Cell)> = lines
        .iter()
        .enumerate()
        .filter(|(_, l)| l.trim().starts_with("outcell: Unit cell vectors (Ang):"))
        .filter_map(|(i, _)| Some((i, cell_after(&lines, i)?)))
        .collect();
    let frames = siesta_frames(&lines);
    if frames.is_empty() {
        return Err("SIESTA: no atomic coordinates".into());
    }
    let energy = last_energy_ev(text, "siesta:         Total =");
    let mut out = Vec::with_capacity(frames.len());
    for f in &frames {
        // The cell printed last before the block, else the first after it.
        let cell = cells
            .iter()
            .rev()
            .find(|(i, _)| *i < f.line)
            .or_else(|| cells.iter().find(|(i, _)| *i > f.line))
            .map(|(_, c)| *c);
        let mut elements = Vec::new();
        let mut positions = Vec::new();
        for &(p, sp) in &f.rows {
            let Some(&e) = species.get(&sp) else { continue };
            elements.push(e);
            positions.push(match f.units {
                Units::Angstrom => p,
                Units::Bohr => p.map(|x| x * BOHR),
                Units::Fractional => cartesian(
                    p,
                    &cell.ok_or("SIESTA: fractional coordinates without a cell")?,
                ),
            });
        }
        if elements.is_empty() {
            return Err("SIESTA: no atom with a known species".into());
        }
        let mut s = HubStructure::from_atoms(&elements, positions, "");
        s.cell = cell;
        s.energy_hartree = energy;
        out.push(s);
    }
    Ok(out)
}

// ---------------------------------------------------------------- GULP

/// Core rows `No. label c|s|bc|bs x y z …` of the table after line `i`;
/// shells are not atoms.
fn gulp_table(lines: &[&str], i: usize) -> Result<Vec<(Element, [f64; 3])>, String> {
    let mut rows = Vec::new();
    let mut dashes = 0;
    for l in &lines[i + 1..] {
        if l.trim_start().starts_with("---") {
            dashes += 1;
            if dashes == 3 {
                break;
            }
            continue;
        }
        if dashes < 2 || l.trim().is_empty() {
            continue;
        }
        // Input tables flag fitted values with a separate `*`.
        let f: Vec<&str> = l.split_whitespace().filter(|t| *t != "*").collect();
        if f.len() < 6 {
            return Err(format!("GULP: short coordinate row {l:?}"));
        }
        if matches!(f[2], "s" | "bs") {
            continue;
        }
        let letters: String = f[1].chars().take_while(char::is_ascii_alphabetic).collect();
        let e = element_from_label(&letters)
            .ok_or_else(|| format!("GULP: label {:?} names no element", f[1]))?;
        rows.push((
            e,
            triple(&f[3..]).ok_or_else(|| format!("GULP: bad coordinates {l:?}"))?,
        ));
    }
    Ok(rows)
}

/// The coordinates to report, best first: final Cartesian, final
/// fractional, cluster, then the input asymmetric unit.
const GULP_TABLES: [(&str, bool); 5] = [
    ("Final Cartesian coordinates :", false),
    ("Final cartesian coordinates of atoms :", false),
    ("Final fractional coordinates of atoms :", true),
    ("Cartesian coordinates of cluster :", false),
    ("Fractional coordinates of asymmetric unit :", true),
];

fn gulp_configuration(text: &str) -> Result<Option<HubStructure>, String> {
    let lines: Vec<&str> = text.lines().collect();
    let find = |head: &str| lines.iter().rposition(|l| l.trim() == head);
    let cell = find("Final Cartesian lattice vectors (Angstroms) :")
        .or_else(|| find("Cartesian lattice vectors (Angstroms) :"))
        .and_then(|i| cell_after(&lines, i));
    let Some((i, fractional)) = GULP_TABLES
        .iter()
        .find_map(|&(head, frac)| Some((find(head)?, frac)))
    else {
        return Ok(None);
    };
    let rows = gulp_table(&lines, i)?;
    if rows.is_empty() {
        return Err("GULP: coordinate table has no cores".into());
    }
    let positions = rows
        .iter()
        .map(|&(_, p)| match (fractional, &cell) {
            (false, _) => Ok(p),
            (true, Some(c)) => Ok(cartesian(p, c)),
            (true, None) => Err("GULP: fractional coordinates without lattice vectors"),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let elements: Vec<Element> = rows.iter().map(|&(e, _)| e).collect();
    let mut s = HubStructure::from_atoms(&elements, positions, "");
    s.cell = cell;
    s.energy_hartree = last_energy_ev(text, "Final energy =");
    Ok(Some(s))
}

fn gulp(text: &str) -> Result<Vec<HubStructure>, String> {
    if !text.contains("GULP") {
        return Err("GULP: not a GULP output".into());
    }
    // Input echo first, then one section per configuration.
    let mut parts: Vec<&str> = text.split("*  Output for configuration").collect();
    let input = parts.remove(0);
    let mut out = Vec::new();
    for part in &parts {
        // The input echo holds the starting structure of every configuration.
        let joined = format!("{input}\n{part}");
        out.extend(gulp_configuration(&joined)?);
    }
    if out.is_empty() {
        out.extend(gulp_configuration(input)?);
    }
    if out.is_empty() {
        return Err("GULP: no coordinates".into());
    }
    Ok(out)
}
