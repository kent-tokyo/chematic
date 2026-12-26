//! Hub readers for periodic-code results: VASP `XDATCAR`, `OUTCAR` and
//! `vasprun.xml`, FHI-aims output and CP2K output.
//!
//! Each geometry becomes one structure; the usual frame selection applies.
//! Energies are converted to Hartree: VASP's energy extrapolated to zero
//! smearing, FHI-aims' corrected total energy and CP2K's total energy.

use chematic_core::Element;

use super::read::{element_from_label, select};
use super::vasp::species;
use super::{HubOptions, HubStructure};

const EV_PER_HARTREE: f64 = 27.211_386_245_988;

type Cell = [[f64; 3]; 3];
type Frames = Result<Vec<HubStructure>, String>;

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str, o: &HubOptions) -> Option<Frames> {
    let frames = match id {
        "xdatcar" => xdatcar(text),
        "outcar" => outcar(text),
        "vasprun" => vasprun(text),
        "aimsout" => aims(text),
        "cp2kout" => cp2k(text),
        _ => return None,
    };
    Some(frames.and_then(|f| {
        if f.is_empty() {
            return Err(format!("{id}: no structure found"));
        }
        Ok(select(f, o))
    }))
}

fn number(t: &str) -> Option<f64> {
    t.parse::<f64>().ok().filter(|v| v.is_finite())
}

fn triple<'a>(mut f: impl Iterator<Item = &'a str>) -> Option<[f64; 3]> {
    Some([number(f.next()?)?, number(f.next()?)?, number(f.next()?)?])
}

fn words(line: &str) -> Option<[f64; 3]> {
    triple(line.split_whitespace())
}

fn fractional(f: [f64; 3], cell: &Cell) -> [f64; 3] {
    std::array::from_fn(|k| (0..3).map(|i| f[i] * cell[i][k]).sum())
}

fn frame(elements: &[Element], positions: Vec<[f64; 3]>, cell: Option<Cell>) -> HubStructure {
    let mut s = HubStructure::from_atoms(elements, positions, "");
    s.cell = cell;
    s
}

/// Three vector rows starting at `lines[at]`.
fn cell_at(lines: &[&str], at: usize) -> Option<Cell> {
    Some([
        words(lines.get(at)?)?,
        words(lines.get(at + 1)?)?,
        words(lines.get(at + 2)?)?,
    ])
}

// ---------------------------------------------------------------- XDATCAR

/// The POSCAR-like header at `lines[at]`: cell, species per atom and the
/// number of lines it takes.
fn xdatcar_header(lines: &[&str], at: usize) -> Option<(Cell, Vec<Element>, usize)> {
    let scale = number(lines.get(at + 1)?.trim())?;
    let raw = cell_at(lines, at + 2)?;
    let cell = raw.map(|r| r.map(|x| x * scale));
    let names: Vec<&str> = lines.get(at + 5)?.split_whitespace().collect();
    let counts: Vec<usize> = lines
        .get(at + 6)?
        .split_whitespace()
        .map(|t| t.parse().ok())
        .collect::<Option<_>>()?;
    if names.len() != counts.len() || scale <= 0.0 {
        return None;
    }
    let mut elements = Vec::new();
    for (name, n) in names.iter().zip(counts) {
        let e = species(name)?;
        if n > lines.len() {
            return None;
        }
        elements.extend(std::iter::repeat_n(e, n));
    }
    (!elements.is_empty() && elements.len() <= lines.len()).then_some((cell, elements, 7))
}

fn xdatcar(text: &str) -> Frames {
    let lines: Vec<&str> = text.lines().collect();
    let (mut cell, mut elements, mut i) = xdatcar_header(&lines, 0)
        .ok_or("XDATCAR: bad header (VASP 5 species and count lines are needed)")?;
    let mut out = Vec::new();
    while i < lines.len() {
        let line = lines[i].trim();
        if line.starts_with("Direct") {
            let rows = lines
                .get(i + 1..i + 1 + elements.len())
                .ok_or("XDATCAR: a configuration is cut short")?;
            let positions = rows
                .iter()
                .map(|r| words(r).map(|f| fractional(f, &cell)))
                .collect::<Option<Vec<_>>>()
                .ok_or("XDATCAR: bad coordinate row")?;
            out.push(frame(&elements, positions, Some(cell)));
            i += 1 + elements.len();
        } else if line.is_empty() {
            i += 1;
        } else {
            // A variable-cell run repeats the header before each frame.
            let (c, e, n) =
                xdatcar_header(&lines, i).ok_or_else(|| format!("XDATCAR: unexpected {line:?}"))?;
            (cell, elements) = (c, e);
            i += n;
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------- OUTCAR

/// Species per atom, from `VRHFIN =Fe:` and `ions per type =`.
fn outcar_elements(lines: &[&str]) -> Result<Vec<Element>, String> {
    let kinds = lines
        .iter()
        .filter_map(|l| l.trim().strip_prefix("VRHFIN ="))
        .map(|r| {
            let name = r.split(':').next().unwrap_or("").trim();
            species(name).ok_or_else(|| format!("OUTCAR: {name:?} names no element"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let counts: Vec<usize> = lines
        .iter()
        .find_map(|l| l.trim().strip_prefix("ions per type ="))
        .ok_or("OUTCAR: no 'ions per type' line")?
        .split_whitespace()
        .map(|t| t.parse::<usize>().ok().filter(|&n| n <= lines.len()))
        .collect::<Option<_>>()
        .ok_or("OUTCAR: bad 'ions per type' line")?;
    if kinds.len() < counts.len() {
        return Err("OUTCAR: fewer VRHFIN lines than ion types".into());
    }
    let mut out = Vec::new();
    for (e, n) in kinds.into_iter().zip(counts) {
        out.extend(std::iter::repeat_n(e, n));
        if out.len() > lines.len() {
            return Err("OUTCAR: more ions than the file can hold".into());
        }
    }
    Ok(out)
}

fn outcar(text: &str) -> Frames {
    let lines: Vec<&str> = text.lines().collect();
    let elements = outcar_elements(&lines)?;
    let mut cell = None;
    let mut out: Vec<HubStructure> = Vec::new();
    // Machine-learned force-field steps, kept only for a run that has no
    // ab initio step.
    let mut predicted: Vec<HubStructure> = Vec::new();
    // Whether the last geometry still waits for its energy, and its kind.
    let mut open = None;
    for (i, l) in lines.iter().enumerate() {
        let t = l.trim_start();
        if t.starts_with("direct lattice vectors") {
            // Six columns: the lattice, then the reciprocal lattice.
            cell = cell_at(&lines, i + 1);
        } else if t.starts_with("POSITION") && t.contains("TOTAL-FORCE") {
            // A run stopped inside the block gives no partial geometry.
            let Some(rows) = lines.get(i + 2..i + 2 + elements.len()) else {
                break;
            };
            let Some(positions) = rows.iter().map(|r| words(r)).collect::<Option<Vec<_>>>() else {
                break;
            };
            let ml = t.ends_with("(ML)");
            let list = if ml { &mut predicted } else { &mut out };
            list.push(frame(&elements, positions, cell));
            open = Some(ml);
        } else if let Some(ml) = open
            && t.starts_with("ML ") == ml
            && let Some((_, v)) = t.split_once("energy(sigma->0) =")
            && let Some(e) = v.split_whitespace().next().and_then(number)
        {
            let list = if ml { &mut predicted } else { &mut out };
            if let Some(s) = list.last_mut() {
                s.energy_hartree = Some(e / EV_PER_HARTREE);
            }
            open = None;
        }
    }
    Ok(if out.is_empty() { predicted } else { out })
}

// ---------------------------------------------------------------- vasprun

type Node<'a, 'b> = roxmltree::Node<'a, 'b>;

fn child<'a, 'b>(n: Node<'a, 'b>, tag: &str, name: Option<&str>) -> Option<Node<'a, 'b>> {
    n.children()
        .find(|c| c.has_tag_name(tag) && name.is_none_or(|v| c.attribute("name") == Some(v)))
}

fn varray(n: Node, name: &str) -> Option<Vec<[f64; 3]>> {
    child(n, "varray", Some(name))?
        .children()
        .filter(|c| c.has_tag_name("v"))
        .map(|v| words(v.text()?))
        .collect()
}

fn energies(n: Node) -> Option<(f64, f64)> {
    let e = child(n, "energy", None)?;
    let get = |name: &str| number(child(e, "i", Some(name))?.text()?.trim());
    Some((get("e_fr_energy")?, get("e_0_energy")?))
}

fn vasprun_elements(root: Node) -> Option<Vec<Element>> {
    let info = child(root, "atominfo", None)?;
    let set = child(child(info, "array", Some("atoms"))?, "set", None)?;
    set.children()
        .filter(|c| c.has_tag_name("rc"))
        .map(|rc| species(child(rc, "c", None)?.text()?.trim()))
        .collect()
}

fn vasprun(text: &str) -> Frames {
    let doc = roxmltree::Document::parse(text).map_err(|e| format!("vasprun.xml: {e}"))?;
    let root = doc.root_element();
    let elements = vasprun_elements(root).ok_or("vasprun.xml: no atom list in <atominfo>")?;
    let mut out = Vec::new();
    for step in root.children().filter(|c| c.has_tag_name("calculation")) {
        let Some(structure) = child(step, "structure", None) else {
            continue;
        };
        let cell: Cell = child(structure, "crystal", None)
            .and_then(|c| varray(c, "basis"))
            .and_then(|v| v.try_into().ok())
            .ok_or("vasprun.xml: no lattice basis")?;
        let positions = varray(structure, "positions")
            .filter(|p| p.len() == elements.len())
            .ok_or("vasprun.xml: positions do not match the atom list")?;
        let positions = positions
            .into_iter()
            .map(|f| fractional(f, &cell))
            .collect();
        let mut s = frame(&elements, positions, Some(cell));
        // The step's own e_0_energy is unreliable in some VASP versions:
        // take the free energy and the last SCF step's smearing correction.
        let last = step
            .children()
            .filter(|c| c.has_tag_name("scstep"))
            .filter_map(energies)
            .next_back();
        s.energy_hartree = energies(step).map(|(free, zero)| {
            let correction = last.map_or(zero - free, |(f, z)| z - f);
            (free + correction) / EV_PER_HARTREE
        });
        out.push(s);
    }
    Ok(out)
}

// ---------------------------------------------------------------- FHI-aims

#[derive(Default, Clone)]
struct Geometry {
    cell: Vec<[f64; 3]>,
    elements: Vec<Element>,
    positions: Vec<[f64; 3]>,
}

impl Geometry {
    fn structure(&self) -> HubStructure {
        let cell = self.cell.as_slice().try_into().ok();
        frame(&self.elements, self.positions.clone(), cell)
    }
}

/// The `lattice_vector` and `atom` rows of a geometry.in-style block.
fn aims_block(lines: &[&str]) -> Geometry {
    let mut g = Geometry::default();
    for l in lines {
        let f: Vec<&str> = l.split_whitespace().collect();
        match f.as_slice() {
            ["lattice_vector", rest @ ..] => g.cell.extend(triple(rest.iter().copied())),
            ["atom", x, y, z, name] => {
                if let (Some(p), Some(e)) =
                    (triple([*x, *y, *z].into_iter()), element_from_label(name))
                {
                    g.positions.push(p);
                    g.elements.push(e);
                }
            }
            ["velocity", ..] | ["x", "[A]", ..] => {}
            _ if g.elements.is_empty() => {}
            _ => break,
        }
    }
    g
}

/// The `Input geometry:` table.
fn aims_input(lines: &[&str]) -> Geometry {
    let mut g = Geometry::default();
    let mut unit_cell = false;
    for l in lines {
        let t = l.trim().trim_start_matches('|').trim();
        let f: Vec<&str> = t.split_whitespace().collect();
        if t.starts_with("Unit cell") {
            unit_cell = true;
        } else if t.starts_with("Atomic structure") {
            unit_cell = false;
        } else if unit_cell && f.len() == 3 {
            g.cell.extend(words(t));
        } else if let [_, "Species", name, x, y, z] = f.as_slice() {
            if let (Some(p), Some(e)) = (triple([*x, *y, *z].into_iter()), element_from_label(name))
            {
                g.positions.push(p);
                g.elements.push(e);
            }
        } else if !g.elements.is_empty() {
            break;
        }
    }
    g
}

fn aims(text: &str) -> Frames {
    let lines: Vec<&str> = text.lines().collect();
    let mut geometry = Geometry::default();
    let mut out: Vec<HubStructure> = Vec::new();
    for (i, l) in lines.iter().enumerate() {
        let t = l.trim();
        if t.starts_with("Input geometry:") {
            geometry = aims_input(&lines[i + 1..]);
        } else if t.starts_with("Updated atomic structure:") {
            let mut next = aims_block(&lines[i + 1..]);
            if next.cell.is_empty() {
                next.cell = geometry.cell.clone();
            }
            geometry = next;
        } else if t.starts_with("Atomic structure (and velocities) as used in the preceding") {
            // Molecular dynamics prints a step's geometry after its energy.
            let used = aims_block(&lines[i + 1..]);
            if let Some(last) = out.last_mut()
                && used.elements.len() == last.atom_count()
            {
                last.positions = Some(used.positions);
            }
        } else if let Some(v) = t.strip_prefix("| Total energy corrected")
            && let Some(e) = v
                .trim_start_matches([' ', ':'])
                .split_whitespace()
                .next()
                .and_then(number)
        {
            if geometry.elements.is_empty() {
                return Err("aimsout: an energy before any geometry".into());
            }
            let mut s = geometry.structure();
            s.energy_hartree = Some(e / EV_PER_HARTREE);
            out.push(s);
        }
    }
    // A run without a finished SCF still has its input geometry.
    if out.is_empty() && !geometry.elements.is_empty() {
        out.push(geometry.structure());
    }
    Ok(out)
}

// ---------------------------------------------------------------- CP2K

/// Rows `atom kind element Z x y z Zeff mass` of a coordinate table.
fn cp2k_table(lines: &[&str]) -> Result<(Vec<Element>, Vec<[f64; 3]>), String> {
    let mut elements = Vec::new();
    let mut positions = Vec::new();
    for l in lines {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.len() >= 7 && f[0].parse::<usize>().is_ok() {
            let z = f[3]
                .parse::<u8>()
                .ok()
                .and_then(Element::from_atomic_number);
            elements.push(z.ok_or_else(|| format!("cp2kout: no element in {l:?}"))?);
            positions.push(
                triple(f[4..7].iter().copied())
                    .ok_or_else(|| format!("cp2kout: bad coordinates {l:?}"))?,
            );
        } else if !elements.is_empty() {
            break;
        }
    }
    Ok((elements, positions))
}

fn cp2k(text: &str) -> Frames {
    let lines: Vec<&str> = text.lines().collect();
    let mut cell: [Option<[f64; 3]>; 3] = [None; 3];
    let mut out: Vec<HubStructure> = Vec::new();
    for (i, l) in lines.iter().enumerate() {
        let t = l.trim_start();
        if let Some(rest) = t.strip_prefix("CELL| Vector ") {
            let axis = ["a ", "b ", "c "].iter().position(|a| rest.starts_with(a));
            if let (Some(k), Some((_, v))) = (axis, rest.split_once("]:")) {
                cell[k] = words(v);
            }
        } else if t.contains("ATOMIC COORDINATES IN") && t.contains("MODULE QUICKSTEP") {
            if !t.to_ascii_lowercase().ends_with("angstrom") {
                return Err("cp2kout: coordinates are not in angstrom".into());
            }
            let (elements, positions) = cp2k_table(&lines[i + 1..])?;
            let cell = match cell {
                [Some(a), Some(b), Some(c)] => Some([a, b, c]),
                _ => None,
            };
            out.push(frame(&elements, positions, cell));
        } else if t.starts_with("ENERGY| Total FORCE_EVAL")
            && let Some(e) = t.split_whitespace().last().and_then(number)
            && let Some(s) = out.last_mut()
        {
            s.energy_hartree = Some(e);
        }
    }
    out.retain(|s| s.atom_count() > 0);
    Ok(out)
}
