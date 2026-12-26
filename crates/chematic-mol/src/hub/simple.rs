//! Small formats: ChemDraw connection tables (`ct`), GROMOS96 coordinates
//! (`gr96`, `g96`) and SVG depictions (`svg`).

use std::fmt::Write as _;

use chematic_core::{Atom, BondOrder, Element, MoleculeBuilder};

use super::graph::{graph, positions, positions_or_layout};
use super::read::element_from_label;
use super::write_more::{first_line, residue_labels};
use super::{HubOptions, HubResidueAtom, HubStructure};

type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "ct" => write_ct,
        "gr96" => write_gr96,
        _ => return None,
    })
}

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "ct" => read_ct(text).map(|s| vec![s]),
        "gr96" => read_gr96(text),
        _ => return super::legacy_out::read(id, text),
    })
}

// ---------------------------------------------------------------- CT

fn number<T: std::str::FromStr>(field: Option<&str>, what: &str) -> Result<T, String> {
    field
        .and_then(|f| f.parse().ok())
        .ok_or_else(|| format!("ChemDraw CT: bad {what}"))
}

/// The first `n` integer fields of `line`: three-character columns, as
/// Open Babel writes them (so `99100  1` is atoms 99 and 100), when they
/// all parse and none passes `max`; else whitespace-separated fields.
fn fields(line: &str, n: usize, max: usize) -> Vec<String> {
    let fixed: Option<Vec<String>> = (0..n)
        .map(|k| {
            let f = line.get(3 * k..3 * k + 3)?.trim();
            f.parse::<usize>().ok().filter(|&v| v <= max)?;
            Some(f.to_string())
        })
        .collect();
    fixed.unwrap_or_else(|| {
        line.split_whitespace()
            .take(n)
            .map(str::to_string)
            .collect()
    })
}

/// Title, `atoms bonds`, one `x y z symbol` line per atom, one
/// `a b order` line per bond (a fourth column, the drawn order, is
/// ignored). A flat table is a drawing: E/Z comes from its geometry.
fn read_ct(text: &str) -> Result<HubStructure, String> {
    let mut lines = text.lines();
    let title = lines.next().ok_or("ChemDraw CT: empty")?.trim();
    let counts = fields(
        lines.next().ok_or("ChemDraw CT: no count line")?,
        2,
        usize::MAX,
    );
    let atoms: usize = number(counts.first().map(String::as_str), "atom count")?;
    let bonds: usize = number(counts.get(1).map(String::as_str), "bond count")?;
    let mut b = MoleculeBuilder::new();
    // The declared count may exceed the file: size by the text at most.
    let mut pos = Vec::with_capacity(atoms.min(text.len()));
    for k in 0..atoms {
        let line = lines.next().ok_or("ChemDraw CT: too few atom lines")?;
        let f: Vec<&str> = line.split_whitespace().collect();
        let xyz = (0..3)
            .map(|i| number::<f64>(f.get(i).copied(), "coordinate"))
            .collect::<Result<Vec<_>, _>>()?;
        let symbol = f
            .get(3)
            .ok_or_else(|| format!("ChemDraw CT: atom {} has no symbol", k + 1))?;
        let e = element_from_label(symbol)
            .ok_or_else(|| format!("ChemDraw CT: unknown element {symbol:?}"))?;
        b.add_atom(Atom::new(e));
        pos.push([xyz[0], xyz[1], xyz[2]]);
    }
    for _ in 0..bonds {
        let line = lines.next().ok_or("ChemDraw CT: too few bond lines")?;
        let f = fields(line, 3, atoms);
        let mut f = f.iter().map(String::as_str);
        let a: usize = number(f.next(), "bond atom")?;
        let c: usize = number(f.next(), "bond atom")?;
        let order = match number::<u8>(f.next(), "bond order")? {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            o => return Err(format!("ChemDraw CT: bond order {o}")),
        };
        if a == 0 || c == 0 || a > atoms || c > atoms || a == c {
            return Err(format!("ChemDraw CT: bond {a}-{c} out of range"));
        }
        b.add_bond(
            chematic_core::AtomIdx(a as u32 - 1),
            chematic_core::AtomIdx(c as u32 - 1),
            order,
        )
        .map_err(|e| format!("ChemDraw CT: {e}"))?;
    }
    let mut m = b.build();
    ct_charges(&mut m);
    anion_charges(&mut m, false);
    let flat = pos.iter().all(|p| p[2] == 0.0);
    if flat {
        let xy: Vec<(f64, f64)> = pos.iter().map(|p| (p[0], p[1])).collect();
        chematic_perception::apply_ez_directions_from_2d_ex(&mut m, &xy, &Default::default());
    } else {
        m = super::read_more::stereo_from_3d(m, &pos);
    }
    let mut s = HubStructure::from_molecule(m, Some(pos), title);
    s.two_dimensional = flat;
    Ok(s)
}

fn valence(m: &chematic_core::Molecule, a: chematic_core::AtomIdx) -> usize {
    m.neighbors(a)
        .map(|(_, bi)| match m.bond(bi).order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        })
        .sum()
}

/// The table has no charges. An onium's extra bond implies one (a
/// three-coordinate sulfur with a terminal oxygen is a sulfoxide), and a
/// terminal oxygen or nitrogen on it is the matching anion: nitro groups,
/// N-oxides, azides.
pub(super) fn ct_charges(m: &mut chematic_core::Molecule) {
    for i in 0..m.atom_count() {
        let a = chematic_core::AtomIdx(i as u32);
        let v = valence(m, a);
        let terminal = |m: &chematic_core::Molecule, n: chematic_core::AtomIdx| {
            m.degree(n) == 1 && matches!(m.atom(n).element, Element::O | Element::N)
        };
        let cation = match m.atom(a).element {
            Element::N => v == 4,
            Element::O => v == 3,
            Element::S => v == 3 && m.degree(a) == 3,
            _ => false,
        };
        if !cation {
            continue;
        }
        let anion = m.neighbors(a).map(|(n, _)| n).find(|&n| {
            terminal(m, n)
                && valence(m, n) + 1
                    == if m.atom(n).element == Element::O {
                        2
                    } else {
                        3
                    }
        });
        if m.atom(a).element == Element::S && anion.is_none() {
            continue;
        }
        m.set_charge(a, 1);
        if let Some(n) = anion {
            m.set_charge(n, -1);
        }
    }
}

/// Charges a table without them implies beyond [`ct_charges`]: lone alkali
/// and halide ions, the carbon of an isocyanide, and, where every hydrogen is
/// an atom of the file, a one-bonded oxygen without one (a carboxylate).
pub(super) fn anion_charges(m: &mut chematic_core::Molecule, all_hydrogens: bool) {
    for i in 0..m.atom_count() {
        let a = chematic_core::AtomIdx(i as u32);
        if m.atom(a).charge != 0 {
            continue;
        }
        let (e, v, d) = (m.atom(a).element, valence(m, a), m.degree(a));
        let charge = match (e, d) {
            (Element::F | Element::CL | Element::BR | Element::I, 0) if all_hydrogens => -1,
            (Element::LI | Element::NA | Element::K, 0) => 1,
            (Element::C, 1) if v == 3 && m.neighbors(a).any(|(n, _)| m.atom(n).charge == 1) => -1,
            (Element::O, 1) if v == 1 && all_hydrogens => -1,
            (Element::N, 2) if v == 2 && all_hydrogens => -1,
            (Element::S, 3) if v == 3 && all_hydrogens => 1,
            _ => continue,
        };
        m.set_charge(a, charge);
    }
}

/// A flat connection table: a drawing's coordinates, Kekulé bonds.
fn write_ct(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let (p, _) = positions_or_layout(s, &m)?;
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let mut out = format!(
        "{}\n{:3}{:3}\n",
        first_line(&s.title),
        m.atom_count(),
        m.bond_count()
    );
    for ((_, a), q) in m.atoms().zip(&p) {
        let _ = writeln!(
            out,
            "{:10.4}{:10.4}{:10.4} {}",
            q[0],
            q[1],
            0.0,
            a.element.symbol()
        );
    }
    for (_, bond) in m.bonds() {
        let order = match bond.order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        };
        let _ = writeln!(
            out,
            "{:3}{:3}{:3}{:3}",
            bond.atom1.0 + 1,
            bond.atom2.0 + 1,
            order,
            order
        );
    }
    Ok(out)
}

// ---------------------------------------------------------------- GROMOS96

/// Element of a GROMOS atom name (`C`, `OW`, `HW1`, `CL`).
fn element_of_name(name: &str) -> Option<Element> {
    let letters: String = name.chars().take_while(char::is_ascii_alphabetic).collect();
    element_from_label(&letters)
}

/// GROMOS96 / GROMACS `.g96`: a `TITLE` block and one structure per
/// `POSITION` block (nm), with the `BOX` that follows it.
fn read_gr96(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut title = String::new();
    let mut out: Vec<HubStructure> = Vec::new();
    let mut lines = text.lines();
    while let Some(line) = lines.next() {
        let block = line.trim();
        let body: Vec<&str> = lines
            .by_ref()
            .take_while(|l| l.trim() != "END")
            .filter(|l| !l.starts_with('#'))
            .collect();
        match block {
            "TITLE" => title = body.join("\n").trim().to_string(),
            "POSITION" => out.push(gr96_positions(&body, &title)?),
            "BOX" => {
                let v: Vec<f64> = body
                    .iter()
                    .flat_map(|l| l.split_whitespace())
                    .map(|x| x.parse::<f64>().map(|x| x * 10.0))
                    .collect::<Result<_, _>>()
                    .map_err(|_| "GROMOS96: bad BOX".to_string())?;
                if let (Some(s), [a, b, c, ..]) = (out.last_mut(), v.as_slice()) {
                    s.cell = Some([[*a, 0.0, 0.0], [0.0, *b, 0.0], [0.0, 0.0, *c]]);
                }
            }
            _ => {}
        }
    }
    if out.is_empty() {
        return Err("GROMOS96: no POSITION block".into());
    }
    Ok(out)
}

fn gr96_positions(body: &[&str], title: &str) -> Result<HubStructure, String> {
    let mut elements = Vec::new();
    let mut pos = Vec::new();
    let mut residues = Vec::new();
    for line in body {
        let f: Vec<&str> = line.split_whitespace().collect();
        let [resnr, resname, name, _, x, y, z, ..] = f.as_slice() else {
            return Err(format!("GROMOS96: bad POSITION line {line:?}"));
        };
        let e = element_of_name(name)
            .ok_or_else(|| format!("GROMOS96: atom name {name:?} names no element"))?;
        let q = [x, y, z].map(|v| {
            v.parse::<f64>()
                .map(|v| v * 10.0)
                .map_err(|_| format!("GROMOS96: bad coordinate in {line:?}"))
        });
        let [x, y, z] = q;
        pos.push([x?, y?, z?]);
        elements.push(e);
        residues.push(HubResidueAtom {
            atom_name: super::read_more::pdb_atom_name(name, e),
            residue_name: (*resname).to_string(),
            residue_number: resnr.parse().unwrap_or(1),
            chain: String::new(),
            hetero: false,
        });
    }
    let mut s = HubStructure::from_atoms(&elements, pos, title);
    s.residues = Some(residues);
    Ok(s)
}

/// GROMOS96 in nm, as GROMOS and GROMACS read it.
fn write_gr96(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let labels = residue_labels(s)?;
    let title = first_line(&s.title);
    let mut out = format!(
        "TITLE\n{}\nEND\nPOSITION\n",
        if title.is_empty() { "chematic" } else { &title }
    );
    for (i, (q, r)) in p.iter().zip(&labels).enumerate() {
        let _ = writeln!(
            out,
            "{:5} {:<5} {:<5}{:7}{:15.9}{:15.9}{:15.9}",
            r.residue_number,
            r.residue_name.trim(),
            r.atom_name.trim(),
            i + 1,
            q[0] / 10.0,
            q[1] / 10.0,
            q[2] / 10.0
        );
    }
    out.push_str("END\n");
    if let Some(c) = s.cell {
        let _ = writeln!(
            out,
            "BOX\n{:15.9}{:15.9}{:15.9}\nEND",
            c[0][0] / 10.0,
            c[1][1] / 10.0,
            c[2][2] / 10.0
        );
    }
    Ok(out)
}

// ---------------------------------------------------------------- SVG

/// What to draw for one structure: its graph without explicit hydrogens,
/// with wedges and E/Z drawn on the file's own 2D coordinates when it has
/// them, else on a fresh layout.
pub(super) fn drawing(
    s: &HubStructure,
    o: &HubOptions,
) -> Result<(chematic_core::Molecule, chematic_depict::Layout), String> {
    let full = graph(s, o)?;
    let m = chematic_chem::remove_hydrogens(&full);
    let given = s.positions.as_ref().filter(|p| {
        s.two_dimensional && m.atom_count() == full.atom_count() && p.len() == m.atom_count()
    });
    let k = chematic_depict::BOND_LEN / 1.5;
    Ok(match given {
        Some(p) => {
            let layout = chematic_depict::Layout {
                coords: p
                    .iter()
                    .map(|q| chematic_depict::Point::new(q[0] * k, -q[1] * k))
                    .collect(),
            };
            crate::stereo_depiction::with_stereo_depiction_on(&m, &layout, |d, l| {
                (
                    d.clone(),
                    chematic_depict::Layout {
                        coords: l.coords.clone(),
                    },
                )
            })
        }
        None => {
            let (copy, layout) = crate::stereo_depiction::depiction_with_stereo(&m);
            (copy.unwrap_or(m), layout)
        }
    })
}

/// One SVG: a single structure on its own, several in a grid, and the
/// components of one reaction as a reaction scheme.
pub(super) fn write_svg(all: &[HubStructure], o: &HubOptions) -> Result<String, String> {
    if let Ok(rs) = super::reaction::reactions(all)
        && rs.len() == 1
    {
        let side = |part: &[&HubStructure]| -> Result<Vec<_>, String> {
            part.iter()
                .map(|s| super::write::smiles_graph(s, o))
                .collect()
        };
        let r = chematic_rxn::Reaction {
            reactants: side(&rs[0].parts[0])?,
            agents: side(&rs[0].parts[1])?,
            products: side(&rs[0].parts[2])?,
        };
        return Ok(chematic_depict::depict_reaction_svg(&r));
    }
    let drawn = all
        .iter()
        .map(|s| drawing(s, o))
        .collect::<Result<Vec<_>, _>>()?;
    if let [(m, layout)] = drawn.as_slice() {
        return Ok(chematic_depict::render_svg(m, layout));
    }
    let mols: Vec<&chematic_core::Molecule> = drawn.iter().map(|(m, _)| m).collect();
    let layouts: Vec<chematic_depict::Layout> = drawn
        .iter()
        .map(|(_, l)| chematic_depict::Layout {
            coords: l.coords.clone(),
        })
        .collect();
    let cols = (all.len() as f64).sqrt().ceil().max(1.0) as usize;
    Ok(chematic_depict::depict_svg_grid_with_layouts(
        &mols, &layouts, cols,
    ))
}
