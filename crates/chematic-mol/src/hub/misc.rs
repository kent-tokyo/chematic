//! Hub readers and writers for MacroModel, ChemDoodle JSON, Free Form
//! Fractional, LPMD and POS.

use chematic_core::{BondOrder, Element};

use super::graph::{elements, graph, positions, positions_or_layout};
use super::read::{element_from_label, select};
use super::read_more::{cell_parameters, cell_vectors, with_graph};
use super::write_more::{first_line, neighbor_lists};
use super::{HubOptions, HubStructure};

type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

/// ChemDoodle drawing units per ångström, as Open Babel scales them.
const CDJSON_SCALE: f64 = 20.0;

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "mmd" => macromodel(text),
        // Open Babel 3.1 writes `"l": <atomic number>` and an LPMD header
        // without the SYM column it writes first.
        "cdjson" => cdjson(text).or_else(|e| cdjson(&numeric_labels(text)).map_err(|_| e)),
        "fract" => fract(text),
        "lpmd" => lpmd(text, o).or_else(|e| lpmd(&lpmd_symbol_column(text), o).map_err(|_| e)),
        "pos" => pos(text),
        _ => return super::legacy::read(id, text, o),
    })
}

/// `None` when `id` is not one of these formats.
pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "mmd" => write_macromodel,
        "cdjson" => write_cdjson,
        "fract" => write_fract,
        "lpmd" => write_lpmd,
        _ => return super::decks::writer(id),
    })
}

/// Element of a MacroModel atom type (MacroModel's numbering).
pub(super) fn macromodel_element(t: i32) -> Option<Element> {
    Some(match t {
        1..=14 => Element::C,
        15..=23 => Element::O,
        24..=40 => Element::N,
        41..=48 => Element::H,
        49..=52 => Element::S,
        53 => Element::P,
        54 | 55 => Element::B,
        56 => Element::F,
        57 => Element::CL,
        58 => Element::BR,
        59 => Element::I,
        60 => Element::SI,
        _ => return None,
    })
}

fn macromodel(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_macromodel(text)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            macromodel_element(a.atom_type)
                .ok_or_else(|| format!("MacroModel type {} names no element", a.atom_type))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut bonds = Vec::new();
    for (i, a) in r.atoms.iter().enumerate() {
        for c in a.connections.iter().filter(|c| c.atom as usize > i + 1) {
            let order = match c.order {
                2 => BondOrder::Double,
                3 => BondOrder::Triple,
                _ => BondOrder::Single,
            };
            bonds.push((i, c.atom as usize - 1, order));
        }
    }
    let pos = r.atoms.iter().map(|a| a.position).collect();
    // Open Babel and MacroModel append `E = <energy> KJ/mol` to the title.
    let title = r
        .header_rest
        .split("  E =")
        .next()
        .unwrap_or_default()
        .trim();
    let mut s = with_graph(&elements, pos, title, Some(bonds))?;
    s.partial_charges = Some(r.atoms.iter().map(|a| a.partial_charge).collect());
    Ok(vec![s])
}

/// MacroModel type from the element, bond orders and neighbours.
fn macromodel_type(
    e: Element,
    charge: i8,
    n: &[(usize, BondOrder)],
    all: &[Element],
) -> Option<i32> {
    let count = |o: BondOrder| n.iter().filter(|&&(_, b)| b == o).count();
    let (double, triple) = (count(BondOrder::Double), count(BondOrder::Triple));
    let pi = double > 0 || triple > 0 || count(BondOrder::Aromatic) > 0;
    Some(match e.atomic_number() {
        6 if triple > 0 || double > 1 => 1,
        6 if pi => 2,
        6 => 3,
        8 if double > 0 => 15,
        8 if charge < 0 => 18,
        8 => 16,
        7 if triple > 0 => 24,
        7 if charge > 0 && !pi => 32,
        7 if pi => 25,
        7 => 26,
        1 => match n.first().map(|&(j, _)| all[j].atomic_number()) {
            Some(6) => 41,
            Some(8 | 16) => 42,
            Some(7) => 43,
            _ => 48,
        },
        16 => 49,
        15 => 53,
        5 if n.len() < 4 => 54,
        5 => 55,
        9 => 56,
        17 => 57,
        35 => 58,
        53 => 59,
        14 => 60,
        _ => return None,
    })
}

fn write_macromodel(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let e = elements(s)?;
    let mut m = graph(s, o)?.into_owned();
    // MacroModel has bond orders 1-3 only.
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let n = neighbor_lists(&m, e.len());
    let charges = s.partial_charges.as_ref();
    let atoms = e
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            let charge = m.atom(chematic_core::AtomIdx(i as u32)).charge;
            let atom_type = macromodel_type(x, charge, &n[i], &e)
                .ok_or_else(|| format!("no MacroModel atom type for {}", x.symbol()))?;
            if n[i].len() > 6 {
                return Err(format!("atom {} has more than 6 bonds", i + 1));
            }
            let mut connections = [crate::MacroModelConnection { atom: 0, order: 0 }; 6];
            for (slot, &(j, order)) in connections.iter_mut().zip(&n[i]) {
                *slot = crate::MacroModelConnection {
                    atom: j as u32 + 1,
                    order: match order {
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                        _ => 1,
                    },
                };
            }
            Ok(crate::MacroModelAtom {
                atom_type,
                connections,
                position: p[i],
                extra: [0, 0],
                partial_charge: charges.and_then(|c| c.get(i).copied()).unwrap_or(0.0),
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let title = first_line(&s.title);
    crate::write_macromodel(&crate::MacroModelRecord {
        header_rest: if title.is_empty() {
            String::new()
        } else {
            format!(" {title}")
        },
        atoms,
    })
}

/// Open Babel's ChemDoodle JSON in the documented form: `"l": 8` atom
/// labels as `"l": "O"`, and its wedge flags (`"s"` on bonds) dropped, as
/// 3D coordinates carry the stereo.
fn numeric_labels(text: &str) -> String {
    let Ok(mut v) = serde_json::from_str::<serde_json::Value>(text) else {
        return text.to_string();
    };
    // `get_mut`: indexing a value that is not an object panics.
    let molecules = v.get_mut("m").and_then(|m| m.as_array_mut());
    for m in molecules.into_iter().flatten() {
        let atoms = m.get_mut("a").and_then(|a| a.as_array_mut());
        for a in atoms.into_iter().flatten() {
            let z = a["l"].as_u64().and_then(|z| u8::try_from(z).ok());
            if let Some(e) = z.and_then(Element::from_atomic_number) {
                a["l"] = e.symbol().into();
            }
        }
        let bonds = m.get_mut("b").and_then(|b| b.as_array_mut());
        for b in bonds.into_iter().flatten() {
            if let Some(b) = b.as_object_mut() {
                b.remove("s");
            }
        }
    }
    v.to_string()
}

/// An LPMD `HDR` line without `SYM` given one, for files whose rows start
/// with the element symbol.
fn lpmd_symbol_column(text: &str) -> String {
    text.lines()
        .map(|l| match l.strip_prefix("HDR ") {
            Some(cols) if !cols.split_whitespace().any(|c| c == "SYM") => {
                format!("HDR SYM {}", cols.trim())
            }
            _ => l.trim_end().to_string(),
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n"
}

fn cdjson(text: &str) -> Result<Vec<HubStructure>, String> {
    let d = crate::parse_cdjson(text).map_err(|e| e.to_string())?;
    Ok(d.molecules()
        .iter()
        .map(|m| {
            let pos: Vec<[f64; 3]> = m
                .coordinates
                .iter()
                .map(|q| q.map(|x| x / CDJSON_SCALE))
                .collect();
            let flat = pos.iter().all(|q| q[2] == 0.0);
            // Stereo from 3D coordinates; a drawing states E/Z by them.
            let mut molecule = super::read_more::stereo_from_3d(m.molecule.clone(), &pos);
            if flat {
                ez_from_drawing(&mut molecule, &pos);
            }
            let mut s =
                HubStructure::from_molecule(molecule, Some(pos), m.id.clone().unwrap_or_default());
            s.two_dimensional = flat;
            s
        })
        .collect())
}

/// E/Z of a drawing that carries no stereo marks.
pub(super) fn ez_from_drawing(m: &mut chematic_core::Molecule, pos: &[[f64; 3]]) {
    let xy: Vec<(f64, f64)> = pos.iter().map(|p| (p[0], p[1])).collect();
    chematic_perception::apply_ez_directions_from_2d_ex(m, &xy, &Default::default());
}

fn write_cdjson(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    let (p, _) = positions_or_layout(s, &m)?;
    // The graph writer has no wedges: 3D coordinates carry tetrahedral
    // stereo, a drawing loses it.
    for i in 0..m.atom_count() {
        let idx = chematic_core::AtomIdx(i as u32);
        if m.atom(idx).chirality != chematic_core::Chirality::None {
            m.set_chirality(idx, chematic_core::Chirality::None);
        }
    }
    m.set_stereo_groups(Vec::new());
    let bonds: Vec<_> = m.bonds().map(|(b, _)| b).collect();
    for b in bonds {
        m.clear_bond_direction(b);
    }
    // CDJSON has bond orders 1-3 only.
    if chematic_perception::kekulize_inplace(&mut m).is_ok() {
        for i in 0..m.atom_count() {
            m.set_atom_aromatic(chematic_core::AtomIdx(i as u32), false);
        }
    }
    let marked: Vec<_> = m
        .bonds()
        .filter(|(_, b)| matches!(b.order, BondOrder::Up | BondOrder::Down))
        .map(|(i, _)| i)
        .collect();
    for b in marked {
        m.set_bond_order(b, BondOrder::Single);
    }
    let scaled: Vec<[f64; 3]> = p.iter().map(|q| q.map(|x| x * CDJSON_SCALE)).collect();
    crate::write_cdjson_graph(&m, &scaled).map_err(|e| e.to_string())
}

/// Cartesian coordinates of fractional ones in a cell given as row vectors.
fn to_cartesian(f: [f64; 3], cell: &[[f64; 3]; 3]) -> [f64; 3] {
    [0, 1, 2].map(|k| (0..3).map(|i| f[i] * cell[i][k]).sum())
}

/// Fractional coordinates of Cartesian ones; `None` for a degenerate cell.
fn to_fractional(p: &[[f64; 3]], cell: &[[f64; 3]; 3]) -> Option<Vec<[f64; 3]>> {
    let [a, b, c] = *cell;
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let dot = |u: [f64; 3], v: [f64; 3]| (0..3).map(|k| u[k] * v[k]).sum::<f64>();
    let volume = dot(a, cross(b, c));
    if volume.abs() < 1e-9 {
        return None;
    }
    // Rows of the inverse transpose: reciprocal vectors.
    let r = [cross(b, c), cross(c, a), cross(a, b)].map(|v| v.map(|x| x / volume));
    Some(p.iter().map(|&q| r.map(|v| dot(q, v))).collect())
}

fn fract(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_fract(text).map_err(|e| e.to_string())?;
    let v = r.cell.each_ref().map(|x| x.value());
    let cell = cell_vectors([v[0], v[1], v[2]], [v[3], v[4], v[5]]);
    let mut elements = Vec::with_capacity(r.atoms.len());
    let mut pos = Vec::with_capacity(r.atoms.len());
    for a in &r.atoms {
        let letters: String = a
            .element
            .chars()
            .take_while(char::is_ascii_alphabetic)
            .collect();
        elements.push(
            element_from_label(&letters)
                .ok_or_else(|| format!("{:?} names no element", a.element))?,
        );
        pos.push(to_cartesian(
            a.fractional.each_ref().map(|x| x.value()),
            &cell,
        ));
    }
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.cell = Some(cell);
    Ok(vec![s])
}

fn number(x: f64) -> Result<crate::FractNumber, String> {
    crate::FractNumber::new(format!("{x:.6}")).map_err(|e| e.to_string())
}

fn write_fract(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let cell = s.cell.ok_or("Free Form Fractional needs a cell")?;
    let f = to_fractional(positions(s)?, &cell).ok_or("the cell has no volume")?;
    let (len, deg) = cell_parameters(&cell);
    let atoms = elements(s)?
        .into_iter()
        .zip(f)
        .map(|(e, q)| {
            Ok(crate::FractAtom {
                element: e.symbol().to_string(),
                fractional: [number(q[0])?, number(q[1])?, number(q[2])?],
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    let c = [len[0], len[1], len[2], deg[0], deg[1], deg[2]];
    crate::write_fract(&crate::FractRecord {
        title: first_line(&s.title),
        cell: [
            number(c[0])?,
            number(c[1])?,
            number(c[2])?,
            number(c[3])?,
            number(c[4])?,
            number(c[5])?,
        ],
        atoms,
    })
    .map_err(|e| e.to_string())
}

fn lpmd(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let d = crate::parse_lpmd(text).map_err(|e| e.to_string())?;
    let col = |name: &str| d.columns.iter().position(|c| c == name);
    // The parser requires SYM and the three coordinate columns.
    let missing = "LPMD file needs SYM, X, Y and Z columns";
    let sym = col("SYM").ok_or(missing)?;
    let (x, y, z) = (
        col("X").ok_or(missing)?,
        col("Y").ok_or(missing)?,
        col("Z").ok_or(missing)?,
    );
    let value = |t: &str| {
        t.parse::<f64>()
            .map_err(|_| format!("invalid number {t:?}"))
    };
    let mut out = Vec::with_capacity(d.frames.len());
    for f in &d.frames {
        let mut cell = [[0.0; 3]; 3];
        for (row, src) in cell.iter_mut().zip(&f.cell) {
            for (v, t) in row.iter_mut().zip(src) {
                *v = value(t)?;
            }
        }
        let mut elements = Vec::with_capacity(f.atoms.len());
        let mut pos = Vec::with_capacity(f.atoms.len());
        for a in &f.atoms {
            elements.push(
                element_from_label(&a[sym])
                    .ok_or_else(|| format!("{:?} names no element", a[sym]))?,
            );
            pos.push(to_cartesian(
                [value(&a[x])?, value(&a[y])?, value(&a[z])?],
                &cell,
            ));
        }
        let mut s = HubStructure::from_atoms(&elements, pos, "");
        s.cell = Some(cell);
        out.push(s);
    }
    Ok(select(out, o))
}

fn write_lpmd(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let cell = s.cell.ok_or("LPMD needs a cell")?;
    let f = to_fractional(positions(s)?, &cell).ok_or("the cell has no volume")?;
    let atoms = elements(s)?
        .into_iter()
        .zip(f)
        .map(|(e, q)| {
            let mut row = vec![e.symbol().to_string()];
            row.extend(q.map(|x| format!("{x:.6}")));
            row
        })
        .collect();
    crate::write_lpmd(&crate::LpmdDocument {
        columns: ["SYM", "X", "Y", "Z"].map(String::from).to_vec(),
        frames: vec![crate::LpmdFrame {
            cell: cell.map(|r| r.map(|x| format!("{x:.6}"))),
            atoms,
        }],
    })
    .map_err(|e| e.to_string())
}

fn pos(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_pos(text)?;
    let elements = r
        .atoms
        .iter()
        .map(|a| {
            Element::from_atomic_number(a.atomic_number)
                .ok_or_else(|| format!("atomic number {}", a.atomic_number))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let pos = r.atoms.iter().map(|a| a.cartesian).collect();
    let mut s = HubStructure::from_atoms(&elements, pos, r.title.trim());
    s.cell = r.primitive_vectors;
    Ok(vec![s])
}
