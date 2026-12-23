//! Hub readers for Amber PREP residue templates, Cerius2 MSI models and
//! ABINIT output files.

use std::collections::HashMap;

use chematic_core::{BondOrder, Element};

use super::read::{element_from_label, select};
use super::read_more::{explicit_graph, stereo_from_3d};
use super::{HubOptions, HubResidueAtom, HubStructure};

const BOHR: f64 = 0.529_177_210_903;

/// `None` when `id` is not one of these formats.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    Some(match id {
        "prep" => prep(text).map(|v| select(v, o)),
        "msi" => msi(text),
        "abinit" => abinit(text).map(|v| select(v, o)),
        _ => return super::dft::read(id, text, o),
    })
}

// ---------------------------------------------------------------- Amber PREP

/// Element of an Amber or GAFF atom type, else of the atom name. GAFF types
/// are lower case (`ca` is an aromatic carbon, not calcium).
fn amber_element(kind: &str, name: &str) -> Option<Element> {
    let letters = |s: &str| -> String { s.chars().take_while(char::is_ascii_alphabetic).collect() };
    let t = letters(kind);
    if t.starts_with(|c: char| c.is_ascii_lowercase()) {
        return match t.get(..2) {
            Some("cl") => Some(Element::CL),
            Some("br") => Some(Element::BR),
            _ => Element::from_symbol(&t[..1].to_ascii_uppercase()),
        };
    }
    element_from_label(&t).or_else(|| element_from_label(&letters(name)))
}

struct PrepAtom {
    name: String,
    element: Option<Element>,
    refs: [i64; 3],
    values: [f64; 3],
    charge: f64,
}

fn prep_atom(line: &str) -> Result<Option<PrepAtom>, String> {
    let f: Vec<&str> = line.split_whitespace().collect();
    if !(10..=12).contains(&f.len()) {
        return Ok(None);
    }
    let int = |t: &str| {
        t.parse::<i64>()
            .map_err(|_| format!("PREP: bad index {t:?}"))
    };
    let num = |t: &str| {
        t.parse::<f64>()
            .map_err(|_| format!("PREP: bad number {t:?}"))
    };
    int(f[0])?;
    let dummy = f[2].eq_ignore_ascii_case("DU");
    let element = if dummy {
        None
    } else {
        Some(
            amber_element(f[2], f[1])
                .ok_or_else(|| format!("PREP: atom type {:?} names no element", f[2]))?,
        )
    };
    Ok(Some(PrepAtom {
        name: f[1].to_string(),
        element,
        refs: [int(f[4])?, int(f[5])?, int(f[6])?],
        values: [num(f[7])?, num(f[8])?, num(f[9])?],
        charge: f.get(10).map_or(Ok(0.0), |t| num(t))?,
    }))
}

/// Cartesian positions of PREP rows; `refs` are 1-based (0 or less = none).
fn prep_positions(atoms: &[PrepAtom], cartesian: bool) -> Result<Vec<[f64; 3]>, String> {
    if cartesian {
        return Ok(atoms.iter().map(|a| a.values).collect());
    }
    let rows = atoms
        .iter()
        .enumerate()
        .map(|(i, a)| {
            let references = a.refs[..i.min(3)]
                .iter()
                .map(|&r| {
                    usize::try_from(r - 1)
                        .ok()
                        .filter(|&r| r < i)
                        .ok_or_else(|| format!("PREP: atom {} refers to atom {r}", i + 1))
                })
                .collect::<Result<Vec<_>, _>>()?;
            Ok(crate::ZMatrixRow {
                element: Element::C,
                references,
                values: a.values[..i.min(3)].to_vec(),
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    crate::zmatrix_to_cartesian(&rows).map_err(|e| format!("PREP: {e}"))
}

fn prep(text: &str) -> Result<Vec<HubStructure>, String> {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = Vec::new();
    let mut i = 2;
    while i + 5 <= lines.len() && lines[i].trim() != "STOP" {
        let head: Vec<&str> = lines[i + 2].split_whitespace().collect();
        let (Some(resname), Some(intx)) = (head.first(), head.get(1)) else {
            return Err("PREP: missing residue name line".into());
        };
        let cartesian = match intx.to_ascii_uppercase().as_str() {
            "INT" => false,
            "XYZ" => true,
            _ => return Err(format!("PREP: unknown coordinate kind {intx:?}")),
        };
        let mut atoms = Vec::new();
        let mut k = i + 5;
        while let Some(line) = lines.get(k).filter(|l| !l.trim().is_empty()) {
            atoms.push(prep_atom(line)?.ok_or_else(|| format!("PREP: bad atom line {line:?}"))?);
            k += 1;
        }
        while lines.get(k).is_some_and(|l| l.trim() != "DONE") {
            k += 1;
        }
        let positions = prep_positions(&atoms, cartesian)?;
        let keep: Vec<usize> = (0..atoms.len())
            .filter(|&a| atoms[a].element.is_some())
            .collect();
        if keep.is_empty() {
            return Err("PREP: residue has no atoms".into());
        }
        let elements: Vec<Element> = keep.iter().filter_map(|&a| atoms[a].element).collect();
        let mut s = HubStructure::from_atoms(
            &elements,
            keep.iter().map(|&a| positions[a]).collect(),
            lines[i].trim(),
        );
        let charges: Vec<f64> = keep.iter().map(|&a| atoms[a].charge).collect();
        // Residue charges sum to the net charge, which guides bond perception.
        let total: f64 = charges.iter().sum();
        if (total - total.round()).abs() < 0.01 {
            s.charge = Some(total.round() as i32);
        }
        s.partial_charges = Some(charges);
        s.residues = Some(
            keep.iter()
                .map(|&a| HubResidueAtom {
                    atom_name: atoms[a].name.clone(),
                    residue_name: resname.to_string(),
                    residue_number: 1,
                    chain: String::new(),
                    hetero: true,
                })
                .collect(),
        );
        out.push(s);
        i = k + 1;
    }
    if out.is_empty() {
        return Err("PREP: no residue".into());
    }
    Ok(out)
}

// ---------------------------------------------------------------- Cerius2 MSI

#[derive(Default)]
struct MsiAtom {
    number: u8,
    label: String,
    xyz: Option<[f64; 3]>,
    charge: Option<f64>,
    formal: i8,
}

fn msi_numbers(value: &str) -> Vec<f64> {
    value
        .trim_matches(|c| c == '(' || c == ')' || c == ' ')
        .split_whitespace()
        .filter_map(|t| t.parse().ok())
        .collect()
}

fn msi_order(t: f64) -> BondOrder {
    match t {
        x if (x - 2.0).abs() < 1e-6 => BondOrder::Double,
        x if (x - 3.0).abs() < 1e-6 || (x - 4.0).abs() < 1e-6 => BondOrder::Triple,
        x if (x - 1.5).abs() < 1e-6 || (x - 8.0).abs() < 1e-6 => BondOrder::Aromatic,
        _ => BondOrder::Single,
    }
}

#[derive(Default)]
struct MsiModel {
    atoms: Vec<(u32, MsiAtom)>,
    bonds: Vec<(u32, u32, f64)>,
    cell: Vec<[f64; 3]>,
}

fn msi_triple(value: &str, what: &str) -> Result<[f64; 3], String> {
    <[f64; 3]>::try_from(msi_numbers(value)).map_err(|_| format!("MSI: {what} needs three numbers"))
}

impl MsiModel {
    fn atom_attribute(&mut self, name: &str, value: &str) -> Result<(), String> {
        let a = &mut self
            .atoms
            .last_mut()
            .expect("an Atom record adds its atom")
            .1;
        match name {
            "ACL" => {
                let mut v = value.trim_matches('"').split_whitespace();
                a.number = v.next().and_then(|n| n.parse().ok()).unwrap_or(0);
                if a.label.is_empty() {
                    a.label = v.next().unwrap_or("").to_string();
                }
            }
            "XYZ" => a.xyz = Some(msi_triple(value, "XYZ")?),
            "Label" => a.label = value.trim_matches('"').to_string(),
            "Charge" => a.charge = value.parse().ok(),
            "FormalCharge" => a.formal = value.parse().unwrap_or(0),
            _ => {}
        }
        Ok(())
    }

    fn attribute(&mut self, kind: Option<&str>, name: &str, value: &str) -> Result<(), String> {
        match (kind, name) {
            (Some("Atom"), _) => self.atom_attribute(name, value)?,
            (Some("Bond"), "Atom1" | "Atom2" | "Type" | "Order") => {
                let b = self.bonds.last_mut().expect("a Bond record adds its bond");
                let v: f64 = value
                    .parse()
                    .map_err(|_| format!("MSI: bad bond {name} {value:?}"))?;
                match name {
                    "Atom1" => b.0 = v as u32,
                    "Atom2" => b.1 = v as u32,
                    _ => b.2 = v,
                }
            }
            (Some("Model"), "A3" | "B3" | "C3") => {
                self.cell.push(msi_triple(value, "cell vector")?)
            }
            _ => {}
        }
        Ok(())
    }

    fn scan(text: &str) -> Result<Self, String> {
        let mut model = Self::default();
        let mut stack: Vec<String> = Vec::new();
        for line in text.lines().skip(1) {
            let t = line.trim();
            if t == ")" {
                stack.pop();
            } else if let Some(rest) = t.strip_prefix("(A ") {
                let mut f = rest.splitn(3, ' ');
                let (_, name, value) = (f.next(), f.next().unwrap_or(""), f.next().unwrap_or(""));
                let value = value.strip_suffix(')').unwrap_or(value).trim();
                model.attribute(stack.last().map(String::as_str), name, value)?;
            } else if let Some(rest) = t.strip_prefix('(') {
                let mut f = rest.split_whitespace();
                let id: u32 = f
                    .next()
                    .and_then(|n| n.parse().ok())
                    .ok_or_else(|| format!("MSI: bad record {t:?}"))?;
                let kind = f.next().unwrap_or("").to_string();
                match kind.as_str() {
                    "Atom" => model.atoms.push((id, MsiAtom::default())),
                    "Bond" => model.bonds.push((0, 0, 1.0)),
                    _ => {}
                }
                if !t.ends_with(')') {
                    stack.push(kind);
                }
            }
        }
        Ok(model)
    }
}

fn msi_element(id: u32, a: &MsiAtom) -> Result<Element, String> {
    let letters: String = a
        .label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    Element::from_atomic_number(a.number)
        .filter(|_| a.number > 0)
        .or_else(|| element_from_label(&letters))
        .ok_or_else(|| format!("MSI: atom {id} has no element"))
}

fn msi(text: &str) -> Result<Vec<HubStructure>, String> {
    if !text
        .trim_start()
        .starts_with("# MSI CERIUS2 DataModel File")
    {
        return Err("MSI: missing '# MSI CERIUS2 DataModel File' header".into());
    }
    let MsiModel { atoms, bonds, cell } = MsiModel::scan(text)?;
    if atoms.is_empty() {
        return Err("MSI: no atoms".into());
    }
    let index: HashMap<u32, usize> = atoms
        .iter()
        .enumerate()
        .map(|(i, (id, _))| (*id, i))
        .collect();
    let elements = atoms
        .iter()
        .map(|(id, a)| msi_element(*id, a))
        .collect::<Result<Vec<_>, _>>()?;
    let positions = atoms
        .iter()
        .map(|(id, a)| a.xyz.ok_or_else(|| format!("MSI: atom {id} has no XYZ")))
        .collect::<Result<Vec<_>, _>>()?;
    let find = |r: u32| {
        index
            .get(&r)
            .copied()
            .ok_or_else(|| format!("MSI: bond names record {r}, not an atom"))
    };
    let graph_bonds = bonds
        .iter()
        .map(|&(a, b, t)| Ok((find(a)?, find(b)?, msi_order(t))))
        .collect::<Result<Vec<_>, String>>()?;
    // Every atom and bond of a model is listed, so no bonds means none.
    let mut m = explicit_graph(&elements, &graph_bonds)?;
    for (i, (_, a)) in atoms.iter().enumerate() {
        m.set_charge(chematic_core::AtomIdx(i as u32), a.formal);
    }
    let m = stereo_from_3d(m, &positions);
    let mut s = HubStructure::from_molecule(m, Some(positions), "");
    if atoms.iter().any(|(_, a)| a.charge.is_some()) {
        s.partial_charges = Some(atoms.iter().map(|(_, a)| a.charge.unwrap_or(0.0)).collect());
    }
    s.cell = <[[f64; 3]; 3]>::try_from(cell).ok();
    Ok(vec![s])
}

// ---------------------------------------------------------------- ABINIT

/// Values of the variables echoed in the last `-outvars:` block, keyed by
/// name (with any dataset suffix).
fn abinit_outvars(text: &str) -> Result<HashMap<String, Vec<String>>, String> {
    let start = text
        .rfind("-outvars: echo values of variables after computation")
        .or_else(|| text.rfind("-outvars: echo values of preprocessed input variables"))
        .ok_or("ABINIT: no -outvars section")?;
    let mut vars: HashMap<String, Vec<String>> = HashMap::new();
    let mut current: Option<String> = None;
    for line in text[start..].lines().skip(1) {
        if line.trim_start().starts_with("====") {
            break;
        }
        // Column 1 can carry a flag such as `P`.
        let body = line.get(1..).unwrap_or("");
        let mut f = body.split_whitespace().peekable();
        let Some(&first) = f.peek() else { continue };
        if first.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_') {
            let name = first.to_string();
            f.next();
            vars.insert(name.clone(), f.map(String::from).collect());
            current = Some(name);
        } else if let Some(name) = &current {
            vars.get_mut(name)
                .expect("current")
                .extend(f.map(String::from));
        }
    }
    Ok(vars)
}

/// Values one variable may expand to (about 33,000 atoms of positions).
const ABINIT_MAX_VALUES: usize = 100_000;
/// Datasets of one file, and atoms summed over them.
const ABINIT_MAX_DATASETS: usize = 1_000;
const ABINIT_MAX_TOTAL_ATOMS: usize = 1_000_000;

/// Numbers of a value list, expanding `n*x` repeats; stops at a unit word.
fn abinit_numbers(tokens: &[String]) -> Result<(Vec<f64>, Option<&str>), String> {
    let mut out = Vec::new();
    for t in tokens {
        if let Some((n, x)) = t.split_once('*') {
            let n: usize = n.parse().map_err(|_| format!("ABINIT: bad repeat {t:?}"))?;
            let x: f64 = x.parse().map_err(|_| format!("ABINIT: bad number {t:?}"))?;
            if n > ABINIT_MAX_VALUES.saturating_sub(out.len()) {
                return Err(format!("ABINIT: too many values at {t:?}"));
            }
            out.extend(std::iter::repeat_n(x, n));
        } else if let Ok(x) = t.parse::<f64>() {
            out.push(x);
        } else {
            return Ok((out, Some(t.as_str())));
        }
    }
    Ok((out, None))
}

/// Numbers and trailing unit word of one variable.
type Values = (Vec<f64>, Option<String>);

struct Outvars(HashMap<String, Vec<String>>);

impl Outvars {
    /// `name` with the dataset suffix `d`, else without it.
    fn get(&self, name: &str, d: &str) -> Result<Option<Values>, String> {
        self.0
            .get(&format!("{name}{d}"))
            .or_else(|| self.0.get(name))
            .map(|v| abinit_numbers(v).map(|(n, u)| (n, u.map(String::from))))
            .transpose()
    }

    fn list(&self, name: &str, d: &str) -> Result<Option<Vec<f64>>, String> {
        Ok(self.get(name, d)?.map(|(v, _)| v))
    }

    fn datasets(&self) -> Result<Vec<String>, String> {
        if let Some(v) = self.list("jdtset", "")? {
            if v.len() > ABINIT_MAX_DATASETS {
                return Err("ABINIT: too many datasets".into());
            }
            return Ok(v.iter().map(|x| format!("{}", *x as i64)).collect());
        }
        Ok(match self.list("ndtset", "")? {
            Some(v) if v.first().is_some_and(|&n| n >= 1.0) => {
                if v[0] > ABINIT_MAX_DATASETS as f64 {
                    return Err("ABINIT: too many datasets".into());
                }
                (1..=v[0] as i64).map(|d| d.to_string()).collect()
            }
            _ => vec![String::new()],
        })
    }

    fn cell(&self, d: &str) -> Result<[[f64; 3]; 3], String> {
        let (acell, unit) = self.get("acell", d)?.unwrap_or((vec![1.0; 3], None));
        let scale = if unit.is_some_and(|u| u.starts_with("Ang")) {
            1.0
        } else {
            BOHR
        };
        let rprim = self
            .list("rprim", d)?
            .unwrap_or_else(|| vec![1., 0., 0., 0., 1., 0., 0., 0., 1.]);
        if acell.len() < 3 || rprim.len() < 9 {
            return Err(format!("ABINIT: dataset {d}: acell or rprim is incomplete"));
        }
        Ok(std::array::from_fn(|i| {
            std::array::from_fn(|k| rprim[3 * i + k] * acell[i] * scale)
        }))
    }

    /// xangst (Å), else xcart (Bohr), else xred (default zero).
    fn positions(
        &self,
        d: &str,
        natom: usize,
        cell: &[[f64; 3]; 3],
    ) -> Result<Vec<[f64; 3]>, String> {
        let triples = |v: Option<Vec<f64>>, f: f64| -> Option<Vec<[f64; 3]>> {
            v.filter(|v| v.len() >= 3 * natom).map(|v| {
                (0..natom)
                    .map(|i| std::array::from_fn(|k| v[3 * i + k] * f))
                    .collect()
            })
        };
        if let Some(p) = triples(self.list("xangst", d)?, 1.0) {
            return Ok(p);
        }
        if let Some(p) = triples(self.list("xcart", d)?, BOHR) {
            return Ok(p);
        }
        let red = triples(self.list("xred", d)?, 1.0).unwrap_or_else(|| vec![[0.0; 3]; natom]);
        Ok(red
            .iter()
            .map(|r| std::array::from_fn(|k| (0..3).map(|i| r[i] * cell[i][k]).sum()))
            .collect())
    }

    fn dataset(&self, d: &str, znucl: &[f64]) -> Result<HubStructure, String> {
        let natom = self
            .list("natom", d)?
            .and_then(|v| v.first().copied())
            .ok_or("ABINIT: no natom")? as usize;
        if natom > ABINIT_MAX_VALUES {
            return Err(format!("ABINIT: dataset {d}: natom {natom} is too large"));
        }
        let typat = self.list("typat", d)?.unwrap_or_else(|| vec![1.0; natom]);
        if natom == 0 || typat.len() < natom {
            return Err(format!(
                "ABINIT: dataset {d}: typat has {} entries for {natom} atoms",
                typat.len()
            ));
        }
        let elements = typat[..natom]
            .iter()
            .map(|&t| {
                znucl
                    .get((t as usize).wrapping_sub(1))
                    .and_then(|&z| Element::from_atomic_number(z.round() as u8))
                    .ok_or_else(|| format!("ABINIT: typat {t} has no znucl"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        let cell = self.cell(d)?;
        let mut s = HubStructure::from_atoms(&elements, self.positions(d, natom, &cell)?, "");
        s.cell = Some(cell);
        s.energy_hartree = self.list("etotal", d)?.and_then(|v| v.first().copied());
        Ok(s)
    }
}

fn abinit(text: &str) -> Result<Vec<HubStructure>, String> {
    let vars = Outvars(abinit_outvars(text)?);
    let znucl = vars.list("znucl", "")?.ok_or("ABINIT: no znucl")?;
    let mut atoms = 0;
    vars.datasets()?
        .iter()
        .map(|d| {
            let s = vars.dataset(d, &znucl)?;
            atoms += s.molecule.as_ref().map_or(0, |m| m.atom_count());
            if atoms > ABINIT_MAX_TOTAL_ATOMS {
                return Err("ABINIT: too many atoms over all datasets".into());
            }
            Ok(s)
        })
        .collect()
}
