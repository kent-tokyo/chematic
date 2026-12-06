//! Hub readers for program outputs without a dedicated chematic parser:
//! MOPAC, DALTON, Psi4, OpenMolcas, GAMESS-UK, xtb, ACES II / CFOUR and
//! Turbomole. Each reads every
//! geometry block of the output (reduced to the last unless all frames were
//! asked for), with total charge, multiplicity and energy where printed.

use chematic_core::Element;

use super::read::select;
use super::{HubOptions, HubStructure};

const BOHR: f64 = 0.529_177_210_903;
const EV: f64 = 27.211_386_245_988;

/// `None` when `id` is not one of these programs.
pub(super) fn read(
    id: &str,
    text: &str,
    o: &HubOptions,
) -> Option<Result<Vec<HubStructure>, String>> {
    let frames = match id {
        "mopout" => mopac(text),
        "dallog" => dalton(text),
        "psi4" => psi4(text),
        "molcas" => molcas(text),
        "gukout" => gamess_uk(text),
        "xtbout" => xtb(text),
        "acesout" => cfour(text),
        "aoforce" => turbomole(text),
        _ => return None,
    };
    Some(if frames.is_empty() {
        Err("no geometry found".into())
    } else {
        Ok(select(frames, o))
    })
}

type Row = (Element, [f64; 3]);

/// Every block of rows following a header line. Up to `skip` lines that are
/// not rows may separate the header from the first row; the block ends at the
/// first line after it that is not a row.
fn blocks(
    text: &str,
    header: impl Fn(&str) -> Option<f64>,
    row: impl Fn(&[&str]) -> Option<Row>,
    skip: usize,
) -> Vec<(Vec<Element>, Vec<[f64; 3]>)> {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let Some(scale) = header(lines[i]) else {
            i += 1;
            continue;
        };
        i += 1;
        let mut skipped = 0;
        let (mut elements, mut pos) = (Vec::new(), Vec::new());
        while i < lines.len() {
            let tokens: Vec<&str> = lines[i].split_whitespace().collect();
            match row(&tokens) {
                Some((e, p)) => {
                    elements.push(e);
                    pos.push(p.map(|x| x * scale));
                }
                None if elements.is_empty() && skipped < skip => skipped += 1,
                None => break,
            }
            i += 1;
        }
        if !elements.is_empty() {
            out.push((elements, pos));
        }
    }
    out
}

fn floats(t: &[&str]) -> Option<[f64; 3]> {
    Some([t[0].parse().ok()?, t[1].parse().ok()?, t[2].parse().ok()?])
}

/// Element of a program's atom label (`C`, `CL1`, `Mo`, `h`): program
/// outputs never use biomolecular names, so `CA` is calcium.
fn label(t: &str) -> Option<Element> {
    let letters: String = t.chars().take_while(char::is_ascii_alphabetic).collect();
    let title = |s: &str| {
        let mut c = s.chars();
        c.next()
            .map(|f| f.to_ascii_uppercase().to_string() + &c.as_str().to_ascii_lowercase())
    };
    if letters.is_empty() || letters.len() > 2 {
        return None;
    }
    title(&letters)
        .and_then(|s| Element::from_symbol(&s))
        .or_else(|| title(&letters[..1]).and_then(|s| Element::from_symbol(&s)))
}

/// The number after the last occurrence of `key` (first parseable token).
fn last_number<T: std::str::FromStr>(text: &str, key: &str) -> Option<T> {
    text.lines().rev().find_map(|l| {
        let rest = &l[l.find(key)? + key.len()..];
        rest.split(|c: char| c.is_whitespace() || c == '=' || c == ':' || c == ',')
            .find(|t| !t.is_empty())?
            .parse()
            .ok()
    })
}

fn structures(
    frames: Vec<(Vec<Element>, Vec<[f64; 3]>)>,
    program: &str,
    charge: Option<i32>,
    multiplicity: Option<u32>,
    energy: Option<f64>,
) -> Vec<HubStructure> {
    let n = frames.len();
    frames
        .into_iter()
        .enumerate()
        .map(|(k, (e, p))| {
            let mut s = HubStructure::from_atoms(&e, p, "");
            s.charge = charge;
            s.multiplicity = multiplicity;
            if k + 1 == n {
                s.energy_hartree = energy;
            }
            s.properties.push(("program".into(), program.into()));
            s
        })
        .collect()
}

fn mopac(text: &str) -> Vec<HubStructure> {
    let frames = blocks(
        text,
        |l| (l.trim() == "CARTESIAN COORDINATES").then_some(1.0),
        |t| {
            (t.len() == 5 && t[0].parse::<u32>().is_ok())
                .then(|| Some((label(t[1])?, floats(&t[2..])?)))
                .flatten()
        },
        4,
    );
    let charge = last_number(text, "CHARGE ON SYSTEM");
    let energy = last_number::<f64>(text, "TOTAL ENERGY").map(|e| e / EV);
    structures(frames, "MOPAC", charge, None, energy)
}

fn dalton(text: &str) -> Vec<HubStructure> {
    let mut frames = blocks(
        text,
        |l| {
            let t = l.trim();
            (t.starts_with("Molecular geometry (au)")
                || t.starts_with("Next geometry (au)")
                || t.starts_with("Final geometry (au)"))
            .then_some(BOHR)
        },
        |t| {
            (t.len() >= 4)
                .then(|| Some((label(t[0])?, floats(&t[t.len() - 3..])?)))
                .flatten()
        },
        2,
    );
    if frames.is_empty() {
        // Single points print only the symmetry-coordinate table:
        // `C : 1 x 0.0 2 y 0.0 3 z 0.0`, bohr.
        frames = blocks(
            text,
            |l| {
                l.trim()
                    .starts_with("Cartesian Coordinates (a.u.)")
                    .then_some(BOHR)
            },
            |t| {
                let c = t.iter().position(|&x| x == ":")?;
                (t.len() == c + 10 && t[c + 2] == "x")
                    .then(|| Some((label(t[0])?, floats(&[t[c + 3], t[c + 6], t[c + 9]])?)))
                    .flatten()
            },
            4,
        );
    }
    let charge = last_number(text, "Total charge of the molecule");
    let energy = [
        "Final HF energy",
        "Final DFT energy",
        "Total energy CCSD(T)",
        "Total MP2   energy",
    ]
    .iter()
    .find_map(|k| last_number(text, k));
    structures(frames, "DALTON", charge, None, energy)
}

fn psi4(text: &str) -> Vec<HubStructure> {
    let frames = blocks(
        text,
        |l| {
            let t = l.trim();
            if t.starts_with("Geometry (in Angstrom)") {
                Some(1.0)
            } else if t.starts_with("Geometry (in Bohr)") {
                Some(BOHR)
            } else {
                None
            }
        },
        |t| {
            (t.len() >= 4)
                .then(|| Some((label(t[0])?, floats(&t[1..4])?)))
                .flatten()
        },
        4,
    );
    let charge = last_number(text, "charge =");
    let multiplicity = last_number(text, "multiplicity =");
    let energy = last_number(text, "Total Energy =");
    structures(frames, "Psi4", charge, multiplicity, energy)
}

fn molcas(text: &str) -> Vec<HubStructure> {
    let frames = blocks(
        text,
        |l| {
            l.contains("Cartesian Coordinates / Bohr, Angstrom")
                .then_some(1.0)
        },
        |t| {
            (t.len() == 8 && t[0].parse::<u32>().is_ok())
                .then(|| Some((label(t[1])?, floats(&t[5..])?)))
                .flatten()
        },
        4,
    );
    let charge = last_number::<f64>(text, "Total molecular charge").map(|q| q.round() as i32);
    let multiplicity =
        last_number(text, "Spin quantum number").map(|s: f64| (2.0 * s + 1.0).round() as u32);
    let energy = last_number(text, "Total SCF energy");
    structures(frames, "OpenMolcas", charge, multiplicity, energy)
}

fn gamess_uk(text: &str) -> Vec<HubStructure> {
    let mut frames = blocks(
        text,
        |l| {
            l.trim_end()
                .ends_with("nuclear coordinates")
                .then_some(BOHR)
        },
        |t| {
            if t.len() != 5 {
                return None;
            }
            let z: f64 = t[3].parse().ok()?;
            let e = label(t[4]).or_else(|| Element::from_atomic_number(z.round() as u8))?;
            Some((e, floats(&t[..3])?))
        },
        4,
    );
    if frames.is_empty() {
        frames.extend(guk_input_geometry(text));
    }
    let energy = last_number(text, "total energy");
    structures(frames, "GAMESS-UK", None, None, energy)
}

/// The boxed `molecular geometry` table of single points: rows
/// `* c 6.0 x y z shells *` (bohr) between basis-shell lines.
fn guk_input_geometry(text: &str) -> Option<(Vec<Element>, Vec<[f64; 3]>)> {
    let start = text.find("molecular geometry")?;
    let (mut elements, mut pos) = (Vec::new(), Vec::new());
    for line in text[start..].lines().skip(1) {
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() == 8 && t[0] == "*" && t[7] == "*" {
            let z: f64 = t[2].parse().ok()?;
            let e = label(t[1]).or_else(|| Element::from_atomic_number(z.round() as u8))?;
            elements.push(e);
            pos.push(floats(&t[3..6])?.map(|x| x * BOHR));
        } else if !elements.is_empty() && line.trim_start().starts_with("****") && t.len() == 1 {
            break;
        }
    }
    (!elements.is_empty()).then_some((elements, pos))
}

fn xtb(text: &str) -> Vec<HubStructure> {
    let frames = blocks(
        text,
        |l| (l.trim() == "final structure:").then_some(1.0),
        |t| {
            (t.len() == 4)
                .then(|| Some((label(t[0])?, floats(&t[1..])?)))
                .flatten()
        },
        4,
    );
    let charge = last_number::<f64>(text, ":: total charge").map(|q| q.round() as i32);
    let energy = last_number(text, "| TOTAL ENERGY");
    structures(frames, "xtb", charge, None, energy)
}

/// ACES II / CFOUR: every "Coordinates (in bohr)" table. Dummy atoms
/// (atomic number 0) are dropped.
fn cfour(text: &str) -> Vec<HubStructure> {
    let mut frames = Vec::new();
    let mut lines = text.lines();
    while let Some(line) = lines.next() {
        if !line.contains("Coordinates (in bohr)") {
            continue;
        }
        let (mut elements, mut pos) = (Vec::new(), Vec::new());
        let mut rules = 0;
        for l in lines.by_ref() {
            let t: Vec<&str> = l.split_whitespace().collect();
            if l.trim_start().starts_with("----") {
                rules += 1;
                if rules == 2 {
                    break;
                }
            } else if rules == 1 && t.len() == 5 && t[1] != "0" {
                let (Some(e), Some(p)) = (label(t[0]), floats(&t[2..])) else {
                    break;
                };
                elements.push(e);
                pos.push(p.map(|x| x * BOHR));
            }
        }
        if !elements.is_empty() {
            frames.push((elements, pos));
        }
    }
    if frames.is_empty() {
        // Atoms (no Z-matrix table): the integral program's "C #1 x y z" list.
        frames = blocks(
            text,
            |l| {
                l.contains("NUCLEAR COORDINATES (IN A.U.) ARE")
                    .then_some(BOHR)
            },
            |t| {
                (t.len() == 5 && t[1].starts_with('#'))
                    .then(|| Some((label(t[0])?, floats(&t[2..])?)))
                    .flatten()
            },
            1,
        );
    }
    let energy = last_number(text, "The final electronic energy is")
        .or_else(|| last_number(text, "E(SCF)="));
    structures(frames, "CFOUR", None, None, energy)
}

/// Turbomole program outputs (dscf, ridft, grad, aoforce, ricc2, ...):
/// every "atomic coordinates ... isotop" table, in bohr.
fn turbomole(text: &str) -> Vec<HubStructure> {
    let frames = blocks(
        text,
        |l| (l.contains("atomic coordinates") && l.contains("isotop")).then_some(BOHR),
        |t| {
            (6..=8)
                .contains(&t.len())
                .then(|| Some((label(t[3])?, floats(t)?)))
                .flatten()
        },
        0,
    );
    let energy = last_number(text, "|  total energy      =");
    structures(frames, "Turbomole", None, None, energy)
}
