//! Stereo in CML as Open Babel and CDK write it: `atomParity` inside an
//! `<atom>` (its four ligands, the centre itself standing for an implicit
//! hydrogen; positive when, looking from the first, the other three run
//! clockwise) and `bondStereo` C/T with `atomRefs4` inside a double
//! `<bond>`. Wedges (`bondStereo` W/H) are not read: they only restate the
//! parity for a drawing.

use std::collections::HashMap;

use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, Molecule, STEREO_H_SENTINEL};

/// The value of attribute `key` in the start tag `tag`.
fn attr<'a>(tag: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = tag;
    while let Some(i) = rest.find(key) {
        let before = rest[..i].chars().last();
        let after = rest[i + key.len()..].trim_start();
        rest = &rest[i + key.len()..];
        if !before.is_some_and(char::is_whitespace) {
            continue;
        }
        let Some(value) = after.strip_prefix('=') else {
            continue;
        };
        let value = value.trim_start();
        let quote = value.chars().next()?;
        if quote != '"' && quote != '\'' {
            return None;
        }
        return value[1..].split(quote).next();
    }
    None
}

/// The local name of a start tag (`<cml:atom ...` -> `atom`).
fn name(tag: &str) -> &str {
    let n = tag
        .trim_start_matches('<')
        .split(|c: char| c.is_whitespace() || c == '>' || c == '/')
        .next()
        .unwrap_or("");
    n.rsplit(':').next().unwrap_or(n)
}

enum Mark {
    Parity(AtomIdx, [String; 4], f64),
    CisTrans([String; 4], bool),
}

/// Stereo marks in document order.
fn marks(text: &str) -> (HashMap<String, AtomIdx>, Vec<Mark>) {
    let mut ids = HashMap::new();
    let mut out = Vec::new();
    let (mut atoms, mut at) = (0u32, 0usize);
    while let Some(k) = text[at..].find('<') {
        let start = at + k;
        let Some(len) = text[start..].find('>') else {
            break;
        };
        let tag = &text[start..=start + len];
        at = start + len + 1;
        if tag.starts_with("</") || tag.starts_with("<!") || tag.starts_with("<?") {
            continue;
        }
        let body = || text[at..].split('<').next().unwrap_or("").trim();
        let refs = || -> Option<[String; 4]> {
            let v: Vec<String> = attr(tag, "atomRefs4")?
                .split_whitespace()
                .map(str::to_string)
                .collect();
            v.try_into().ok()
        };
        match name(tag) {
            "atom" => {
                if let Some(id) = attr(tag, "id") {
                    ids.insert(id.to_string(), AtomIdx(atoms));
                }
                atoms += 1;
            }
            "atomParity" if atoms > 0 => {
                if let (Some(r), Ok(p)) = (refs(), body().parse::<f64>()) {
                    out.push(Mark::Parity(AtomIdx(atoms - 1), r, p));
                }
            }
            "bondStereo" => match (refs(), body()) {
                (Some(r), "C") => out.push(Mark::CisTrans(r, true)),
                (Some(r), "T") => out.push(Mark::CisTrans(r, false)),
                _ => {}
            },
            _ => {}
        }
    }
    (ids, out)
}

fn bond_between(m: &Molecule, a: AtomIdx, b: AtomIdx) -> Option<BondIdx> {
    m.neighbors(a).find(|(n, _)| *n == b).map(|(_, bi)| bi)
}

pub(super) fn set_parity(m: &mut Molecule, centre: AtomIdx, refs: [AtomIdx; 4], parity: f64) {
    if parity == 0.0 {
        return;
    }
    let order: Vec<u32> = refs
        .iter()
        .map(|&r| if r == centre { STEREO_H_SENTINEL } else { r.0 })
        .collect();
    let real: Vec<u32> = order
        .iter()
        .copied()
        .filter(|&r| r != STEREO_H_SENTINEL)
        .collect();
    let mut neighbours: Vec<u32> = m.neighbors(centre).map(|(n, _)| n.0).collect();
    let mut sorted = real.clone();
    sorted.sort_unstable();
    neighbours.sort_unstable();
    sorted.dedup();
    // The four ligands are the centre's neighbours (and at most one H).
    if sorted.len() != real.len() || sorted != neighbours || real.len() + 1 < order.len() {
        return;
    }
    let mut order = order;
    let has_h = chematic_core::implicit_hcount(m, centre) > 0
        || m.atom(centre).hydrogen_count.is_some_and(|h| h > 0);
    if let (false, Some(k)) = (has_h, order.iter().position(|&r| r == STEREO_H_SENTINEL)) {
        // A lone pair: chematic keeps three ligands, the lone pair standing
        // second. Moving it there with an even permutation keeps the parity.
        if k != 1 {
            order.swap(k, 1);
            let others: Vec<usize> = (0..4).filter(|&i| i != 1).collect();
            order.swap(others[1], others[2]);
        }
        order.remove(1);
    }
    m.set_stereo_neighbor_order(centre, order);
    m.set_chirality(
        centre,
        if parity > 0.0 {
            Chirality::Clockwise
        } else {
            Chirality::CounterClockwise
        },
    );
}

/// Marks the single bond from `end` to `sub` so that `sub` lies above
/// `end` when `above`.
fn mark(m: &mut Molecule, end: AtomIdx, sub: AtomIdx, above: bool) -> Option<()> {
    let b = bond_between(m, end, sub)?;
    m.set_bond_direction(
        b,
        if above {
            BondOrder::Up
        } else {
            BondOrder::Down
        },
    );
    m.set_bond_direction_anchor(b, end);
    Some(())
}

pub(super) fn set_cis_trans(m: &mut Molecule, [a, b, c, d]: [AtomIdx; 4], cis: bool) -> Option<()> {
    let double = bond_between(m, b, c)?;
    if m.bond(double).order != BondOrder::Double
        || bond_between(m, a, b).is_none()
        || bond_between(m, c, d).is_none()
    {
        return None;
    }
    let side = |m: &Molecule, end: AtomIdx, other: AtomIdx, sub: AtomIdx| {
        crate::stereo_depiction::marked_substituent(m, end, other)
            .map(|(s, above)| if s == sub { above } else { !above })
    };
    // A single bond between two double bonds may already carry a mark set
    // for its neighbour: derive the free side from whichever is set.
    match (side(m, b, c, a), side(m, c, b, d)) {
        (Some(_), Some(_)) => Some(()),
        (Some(above_a), None) => mark(m, c, d, above_a == cis),
        (None, Some(above_d)) => mark(m, b, a, above_d == cis),
        (None, None) => {
            // `a` or `d` may end a double bond of its own whose marks fix
            // the sense of the bond to it.
            let above_a = forced(m, a, b)
                .or_else(|| forced(m, d, c).map(|above_d| above_d == cis))
                .unwrap_or(true);
            mark(m, b, a, above_a)?;
            mark(m, c, d, above_a == cis)
        }
    }
}

/// Whether `x` must lie above `via` for the marks already on another
/// double bond at `x` to stay consistent: the other marked substituent of
/// `x` is on the opposite side to `via`.
fn forced(m: &Molecule, x: AtomIdx, via: AtomIdx) -> Option<bool> {
    let partner = m
        .neighbors(x)
        .find(|&(n, bi)| n != via && m.bond(bi).order == BondOrder::Double)?
        .0;
    let (s, above) = crate::stereo_depiction::marked_substituent(m, x, partner)?;
    (s != via).then_some(above)
}

/// Applies the stereo marks of the CML `text` (one molecule) to `m`.
pub(super) fn apply(text: &str, m: &mut Molecule) {
    let (ids, marks) = marks(text);
    let n = m.atom_count() as u32;
    let resolve = |r: &[String; 4]| -> Option<[AtomIdx; 4]> {
        let v: Vec<AtomIdx> = r
            .iter()
            .map(|id| ids.get(id).copied().filter(|a| a.0 < n))
            .collect::<Option<_>>()?;
        v.try_into().ok()
    };
    for mk in &marks {
        match mk {
            Mark::Parity(centre, r, p) => {
                if let Some(refs) = resolve(r).filter(|_| centre.0 < n) {
                    set_parity(m, *centre, refs, *p);
                }
            }
            Mark::CisTrans(r, cis) => {
                if let Some(refs) = resolve(r) {
                    let _ = set_cis_trans(m, refs, *cis);
                }
            }
        }
    }
}
