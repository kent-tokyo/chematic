//! Tree of parts to graph: place each feature at its locant, or at the only
//! position it can take.

use super::grammar::{Group, Kind, Locants, Prefix, Simple, Suffix, SuffixKind};
use super::graph::Graph;
use super::{NameError, NameErrorKind};
use chematic_core::Molecule;
use core::ops::Range;

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;

/// A group as built, with the atom its free valence is on.
struct Fragment {
    graph: Graph,
    attach: usize,
}

pub(super) fn molecule(group: &Group) -> Result<Molecule, NameError> {
    build(group, false)?.graph.molecule(&group.span)
}

fn locant_error(span: &Range<usize>) -> NameError {
    NameError {
        kind: NameErrorKind::Locant,
        span: span.clone(),
    }
}

fn ambiguous(span: &Range<usize>) -> NameError {
    NameError {
        kind: NameErrorKind::Ambiguous,
        span: span.clone(),
    }
}

/// Carbon indices for explicit locants, one per copy of the feature.
fn explicit(
    locants: &Locants,
    count: usize,
    carbons: usize,
    span: &Range<usize>,
) -> Result<Vec<usize>, NameError> {
    if locants.values.len() != count {
        return Err(locant_error(span));
    }
    locants
        .values
        .iter()
        .map(|&v| {
            if v >= 1 && v <= carbons {
                Ok(v - 1)
            } else {
                Err(locant_error(&locants.span))
            }
        })
        .collect()
}

fn build(group: &Group, substituent: bool) -> Result<Fragment, NameError> {
    let n = group.carbons;
    let mut graph = Graph::default();
    for _ in 0..n {
        graph.atom(C, 0, &group.span)?;
    }
    for i in 1..n {
        graph.bond(i - 1, i, 1, &group.span)?;
    }
    if group.ring {
        graph.bond(n - 1, 0, 1, &group.span)?;
    }
    unsaturate(&mut graph, group)?;
    if let Some(suffix) = &group.suffix {
        add_suffix(&mut graph, group, suffix)?;
    }
    if substituent && (group.attach < 1 || group.attach > n) {
        return Err(locant_error(&group.span));
    }
    let attach = group.attach.saturating_sub(1);
    add_prefixes(&mut graph, group, substituent)?;
    Ok(Fragment { graph, attach })
}

fn unsaturate(graph: &mut Graph, group: &Group) -> Result<(), NameError> {
    let n = group.carbons;
    for u in &group.unsaturations {
        let positions = if u.locants.values.is_empty() {
            // `ethene`, `propyne`, and a ring's single `ene` at 1.
            let only = u.count == 1
                && group.unsaturations.len() == 1
                && (n == 2 || (n == 3 && !group.ring) || group.ring);
            if !only {
                return Err(ambiguous(&u.span));
            }
            vec![0]
        } else {
            explicit(&u.locants, u.count, n, &u.span)?
        };
        for start in positions {
            let end = if start + 1 < n {
                start + 1
            } else if group.ring {
                0
            } else {
                return Err(locant_error(&u.span));
            };
            // Cumulated bonds are valid; a second bond on one pair is not.
            if graph.bond_order(start, end) != 1 {
                return Err(locant_error(&u.span));
            }
            graph.bond(start, end, u.order - 1, &u.span)?;
        }
    }
    Ok(())
}

/// Where each copy of the suffix goes.
fn suffix_positions(group: &Group, suffix: &Suffix) -> Result<Vec<usize>, NameError> {
    use SuffixKind::{Al, Amine, Nitrile, OicAcid, Ol, One, Thiol};
    let n = group.carbons;
    let span = &suffix.span;
    let terminal = matches!(suffix.kind, Al | OicAcid | Nitrile);
    if terminal && group.ring {
        return Err(NameError {
            kind: NameErrorKind::Unsupported,
            span: span.clone(),
        });
    }
    if !suffix.locants.values.is_empty() {
        let positions = explicit(&suffix.locants, suffix.count, n, span)?;
        // A chain-end suffix is carbon 1, and a second one the other end.
        let ends = match positions.as_slice() {
            [p] => *p == 0,
            [p, q] => p.min(q) == &0 && p.max(q) == &(n - 1) && n > 1,
            _ => false,
        };
        if terminal && !ends {
            return Err(locant_error(span));
        }
        return Ok(positions);
    }
    if terminal {
        return match suffix.count {
            1 => Ok(vec![0]),
            2 if n > 1 => Ok(vec![0, n - 1]),
            _ => Err(locant_error(span)),
        };
    }
    if suffix.count != 1 {
        return Err(locant_error(span));
    }
    // One ring suffix is at 1 by the numbering rules; on a chain the locant
    // may be left out only when one position remains.
    let plain_chain = group.unsaturations.is_empty();
    let only = group.ring
        || n == 1
        || (n == 2 && plain_chain && matches!(suffix.kind, Ol | Thiol | Amine));
    if only {
        Ok(vec![0])
    } else if suffix.kind == One && plain_chain && (n == 3 || n == 4) {
        Ok(vec![1])
    } else {
        Err(ambiguous(span))
    }
}

fn add_suffix(graph: &mut Graph, group: &Group, suffix: &Suffix) -> Result<(), NameError> {
    use SuffixKind::{
        Al, Amine, Carbaldehyde, Carbonitrile, CarboxylicAcid, Nitrile, OicAcid, Ol, One, Thiol,
    };
    let span = &suffix.span;
    for carbon in suffix_positions(group, suffix)? {
        match suffix.kind {
            Ol => attach_atom(graph, carbon, O, 1, span)?,
            Thiol => attach_atom(graph, carbon, 16, 1, span)?,
            Amine => attach_atom(graph, carbon, N, 1, span)?,
            One => attach_atom(graph, carbon, O, 2, span)?,
            Al => attach_atom(graph, carbon, O, 2, span)?,
            OicAcid => carboxyl(graph, carbon, span)?,
            Nitrile => attach_atom(graph, carbon, N, 3, span)?,
            CarboxylicAcid | Carbaldehyde | Carbonitrile => {
                let extra = graph.atom(C, 0, span)?;
                graph.bond(carbon, extra, 1, span)?;
                match suffix.kind {
                    CarboxylicAcid => carboxyl(graph, extra, span)?,
                    Carbaldehyde => attach_atom(graph, extra, O, 2, span)?,
                    _ => attach_atom(graph, extra, N, 3, span)?,
                }
            }
        }
    }
    Ok(())
}

fn attach_atom(
    graph: &mut Graph,
    carbon: usize,
    element: u8,
    order: u8,
    span: &Range<usize>,
) -> Result<(), NameError> {
    let atom = graph.atom(element, 0, span)?;
    graph.bond(carbon, atom, order, span)
}

fn carboxyl(graph: &mut Graph, carbon: usize, span: &Range<usize>) -> Result<(), NameError> {
    attach_atom(graph, carbon, O, 2, span)?;
    attach_atom(graph, carbon, O, 1, span)
}

/// The position of a prefix written without a locant, if only one reading
/// exists.
fn implied_position(
    graph: &Graph,
    group: &Group,
    substituent: bool,
    prefix: &Prefix,
) -> Result<usize, NameError> {
    let n = group.carbons;
    let alone = group.prefixes.len() == 1
        && prefix.count == 1
        && group.suffix.is_none()
        && group.unsaturations.is_empty()
        && !substituent;
    // Every position of an unsubstituted ring, and both of ethane, are alike.
    if alone && (group.ring || n == 2) {
        return Ok(0);
    }
    let mut open = (0..n).filter(|&i| {
        graph.free(i) > 0 && !(substituent && i + 1 == group.attach && graph.free(i) == 1)
    });
    match (open.next(), open.next()) {
        (Some(only), None) => Ok(only),
        _ => Err(ambiguous(&prefix.span)),
    }
}

fn add_prefixes(graph: &mut Graph, group: &Group, substituent: bool) -> Result<(), NameError> {
    // A substituent's free valence occupies one bond of its attach carbon.
    let attach = substituent.then(|| group.attach - 1);
    let mut placed: Vec<(usize, &Prefix)> = Vec::new();
    for prefix in &group.prefixes {
        if !prefix.locants.values.is_empty() {
            for position in explicit(&prefix.locants, prefix.count, group.carbons, &prefix.span)? {
                placed.push((position, prefix));
            }
        }
    }
    for (position, prefix) in placed {
        add_prefix(graph, position, prefix)?;
    }
    for prefix in &group.prefixes {
        if prefix.locants.values.is_empty() {
            // Several copies fit one carbon only on a one-carbon parent.
            let position = if group.carbons == 1 {
                0
            } else if prefix.count == 1 {
                implied_position(graph, group, substituent, prefix)?
            } else {
                return Err(ambiguous(&prefix.span));
            };
            for _ in 0..prefix.count {
                add_prefix(graph, position, prefix)?;
            }
        }
    }
    if let Some(carbon) = attach
        && graph.free(carbon) == 0
    {
        return Err(NameError {
            kind: NameErrorKind::Valence,
            span: group.span.clone(),
        });
    }
    Ok(())
}

fn add_prefix(graph: &mut Graph, carbon: usize, prefix: &Prefix) -> Result<(), NameError> {
    let span = &prefix.span;
    match &prefix.kind {
        Kind::Group(group) => {
            let fragment = build(group, true)?;
            let root = graph.merge(&fragment.graph, fragment.attach, span)?;
            graph.bond(carbon, root, 1, span)
        }
        Kind::Simple(simple) => match simple {
            Simple::Fluoro => attach_atom(graph, carbon, 9, 1, span),
            Simple::Chloro => attach_atom(graph, carbon, 17, 1, span),
            Simple::Bromo => attach_atom(graph, carbon, 35, 1, span),
            Simple::Iodo => attach_atom(graph, carbon, 53, 1, span),
            Simple::Hydroxy => attach_atom(graph, carbon, O, 1, span),
            Simple::Amino => attach_atom(graph, carbon, N, 1, span),
            Simple::Oxo => attach_atom(graph, carbon, O, 2, span),
            Simple::Nitro => {
                let n = graph.atom(N, 1, span)?;
                graph.bond(carbon, n, 1, span)?;
                attach_atom(graph, n, O, 2, span)?;
                let o = graph.atom(O, -1, span)?;
                graph.bond(n, o, 1, span)
            }
            Simple::Cyano => {
                let c = graph.atom(C, 0, span)?;
                graph.bond(carbon, c, 1, span)?;
                attach_atom(graph, c, N, 3, span)
            }
        },
    }
}
