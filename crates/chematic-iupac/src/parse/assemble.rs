//! Tree of parts to graph: place each feature at its locant, or at the only
//! position it can take.

use super::grammar::{Core, Group, Kind, Link, Locants, Prefix, Simple, Suffix, SuffixKind};
use super::graph::Graph;
use super::ring_systems::Saturation;
use super::{NameError, NameErrorKind};
use core::ops::Range;

const C: u8 = 6;
const N: u8 = 7;
const O: u8 = 8;
const S: u8 = 16;

/// A group as built, with the atom its free valence is on.
pub(super) struct Fragment {
    pub(super) graph: Graph,
    pub(super) attach: usize,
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

/// The parent atoms in locant order.
fn skeleton(graph: &mut Graph, group: &Group) -> Result<Vec<usize>, NameError> {
    let span = &group.span;
    match group.core {
        Core::Nitrogen => Ok(vec![graph.atom(N, 0, span)?]),
        Core::Silicon => Ok(vec![graph.atom(14, 0, span)?]),
        Core::Urea => {
            let n1 = graph.atom(N, 0, span)?;
            let c = graph.atom(C, 0, span)?;
            let n3 = graph.atom(N, 0, span)?;
            graph.bond(n1, c, 1, span)?;
            graph.bond(c, n3, 1, span)?;
            attach_atom(graph, c, O, 2, span)?;
            Ok(vec![n1, c, n3])
        }
        Core::Named(system) => {
            let mut atoms = Vec::with_capacity(system.elements.len());
            for &element in system.elements {
                atoms.push(graph.atom(element, 0, span)?);
            }
            for (a, b) in system.bonds() {
                graph.bond(atoms[a], atoms[b], 1, span)?;
            }
            Ok(atoms)
        }
        Core::Chain | Core::Ring | Core::Benzene => {
            let n = group.carbons;
            let mut atoms = Vec::with_capacity(n);
            for _ in 0..n {
                atoms.push(graph.atom(C, 0, span)?);
            }
            if let (Core::Benzene, Ok(ring)) = (group.core, <&[usize; 6]>::try_from(&atoms[..])) {
                graph.benzene(ring);
            } else {
                for i in 1..n {
                    graph.bond(atoms[i - 1], atoms[i], 1, span)?;
                }
                if group.core == Core::Ring {
                    graph.bond(atoms[n - 1], atoms[0], 1, span)?;
                }
            }
            Ok(atoms)
        }
    }
}

pub(super) fn build(group: &Group, substituent: bool) -> Result<Fragment, NameError> {
    let mut graph = Graph::default();
    let atoms = skeleton(&mut graph, group)?;
    unsaturate(&mut graph, group, &atoms)?;
    let mut nitrogens = match group.core {
        Core::Nitrogen => atoms.clone(),
        Core::Urea => vec![atoms[0], atoms[2]],
        _ => Vec::new(),
    };
    if let Some(suffix) = &group.suffix {
        nitrogens.extend(add_suffix(&mut graph, group, &atoms, suffix)?);
    }
    if substituent && (group.attach < 1 || group.attach > atoms.len()) {
        return Err(locant_error(&group.span));
    }
    let mut attach = atoms[group.attach.saturating_sub(1).min(atoms.len() - 1)];
    let free_valence = (substituent && group.links.is_empty()).then_some(attach);
    // Ring nitrogens are what `N` means when no suffix brought one.
    if let Core::Named(system) = group.core
        && nitrogens.is_empty()
    {
        nitrogens = atoms
            .iter()
            .zip(system.elements)
            .filter(|&(_, &element)| element == N)
            .map(|(&atom, _)| atom)
            .collect();
    }
    add_prefixes(&mut graph, group, &atoms, &nitrogens, free_valence)?;
    finish_ring(&mut graph, group, &atoms, substituent.then_some(attach))?;
    for &link in &group.links {
        attach = add_link(&mut graph, attach, link, &group.span)?;
    }
    if substituent && graph.free(attach) == 0 {
        return Err(NameError {
            kind: NameErrorKind::Valence,
            span: group.span.clone(),
        });
    }
    Ok(Fragment { graph, attach })
}

/// Apply `hydro` and indicated hydrogens and place the ring's double bonds.
fn finish_ring(
    graph: &mut Graph,
    group: &Group,
    atoms: &[usize],
    reserved: Option<usize>,
) -> Result<(), NameError> {
    let hydro_prefixes = group
        .prefixes
        .iter()
        .filter(|p| matches!(p.kind, Kind::Hydro));
    let Core::Named(system) = group.core else {
        let mut hydro_prefixes = hydro_prefixes;
        return match hydro_prefixes.next() {
            Some(prefix) => Err(NameError {
                kind: NameErrorKind::Unsupported,
                span: prefix.span.clone(),
            }),
            None => Ok(()),
        };
    };
    let index = |locant: usize, span: &Range<usize>| {
        (1..=system.numbered)
            .contains(&locant)
            .then(|| locant - 1)
            .ok_or_else(|| locant_error(span))
    };
    let indicated = group
        .indicated
        .iter()
        .map(|&l| index(l, &group.span))
        .collect::<Result<Vec<_>, _>>()?;
    let mut hydro = Vec::new();
    let mut hydro_all = 0;
    for prefix in hydro_prefixes {
        let values = &prefix.locants.values;
        if prefix.locants.is_empty() {
            hydro_all += prefix.count;
        } else if values.len() == prefix.count && prefix.locants.nitrogen == 0 {
            for &locant in values {
                let at = index(locant, &prefix.span)?;
                // A position cannot be both `1H` and hydrogenated.
                if hydro.contains(&at) || indicated.contains(&at) {
                    return Err(locant_error(&prefix.span));
                }
                hydro.push(at);
            }
        } else {
            return Err(locant_error(&prefix.span));
        }
    }
    let saturation = Saturation {
        indicated: &indicated,
        hydro: &hydro,
        hydro_all,
        reserved,
    };
    system.finish(graph, atoms, &saturation, &group.span)
}

/// Put `link` on `from` and return the atom that now holds the free valence.
fn add_link(
    graph: &mut Graph,
    from: usize,
    link: Link,
    span: &Range<usize>,
) -> Result<usize, NameError> {
    let element = match link {
        Link::Acyl => {
            attach_atom(graph, from, O, 2, span)?;
            return Ok(from);
        }
        Link::Carbonyl | Link::Methylene => C,
        Link::Oxy => O,
        Link::Sulfanyl | Link::Sulfinyl | Link::Sulfonyl => S,
    };
    let atom = graph.atom(element, 0, span)?;
    match link {
        Link::Sulfinyl => graph.set_valence(atom, 4),
        Link::Sulfonyl => graph.set_valence(atom, 6),
        _ => {}
    }
    graph.bond(from, atom, 1, span)?;
    let oxygens = match link {
        Link::Carbonyl | Link::Sulfinyl => 1,
        Link::Sulfonyl => 2,
        _ => 0,
    };
    for _ in 0..oxygens {
        attach_atom(graph, atom, O, 2, span)?;
    }
    Ok(atom)
}

fn unsaturate(graph: &mut Graph, group: &Group, atoms: &[usize]) -> Result<(), NameError> {
    let n = group.carbons;
    let ring = group.core == Core::Ring;
    for u in &group.unsaturations {
        let positions = if u.locants.is_empty() {
            // `ethene`, `propene`, `propenal`, and a ring's single `ene`.
            // On a ring with a suffix (`cyclohexenol`) it could be anywhere.
            let single = u.count == 1 && group.unsaturations.len() == 1;
            let terminal = group.suffix.as_ref().map(|s| {
                use SuffixKind::{Al, Amide, Nitrile, OicAcid};
                matches!(s.kind, Al | Amide | Nitrile | OicAcid)
            });
            match (n, ring, terminal) {
                (2, _, _) | (3, false, None) if single => vec![0],
                (3, false, Some(true)) if single => vec![1],
                (_, true, None) if single => vec![0],
                _ => return Err(ambiguous(&u.span)),
            }
        } else {
            explicit(&u.locants, u.count, n, &u.span)?
        };
        for start in positions {
            let end = if start + 1 < n {
                start + 1
            } else if ring {
                0
            } else {
                return Err(locant_error(&u.span));
            };
            // Cumulated bonds are valid; a second bond on one pair is not.
            let (a, b) = (atoms[start], atoms[end]);
            if graph.bond_order(a, b) != 1 {
                return Err(locant_error(&u.span));
            }
            graph.bond(a, b, u.order - 1, &u.span)?;
        }
    }
    Ok(())
}

/// Where each copy of the suffix goes.
fn suffix_positions(group: &Group, suffix: &Suffix) -> Result<Vec<usize>, NameError> {
    use SuffixKind::{Al, Amide, Nitrile, OicAcid, One};
    let n = group.carbons;
    let span = &suffix.span;
    let terminal = matches!(suffix.kind, Al | Amide | OicAcid | Nitrile);
    let ring = group.core != Core::Chain;
    if terminal && ring {
        return Err(NameError {
            kind: NameErrorKind::Unsupported,
            span: span.clone(),
        });
    }
    if !suffix.locants.is_empty() {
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
    // Positions of a named ring differ, so the locant is needed.
    if matches!(group.core, Core::Named(_)) {
        return Err(ambiguous(span));
    }
    let only = ring || n == 1 || (n == 2 && plain_chain && suffix.kind != One);
    if only {
        Ok(vec![0])
    } else if suffix.kind == One && plain_chain && (n == 3 || n == 4) {
        Ok(vec![1])
    } else {
        Err(ambiguous(span))
    }
}

/// Add the suffix groups and return their nitrogens.
fn add_suffix(
    graph: &mut Graph,
    group: &Group,
    atoms: &[usize],
    suffix: &Suffix,
) -> Result<Vec<usize>, NameError> {
    use SuffixKind::{
        Al, Amide, Amine, Carbaldehyde, Carbonitrile, Carboxamide, CarboxylicAcid, Nitrile,
        OicAcid, Ol, One, Sulfonamide, SulfonicAcid, Thiol,
    };
    let span = &suffix.span;
    let mut nitrogens = Vec::new();
    for position in suffix_positions(group, suffix)? {
        let mut carbon = atoms[position];
        if matches!(
            suffix.kind,
            CarboxylicAcid | Carbaldehyde | Carbonitrile | Carboxamide
        ) {
            let extra = graph.atom(C, 0, span)?;
            graph.bond(carbon, extra, 1, span)?;
            carbon = extra;
        }
        match suffix.kind {
            Ol => attach_atom(graph, carbon, O, 1, span)?,
            Thiol => attach_atom(graph, carbon, S, 1, span)?,
            Amine => nitrogens.push(nitrogen(graph, carbon, span)?),
            One | Al | Carbaldehyde => attach_atom(graph, carbon, O, 2, span)?,
            Nitrile | Carbonitrile => attach_atom(graph, carbon, N, 3, span)?,
            OicAcid | CarboxylicAcid => {
                attach_atom(graph, carbon, O, 2, span)?;
                hydroxide(graph, carbon, suffix.anion, span)?;
            }
            Amide | Carboxamide => {
                attach_atom(graph, carbon, O, 2, span)?;
                nitrogens.push(nitrogen(graph, carbon, span)?);
            }
            SulfonicAcid | Sulfonamide => {
                let sulfur = graph.atom(S, 0, span)?;
                graph.set_valence(sulfur, 6);
                graph.bond(carbon, sulfur, 1, span)?;
                attach_atom(graph, sulfur, O, 2, span)?;
                attach_atom(graph, sulfur, O, 2, span)?;
                if suffix.kind == SulfonicAcid {
                    hydroxide(graph, sulfur, suffix.anion, span)?;
                } else {
                    nitrogens.push(nitrogen(graph, sulfur, span)?);
                }
            }
        }
    }
    Ok(nitrogens)
}

fn nitrogen(graph: &mut Graph, on: usize, span: &Range<usize>) -> Result<usize, NameError> {
    let n = graph.atom(N, 0, span)?;
    graph.bond(on, n, 1, span)?;
    Ok(n)
}

/// `-OH`, or `-O(-)`.
fn hydroxide(
    graph: &mut Graph,
    on: usize,
    anion: bool,
    span: &Range<usize>,
) -> Result<(), NameError> {
    let o = graph.atom(O, if anion { -1 } else { 0 }, span)?;
    graph.bond(on, o, 1, span)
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

/// The position of a prefix written without a locant, if only one reading
/// exists.
fn implied_position(
    graph: &Graph,
    group: &Group,
    atoms: &[usize],
    free_valence: Option<usize>,
    prefix: &Prefix,
) -> Result<usize, NameError> {
    let alone = group.prefixes.len() == 1
        && prefix.count == 1
        && group.suffix.is_none()
        && group.unsaturations.is_empty()
        && free_valence.is_none()
        && group.links.is_empty();
    // Every position of an unsubstituted ring, both of ethane and both
    // nitrogens of urea are alike.
    if matches!(group.core, Core::Named(_)) {
        return Err(ambiguous(&prefix.span));
    }
    let alike = group.core != Core::Chain || atoms.len() == 2;
    if alone && alike {
        return Ok(atoms[0]);
    }
    // The free valence of a substituent takes one bond of its atom.
    let room =
        |atom: usize| graph.free(atom) - u8::from(Some(atom) == free_valence).min(graph.free(atom));
    let mut open = atoms.iter().copied().filter(|&a| room(a) > 0);
    match (open.next(), open.next()) {
        (Some(only), None) if usize::from(room(only)) >= prefix.count || atoms.len() == 1 => {
            Ok(only)
        }
        _ => Err(ambiguous(&prefix.span)),
    }
}

/// The atoms named by a prefix's locants.
fn located(
    group: &Group,
    atoms: &[usize],
    nitrogens: &[usize],
    prefix: &Prefix,
) -> Result<Vec<usize>, NameError> {
    let locants = &prefix.locants;
    let span = &prefix.span;
    if let Some(distance) = locants.relative {
        // `o-chlorotoluene` from the group at 1; `p-dichlorobenzene`.
        let anchored =
            group.suffix.is_some() || group.prefixes.iter().any(|p| p.locants.values == [1]);
        let others = group.prefixes.len() - 1;
        return match (group.core, prefix.count) {
            (Core::Benzene, 1) if anchored => Ok(vec![atoms[distance]]),
            (Core::Benzene, 2) if !anchored && others == 0 => Ok(vec![atoms[0], atoms[distance]]),
            _ => Err(locant_error(span)),
        };
    }
    if locants.values.len() + locants.nitrogen != prefix.count {
        return Err(locant_error(span));
    }
    let carbons = Locants {
        values: locants.values.clone(),
        span: locants.span.clone(),
        ..Locants::default()
    };
    let mut positions: Vec<usize> = explicit(&carbons, carbons.values.len(), atoms.len(), span)?
        .into_iter()
        .map(|i| atoms[i])
        .collect();
    if locants.nitrogen > 0 {
        // `N` needs one nitrogen to mean.
        let [n] = nitrogens else {
            return Err(locant_error(span));
        };
        positions.extend(std::iter::repeat_n(*n, locants.nitrogen));
    }
    Ok(positions)
}

fn add_prefixes(
    graph: &mut Graph,
    group: &Group,
    atoms: &[usize],
    nitrogens: &[usize],
    free_valence: Option<usize>,
) -> Result<(), NameError> {
    let placed = |p: &&Prefix| !matches!(p.kind, Kind::Hydro);
    for prefix in group
        .prefixes
        .iter()
        .filter(placed)
        .filter(|p| !p.locants.is_empty())
    {
        for position in located(group, atoms, nitrogens, prefix)? {
            add_prefix(graph, position, prefix)?;
        }
    }
    for prefix in group
        .prefixes
        .iter()
        .filter(placed)
        .filter(|p| p.locants.is_empty())
    {
        // Every copy goes on the one atom of a one-atom parent.
        // `aminomethyl...`, `phenylmethoxy...` may be one substituent, and
        // `dimethylacetamide` may mean the nitrogen.
        let compound = matches!(prefix.kind, Kind::Group(_) | Kind::Simple(Simple::Amino));
        if (prefix.glued && (compound || atoms.len() > 1) && group.core != Core::Silicon)
            || (matches!(prefix.kind, Kind::Group(_))
                && group.suffix.is_some()
                && !nitrogens.is_empty())
        {
            return Err(ambiguous(&prefix.span));
        }
        let position = if atoms.len() == 1 {
            atoms[0]
        } else {
            implied_position(graph, group, atoms, free_valence, prefix)?
        };
        for _ in 0..prefix.count {
            add_prefix(graph, position, prefix)?;
        }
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
            Simple::Silyl => Err(NameError {
                kind: NameErrorKind::Unsupported,
                span: span.clone(),
            }),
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
        // Applied by `finish_ring`.
        Kind::Hydro => Ok(()),
    }
}
