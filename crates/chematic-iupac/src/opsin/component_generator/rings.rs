//! Ring systems that are given by rule: annulenes, spiro, von Baeyer.

use std::collections::{HashMap, VecDeque};

use super::*;

// ---------------------------------------------------------------- rings

pub(super) fn ring_closure(number: i64) -> String {
    if number > 9 {
        format!("%{number}")
    } else {
        number.to_string()
    }
}

/// The ring system of a multiplied stem, e.g. `pentacene` or `[8]annulene`.
pub(super) fn process_hydrocarbon_rings(tree: &mut Tree, sub: NodeId) -> Result {
    for el in tree.children_named(sub, "annulen") {
        let value = tree.value(el);
        let Some(m) = annulene().captures(&value) else {
            return fail("Invalid annulen tag");
        };
        let size = int(&m[1])?;
        if size < 3 {
            return fail("Invalid annulene size");
        }
        let start = if m[2].eq_ignore_ascii_case("yn") {
            "C1#C"
        } else {
            "c1c"
        };
        let smiles = format!("{start}{}1", repeat("c", size - 2)?);
        replace_with_ring(tree, el, &value, &smiles, "numeric", "ring");
    }
    for el in tree.children_named(sub, "hydrocarbonFusedRingSystem") {
        let multiplier = tree
            .previous_sibling(el)
            .filter(|&m| tree.name(m) == "multiplier");
        let Some(multiplier) = multiplier else {
            return fail("Invalid semi-trivially named hydrocarbon fused ring system");
        };
        let count = number(tree, multiplier)?;
        if count > 1000 {
            return fail("The structure is too large");
        }
        let smiles = fused_series_smiles(some(tree.attr(el, "value"))?, count)?;
        let name = format!("{}{}", tree.value(multiplier), tree.value(el));
        replace_with_ring(
            tree,
            el,
            &name,
            &smiles,
            "fusedRing",
            "hydrocarbonFusedRingSystem",
        );
        tree.detach(multiplier);
    }
    Ok(())
}

pub(super) fn replace_with_ring(
    tree: &mut Tree,
    old: NodeId,
    name: &str,
    smiles: &str,
    labels: &str,
    sub_type: &str,
) {
    let group = element(
        tree,
        "group",
        name,
        &[
            ("value", smiles),
            ("labels", labels),
            ("type", "ring"),
            ("subType", sub_type),
        ],
    );
    tree.insert_before(old, group);
    tree.detach(old);
}

pub(super) fn fused_series_smiles(class: &str, n: i64) -> Result<String> {
    let mut s = String::new();
    // `c<ring closure>c`
    let pair = |s: &mut String, closure: i64| {
        s.push('c');
        s.push_str(&ring_closure(closure));
        s.push('c');
    };
    let minimum = match class {
        "polyacene" | "polyaphene" | "polyhelicene" => 4,
        "polyalene" => 5,
        "polyphenylene" => 2,
        "polynaphthylene" => 3,
        _ => return fail("Unknown semi-trivially named hydrocarbon fused ring system"),
    };
    if n < minimum {
        return fail(format!("Invalid {class}"));
    }
    match class {
        "polyacene" => {
            s.push_str("c1ccc");
            for j in 2..=n {
                pair(&mut s, j);
            }
            s.push_str("ccc");
            for j in (3..=n).rev() {
                pair(&mut s, j);
            }
        }
        "polyaphene" => {
            s.push_str("c1ccc");
            let above = if n % 2 == 0 { (n - 2) / 2 } else { (n - 1) / 2 };
            let on_plane = if n % 2 == 0 { above + 1 } else { above };
            let mut opening = 2;
            for _ in 0..above {
                pair(&mut s, opening);
                opening += 1;
            }
            for _ in 0..on_plane {
                s.push_str("cc");
                s.push_str(&ring_closure(opening));
                opening += 1;
            }
            s.push_str("ccc");
            opening -= 1;
            for _ in 0..on_plane {
                s.push_str("cc");
                s.push_str(&ring_closure(opening));
                opening -= 1;
            }
            for _ in 1..above {
                pair(&mut s, opening);
                opening -= 1;
            }
        }
        "polyalene" => {
            s.push_str("c1");
            for _ in 3..n {
                s.push('c');
            }
            s.push_str("c2");
            for _ in 3..=n {
                s.push('c');
            }
        }
        "polyphenylene" => {
            s.push_str("c1cccc2");
            for _ in 1..n {
                s.push_str("c3ccccc3");
            }
        }
        "polynaphthylene" => {
            s.push_str("c1cccc2cc3");
            for _ in 1..n {
                s.push_str("c4cc5ccccc5cc4");
            }
            s.push_str("c3cc12");
            return Ok(s);
        }
        _ => {
            s.push_str("c1c");
            let mut opening = 2;
            for _ in 1..n {
                s.push_str("ccc");
                s.push_str(&ring_closure(opening));
                opening += 1;
            }
            s.push_str("cccc");
            opening -= 1;
            for _ in 2..n {
                s.push('c');
                s.push_str(&ring_closure(opening));
                opening -= 1;
            }
        }
    }
    s.push_str("c12");
    Ok(s)
}

// ---------------------------------------------------------------- suffix oddities

pub(super) fn detect_alkane_bridges(tree: &mut Tree, group: NodeId) -> Result {
    if attr_is(tree, group, "subType", "alkaneStem")
        && let Some(unsaturator) = tree.next_sibling(group)
        && tree.name(unsaturator) == "unsaturator"
        && let Some(o) = tree.next_sibling_ignoring(group, &["unsaturator"])
        && tree.name(o) == "bridgeFormingO"
    {
        tree.set_name(group, "fusedRingBridge");
        let smiles = format!("-{}-", value_attr(tree, group)?);
        tree.set_attr(group, "value", smiles);
        tree.detach(o);
        tree.detach(unsaturator);
    }
    Ok(())
}

pub(super) fn process_phane_skeleton(tree: &mut Tree, group: NodeId) -> Result {
    if !attr_is(tree, group, "subType", "phane") {
        return Ok(());
    }
    let count = tree
        .previous_sibling(group)
        .filter(|&m| tree.name(m) == "multiplier");
    let Some(count) = count else {
        return fail("Expected a multiplier before phane");
    };
    let nodes = number(tree, count)?;
    let cyclic = name_of(tree, tree.previous_sibling(count)) == "cyclo";
    if nodes < 2 || (nodes < 3 && cyclic) {
        return fail("Phane skeleton has too few nodes");
    }
    let smiles = repeat("C", nodes)?;
    tree.set_attr(group, "value", smiles);
    tree.detach(count);
    Ok(())
}

pub(super) fn process_rings(tree: &mut Tree, group: NodeId) -> Result {
    let Some(previous) = tree.previous_sibling_ignoring(group, &["locant"]) else {
        return Ok(());
    };
    match tree.name(previous) {
        "spiro" => process_spiro(tree, group, previous),
        "vonBaeyer" => process_von_baeyer(tree, group, previous),
        "cyclo" => process_cyclised_chain(tree, group, previous),
        _ => Ok(()),
    }
}

pub(super) struct SpiroBridge {
    length: i64,
    locant: Option<i64>,
    superscripted: bool,
}

pub(super) fn spiro_bridges(text: &str) -> Result<Vec<SpiroBridge>> {
    // Cut off `spiro-[` or `spiro[` and the closing bracket.
    let start = if text.find('-') == Some(5) { 7 } else { 6 };
    let end = some(text.len().checked_sub(1))?;
    let mut bridges = Vec::new();
    for descriptor in split_on(comma_or_dot(), slice(text, start, end)?) {
        let parts = split_on(non_digit(), descriptor);
        let bridge = if parts.len() > 1 {
            SpiroBridge {
                length: int(parts[0])?,
                locant: Some(int(&parts[1..].concat())?),
                superscripted: true,
            }
        } else if descriptor.starts_with('0') && descriptor.len() > 1 {
            SpiroBridge {
                length: 0,
                locant: Some(int(&descriptor[1..])?),
                superscripted: false,
            }
        } else {
            SpiroBridge {
                length: int(descriptor)?,
                locant: None,
                superscripted: false,
            }
        };
        bridges.push(bridge);
    }
    Ok(bridges)
}

/// The position after the `locant`th carbon of `smiles`.
pub(super) fn ring_opening_position(smiles: &str, locant: i64) -> Result<usize> {
    let position = smiles
        .match_indices('C')
        .nth(some(usize::try_from(locant - 1).ok())?);
    match position {
        Some((at, _)) => Ok(at + 1),
        None => fail("Unable to find atom indicated by superscript in spiro descriptor"),
    }
}

pub(super) fn process_spiro(tree: &mut Tree, chain: NodeId, spiro: NodeId) -> Result {
    let value = tree.value(spiro);
    let mut bridges = spiro_bridges(without_dash(&value))?;
    let spiros = take_spiro_multiplier(tree, spiro)?;
    let superscripts = bridges.iter().any(|b| b.superscripted);
    let mut carbons: i64 = bridges.iter().map(|b| b.length).sum::<i64>() + spiros;
    let expected = some(tree.attr(chain, "value"))?.len() as i64;
    if carbons != expected {
        if carbons > expected && bridges.len() > 2 && !superscripts {
            let inferred = split_run_together_locants(&mut bridges)?;
            if inferred + spiros == expected {
                carbons = expected;
            }
        }
        if carbons != expected {
            return fail("Disagreement between spiro descriptor and chain length");
        }
    }
    let first = some(bridges.first())?;
    let mut opened = 1i64;
    let mut index = 2i64;
    let mut smiles = format!("C0{}10(", repeat("C", first.length)?);
    for bridge in &bridges[1..] {
        if smiles.len() > MAX_GENERATED {
            return fail("The structure is too large");
        }
        let chain = repeat("C", bridge.length)?;
        if let Some(locant) = bridge.locant {
            let mut at = ring_opening_position(&smiles, locant)?;
            let bytes = smiles.as_bytes();
            let mut label = (*some(bytes.get(at))? as char).to_string();
            at += 1;
            if label == "%" {
                while bytes.get(at).is_some_and(u8::is_ascii_digit) {
                    label.push(bytes[at] as char);
                    at += 1;
                }
                some(bytes.get(at))?;
            }
            if smiles[at..].contains(&format!("C{label}")) {
                smiles.insert_str(at, &ring_closure(index));
                smiles.push_str(&format!("({chain}{})", ring_closure(index)));
                index += 1;
            } else {
                smiles.push_str(&format!("{chain}{label})"));
            }
        } else if opened >= spiros {
            index -= 1;
            smiles.push_str(&format!("{chain}{})", ring_closure(index)));
        } else {
            smiles.push_str(&format!("{chain}C{}(", ring_closure(index)));
            index += 1;
            opened += 1;
        }
    }
    make_ring(tree, chain, smiles);
    tree.detach(spiro);
    Ok(())
}
fn take_spiro_multiplier(tree: &mut Tree, spiro: NodeId) -> Result<i64> {
    let mut spiros = 1i64;
    if let Some(m) = tree.previous_sibling(spiro)
        && tree.name(m) == "multiplier"
        && attr_is(tree, m, "type", "basic")
    {
        spiros = number(tree, m)?;
        tree.detach(m);
    }
    Ok(spiros)
}
/// Reads bridge lengths such as `26` as length 2 with superscript locant 6,
/// returning the total length.
fn split_run_together_locants(bridges: &mut [SpiroBridge]) -> Result<i64> {
    let mut inferred = 0;
    for (i, bridge) in bridges.iter_mut().enumerate() {
        let mut length = bridge.length;
        if i > 1 && length >= 11 {
            let digits = length.to_string();
            length = int(&digits[..1])?;
            let locant = int(&digits[1..])?;
            if locant > 0 {
                *bridge = SpiroBridge {
                    length,
                    locant: Some(locant),
                    superscripted: false,
                };
            }
        }
        inferred += length;
    }
    Ok(inferred)
}

/// Turn a chain group into a ring with the given SMILES.
pub(super) fn make_ring(tree: &mut Tree, chain: NodeId, smiles: String) {
    tree.set_attr(chain, "value", smiles);
    tree.set_attr(chain, "type", "ring");
    tree.remove_attr(chain, "usableAsAJoiner");
}

pub(super) struct Bridge {
    length: i64,
    /// Attachment positions and ring closure labels of a secondary bridge.
    ends: Option<[(i64, i64); 2]>,
}

/// The atoms of the SMILES of an unbranched chain.
pub(super) fn chain_atoms(smiles: &str) -> Result<VecDeque<String>> {
    let bytes = smiles.as_bytes();
    let mut atoms = std::collections::VecDeque::new();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'[' {
            if *some(bytes.get(i + 2))? == b']' {
                atoms.push_back(format!("[{}]", bytes[i + 1] as char));
                i += 2;
            } else {
                let second = *some(bytes.get(i + 2))?;
                atoms.push_back(format!("[{}{}]", bytes[i + 1] as char, second as char));
                i += 3;
            }
        } else {
            atoms.push_back((bytes[i] as char).to_string());
        }
        i += 1;
    }
    Ok(atoms)
}

pub(super) fn von_baeyer_bridges(text: &str, chain_length: i64) -> Result<Vec<Bridge>> {
    // Cut off `cyclo-[` or `cyclo[` and the closing bracket.
    let start = if text.find('-') == Some(5) { 7 } else { 6 };
    let end = some(text.len().checked_sub(1))?;
    let descriptors = split_on(comma_or_dot(), slice(text, start, end)?);
    let mut bridges = Vec::new();
    let mut label = 3i64;
    let mut i = 0;
    while i < descriptors.len() {
        let descriptor = descriptors[i];
        if i > 2 {
            // A secondary bridge, with the positions it joins.
            i += 1;
            let second = non_digit()
                .replace_all(some(descriptors.get(i))?, "")
                .into_owned();
            let parts = split_on(non_digit(), descriptor);
            let (length, first) = if parts.len() == 1 {
                let chars: Vec<char> = descriptor.chars().collect();
                let digit = |c: char| c.to_digit(36).map_or(-1, i64::from);
                match chars.as_slice() {
                    [a, b] => (digit(*a), b.to_string()),
                    [a, b, c] => (digit(*a), format!("{b}{c}")),
                    [a, b, c, d] => (int(&format!("{a}{b}"))?, format!("{c}{d}")),
                    _ => return fail("Unsupported Von Baeyer locant description"),
                }
            } else {
                (int(parts[0])?, some(parts.get(1))?.to_string())
            };
            let mut a = int(&first)?;
            let mut b = int(&second)?;
            if a > chain_length || b > chain_length {
                return fail("Indicated bridge position is not on chain");
            }
            // Bridges are built from the higher position to the lower.
            if b > a {
                std::mem::swap(&mut a, &mut b);
            }
            let larger = label;
            label += 1;
            let smaller = if length == 0 { larger } else { label };
            label += 1;
            bridges.push(Bridge {
                length,
                ends: Some([(a, larger), (b, smaller)]),
            });
        } else {
            bridges.push(Bridge {
                length: int(descriptor)?,
                ends: None,
            });
        }
        i += 1;
    }
    Ok(bridges)
}

pub(super) fn process_von_baeyer(tree: &mut Tree, chain: NodeId, bracket: NodeId) -> Result {
    let value = tree.value(bracket);
    let multiplier = some(tree.previous_sibling(bracket))?;
    let rings = number(tree, multiplier)?;
    tree.detach(multiplier);
    let mut atoms = chain_atoms(some(tree.attr(chain, "value"))?)?;
    let chain_length = atoms.len() as i64;
    let bridges = von_baeyer_bridges(without_dash(&value), chain_length)?;
    if bridges.iter().map(|b| b.length).sum::<i64>() + 2 != chain_length {
        return fail("Disagreement between lengths of bridges and alkyl chain length");
    }
    if rings + 1 != bridges.len() as i64 {
        return fail("Disagreement between number of rings and number of bridges");
    }
    let mut locations: HashMap<i64, Vec<i64>> = Default::default();
    for bridge in &bridges {
        if let Some(ends) = bridge.ends {
            for (position, label) in ends {
                locations.entry(position).or_default().push(label);
            }
        }
    }
    let take = |atoms: &mut VecDeque<String>| some(atoms.pop_front());

    let mut smiles = String::new();
    let mut atom = 1i64;
    for (at, bridge) in bridges.iter().take(3).enumerate() {
        if at == 0 {
            smiles.push_str(&take(&mut atoms)?);
            smiles.push('1');
            closures(&mut smiles, &locations, atom);
            smiles.push('(');
        }
        for _ in 0..bridge.length {
            atom += 1;
            smiles.push_str(&take(&mut atoms)?);
            closures(&mut smiles, &locations, atom);
        }
        match at {
            0 => {
                atom += 1;
                smiles.push_str(&take(&mut atoms)?);
                smiles.push('2');
                closures(&mut smiles, &locations, atom);
            }
            1 => smiles.push_str("1)"),
            _ => smiles.push('2'),
        }
    }
    add_secondary_bridges(&mut smiles, &bridges, &mut atoms, atom, &locations)?;
    make_ring(tree, chain, smiles);
    tree.detach(bracket);
    Ok(())
}
/// Closes the ring closure labels of the bridges that end at `atom`.
fn closures(smiles: &mut String, locations: &HashMap<i64, Vec<i64>>, atom: i64) {
    for &label in locations.get(&atom).into_iter().flatten() {
        smiles.push_str(&ring_closure(label));
    }
}
/// Writes the bridges after the first three, those on already written atoms
/// first.
fn add_secondary_bridges(
    smiles: &mut String,
    bridges: &[Bridge],
    atoms: &mut VecDeque<String>,
    mut atom: i64,
    locations: &HashMap<i64, Vec<i64>>,
) -> Result {
    let mut secondary: Vec<(i64, i64, i64, [i64; 2])> = bridges
        .iter()
        .filter_map(|b| match b.ends {
            Some([(a, first), (c, second)]) if b.length != 0 => {
                Some((a, c, b.length, [first, second]))
            }
            _ => None,
        })
        .collect();
    secondary.sort_by_key(|y| std::cmp::Reverse((y.0, y.1, y.2)));
    while !secondary.is_empty() {
        let mut dependent = Vec::new();
        for &(larger, smaller, length, labels) in &secondary {
            if larger > atom {
                dependent.push((larger, smaller, length, labels));
                continue;
            }
            smiles.push('.');
            for i in 0..length {
                atom += 1;
                smiles.push_str(&some(atoms.pop_front())?);
                if i == 0 {
                    smiles.push_str(&ring_closure(labels[0]));
                }
                closures(smiles, locations, atom);
            }
            smiles.push_str(&ring_closure(labels[1]));
        }
        if !dependent.is_empty() && dependent.len() == secondary.len() {
            return fail("Unable to resolve all dependent bridges");
        }
        secondary = dependent;
    }
    Ok(())
}

pub(super) fn process_cyclised_chain(tree: &mut Tree, chain: NodeId, cyclo: NodeId) -> Result {
    let mut smiles = value_attr(tree, chain)?;
    let atoms = smiles
        .bytes()
        .filter(|&c| c.is_ascii_uppercase() && c != b'H')
        .count();
    if atoms < 3 {
        return fail("Heteroatom chain too small to create a ring");
    }
    smiles.push('1');
    let at = if smiles.starts_with('[') {
        some(smiles.find(']'))? + 1
    } else if smiles.as_bytes()[1].is_ascii_lowercase() {
        2
    } else {
        1
    };
    smiles.insert(at, '1');
    // Six membered rings have ortho/meta/para positions.
    if atoms == 6 {
        tree.set_attr(chain, "labels", "1/2,ortho/3,meta/4,para/5/6");
    }
    make_ring(tree, chain, smiles);
    tree.detach(cyclo);
    Ok(())
}

// ---------------------------------------------------------------- group oddities

const YLENEDIOXY: [(&str, &str, &str); 2] =
    [("methylen", "C(O)O", "2,3"), ("ethylen", "C(O)CO", "2,4")];

/// `methylenedioxy` and `ethylenedioxy` are one bridging group.
pub(super) fn join_alkylenedioxy(tree: &mut Tree, group: NodeId, value: &str) -> Result {
    let parent = some(tree.parent(group))?;
    let Some(next) = tree.next_sibling(parent) else {
        return Ok(());
    };
    if tree.name(next) != "substituent" || tree.next_sibling(group).is_some() {
        return Ok(());
    }
    let children = tree.children(next).to_vec();
    if children.len() < 2 || tree.value(children[0]) != "di" || tree.value(children[1]) != "oxy" {
        return Ok(());
    }
    let Some(&(_, smiles, out_ids)) = YLENEDIOXY.iter().find(|(stem, ..)| value.starts_with(stem))
    else {
        return Ok(());
    };
    tree.set_value(group, format!("{value}dioxy"));
    tree.set_attr(group, "value", smiles);
    tree.set_attr(group, "outIDs", out_ids);
    tree.set_attr(group, "subType", "epoxyLike");
    tree.set_attr(group, "labels", "none");
    tree.detach(next);
    for &child in children[2..].iter().rev() {
        tree.detach(child);
        tree.insert_after(group, child);
    }
    Ok(())
}

pub(super) fn parent_word_rule(tree: &Tree, mut id: NodeId) -> Result<NodeId> {
    loop {
        id = some(tree.parent(id))?;
        if tree.name(id) == "wordRule" {
            return Ok(id);
        }
    }
}

/// `diethylene glycol`, `triethylenetetramine`, `dipropylene glycol`.
pub(super) fn expand_polyalkylene(tree: &mut Tree, group: NodeId, value: &str) -> Result {
    let previous = tree
        .previous_sibling(group)
        .filter(|&m| tree.name(m) == "multiplier");
    let ethylene = value.starts_with("ethylen");
    let Some(previous) = previous else {
        if ethylene {
            join_alkylenedioxy(tree, group, value)?;
        }
        return Ok(());
    };
    let count = number(tree, previous)?;
    if count > 10_000 {
        return fail("The structure is too large");
    }
    let parent = some(tree.parent(group))?;
    let root = tree.next_sibling(parent);
    match root {
        None => {
            let rule = parent_word_rule(tree, group)?;
            if !attr_is(tree, rule, "wordRule", "glycol") {
                return Ok(());
            }
            if ethylene {
                let smiles = format!("CC{}", repeat("OCC", count - 1)?);
                tree.set_attr(group, "outIDs", format!("1,{}", 3 * (count - 1) + 2));
                tree.set_attr(group, "value", smiles);
                tree.set_attr(group, "labels", "numeric");
            } else {
                let smiles = format!("CCC{}", repeat("OC(C)C", count - 1)?);
                tree.set_attr(group, "outIDs", format!("2,{}", 4 * (count - 1) + 3));
                tree.set_attr(group, "value", smiles);
                tree.set_attr(group, "labels", "none");
            }
            tree.detach(previous);
        }
        Some(root) if ethylene && tree.name(root) == "root" => {
            let &[multiplier, amine] = tree.children(root) else {
                return Ok(());
            };
            if tree.name(multiplier) == "multiplier"
                && matches!(tree.value(amine).as_str(), "amine" | "amin")
            {
                if number(tree, multiplier)? != count + 1 {
                    return fail("Invalid polyethylene amine");
                }
                let smiles = format!("{}N", repeat("NCC", count)?);
                tree.remove_attr(group, "outIDs");
                tree.set_attr(group, "value", smiles);
                tree.detach(previous);
                tree.detach(root);
                tree.set_name(parent, "root");
                tree.set_attr(group, "labels", "numeric");
            }
        }
        Some(_) => {}
    }
    Ok(())
}
