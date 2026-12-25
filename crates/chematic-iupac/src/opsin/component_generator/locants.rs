//! Locants, alkane stems, heteroatoms and indicated hydrogen.

use super::*;

// ---------------------------------------------------------------- ambiguities

pub(super) fn resolve_ambiguities(tree: &mut Tree, sub: NodeId) -> Result {
    check_multiplier_tokens(tree, sub)?;
    check_fusion_bracket_tokens(tree, sub)?;
    check_group_token(tree, sub)
}
fn check_multiplier_tokens(tree: &Tree, sub: NodeId) -> Result {
    for multiplier in tree.children_named(sub, "multiplier") {
        if !matches!(tree.attr(multiplier, "type"), Some("basic" | "VonBaeyer")) {
            continue;
        }
        let value = number(tree, multiplier)?;
        let next = tree.next_sibling(multiplier);
        if value >= 3
            && let Some(next) = next
            && tree.name(next) == "alkaneStemComponent"
        {
            let length = number(tree, next)?;
            if length >= 10 && length > value {
                let locant = tree.previous_sibling(multiplier).is_some_and(|l| {
                    tree.name(l) == "locant" && locant_count(tree, l) as i64 == value
                });
                if !locant {
                    return fail("Should not have been lexed as two tokens");
                }
            }
        }
        if value >= 4
            && let Some(next) = next
            && tree.name(next) == "hydrocarbonFusedRingSystem"
            && tree.value(next) == "phen"
            && !attr_is(tree, next, "subsequentUnsemanticToken", "e")
            && tree
                .next_sibling(next)
                .is_some_and(|s| tree.name(s) == "suffix")
            && !tree
                .previous_sibling(multiplier)
                .is_some_and(|l| tree.name(l) == "locant" && locant_count(tree, l) == 1)
        {
            return fail("Should not have been lexed as one token");
        }
        if value > 4
            && !tree.value(multiplier).ends_with('a')
            && next.is_some_and(|n| {
                tree.name(n) == "group" && inline_suffix_group().is_match(&tree.value(n))
            })
        {
            return fail("Should have been lexed as [alkane stem, inline suffix]");
        }
    }
    Ok(())
}
fn check_fusion_bracket_tokens(tree: &Tree, sub: NodeId) -> Result {
    for fusion in tree.children_named(sub, "fusion") {
        let text = tree.value(fusion);
        if !fusion_numbers().is_match(&text) {
            continue;
        }
        let Some(ring) = tree.next_sibling_ignoring(fusion, &["multiplier", "heteroatom"]) else {
            continue;
        };
        if !attr_is(tree, ring, "subType", "hantzschWidman") {
            continue;
        }
        let mut heteroatoms = 0i64;
        let mut multiplier = 1i64;
        let mut current = tree.next_sibling(fusion);
        while let Some(el) = current
            && tree.name(el) != "group"
        {
            if tree.name(el) == "heteroatom" {
                heteroatoms += multiplier;
                multiplier = 1;
            } else if tree.name(el) == "multiplier" {
                multiplier = number(tree, el)?;
            }
            current = tree.next_sibling(el);
        }
        let locants = java_split(unbracketed(&text)?, ',');
        if locants.len() as i64 == heteroatoms {
            let size = some(tree.attr(ring, "value"))?.len() as i64 - 2;
            let mut outside = false;
            for locant in locants {
                outside |= int(locant)? > size;
            }
            if !outside {
                return fail("This fusion bracket is more likely the locants of a HW ring");
            }
        }
    }
    Ok(())
}
fn check_group_token(tree: &Tree, sub: NodeId) -> Result {
    if let Some(group) = tree.first_child_named(sub, "group") {
        let value = tree.value(group);
        if value == "then" {
            if let Some(before) = tree.previous_token(group)
                && tree.name(before) == "suffix"
                && tree.attr(before, "subsequentUnsemanticToken").is_none()
                && matches!(tree.value(before).as_str(), "ylidene" | "ylidyne")
            {
                return fail("Group should be ethenyl, not thenyl");
            }
        } else if value == "non" && attr_is(tree, group, "subType", "alkaneStem") {
            let next = tree.next_sibling(group);
            if let Some(replacement) = tree.previous_sibling(group)
                && tree.name(replacement) == "heteroatom"
                && matches!(tree.value(replacement).as_str(), "inda" | "chroma")
                && tree
                    .attr(replacement, "subsequentUnsemanticToken")
                    .is_none()
                && name_of(tree, next) != "unsaturator"
            {
                return fail("Should be interpreted as a ring ketone");
            }
        }
    }
    Ok(())
}

// ---------------------------------------------------------------- locants

pub(super) fn process_locants(tree: &mut Tree, sub: NodeId) -> Result {
    for el in tree.children(sub).to_vec() {
        match tree.name(el) {
            "locant" => process_locant(tree, el)?,
            "colonOrSemiColonDelimitedLocant" => {
                let value = tree.value(el);
                let mut updated = String::new();
                let mut part = String::new();
                for ch in without_dash(&value).chars() {
                    if matches!(ch, ',' | ':' | ';') {
                        updated.push_str(&standardize_locant(&part)?);
                        part.clear();
                        updated.push(ch);
                    } else {
                        part.push(ch);
                    }
                }
                updated.push_str(&standardize_locant(&part)?);
                tree.set_value(el, updated);
            }
            _ => {}
        }
    }
    Ok(())
}

pub(super) fn process_locant(tree: &mut Tree, locant: NodeId) -> Result {
    let value = tree.value(locant);
    let mut locants = split_into_locants(without_dash(&value));
    for slot in &mut locants {
        let mut text = slot.clone();
        let last = *some(text.as_bytes().last())?;
        if matches!(last, b')' | b']' | b'}') {
            let end = text.len() - 1;
            let Some(start) = text.as_bytes()[..end]
                .iter()
                .rposition(|&c| matches!(c, b'(' | b'[' | b'{'))
            else {
                return fail("Malformed locant text");
            };
            let bracketed = slice(&text, start + 1, end)?.to_string();
            if added_hydrogen_bracket().is_match(&bracketed) {
                text = without_dash(slice(&text, 0, start)?).to_string();
                for hydrogen in java_split(&bracketed, ',') {
                    let at = some(hydrogen.len().checked_sub(1))?;
                    let hydrogen = fix_locant_capitalisation(slice(hydrogen, 0, at)?);
                    let el = element(tree, "addedHydrogen", "", &[("locant", &hydrogen)]);
                    tree.insert_before(locant, el);
                }
                tree.add_attr(locant, "type", "addedHydrogenLocant");
            } else if rs_bracket().is_match(&bracketed) {
                text = without_dash(slice(&text, 0, start)?).to_string();
                let rs: String = bracketed
                    .chars()
                    .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
                    .collect();
                let stereo = format!("({}{rs})", standardize_locant(&text)?);
                let el = element(
                    tree,
                    "stereoChemistry",
                    &stereo,
                    &[("type", "stereochemistryBracket")],
                );
                tree.insert_before(locant, el);
            }
        }
        *slot = standardize_locant(&text)?;
    }
    tree.set_value(locant, locants.join(","));
    if tree.next_sibling(locant).is_none() {
        return fail("Nothing after locant tag");
    }
    if locants.len() == 1 {
        convert_to_element_style_locant(tree, locant)?;
    }
    Ok(())
}

pub(super) fn standardize_locant(text: &str) -> Result<String> {
    let mut locant = text.to_string();
    if locant.contains('-')
        && let Some(m) = iupac2004_element_locant().captures(&locant)
    {
        locant = format!("{}{}{}", &m[2], &m[1], &m[3]);
    }
    locant = standardize_prime_position(&locant);
    if some(locant.chars().next())?.is_alphabetic() {
        if let Some(m) = superscripted_locant().captures(&locant) {
            let end = some(m.get(0))?.end();
            locant = format!("{}{}{}", &m[1], &m[2], &locant[end..]);
        }
        if locant.len() >= 3 {
            locant = greek()
                .replace_all(&locant, |m: &regex_lite::Captures<'_>| {
                    m[0].to_ascii_lowercase()
                })
                .into_owned();
        }
    }
    Ok(fix_locant_capitalisation(&locant))
}

pub(super) fn standardize_prime_position(locant: &str) -> String {
    if locant.contains('\'')
        && let Some(m) = numeric_letter_prime().captures(locant)
    {
        return format!("{}{}{}", &m[1], &m[3], &m[2]);
    }
    locant.to_string()
}

pub(super) fn is_element_symbol(text: &str) -> bool {
    element_symbol()
        .find(text)
        .is_some_and(|m| m.start() == 0 && m.end() == text.len())
}

/// `N,N-di` style: an element symbol after a multiplier joins its locants.
pub(super) fn convert_to_element_style_locant(tree: &mut Tree, locant: NodeId) -> Result {
    let symbol = tree.value(locant);
    if !is_element_symbol(&symbol) {
        return Ok(());
    }
    let Some(multiplier) = tree.previous_sibling(locant) else {
        return Ok(());
    };
    if tree.name(multiplier) != "multiplier" {
        return Ok(());
    }
    let value = number(tree, multiplier)?;
    if let Some(other) = tree.previous_sibling(multiplier) {
        let text = tree.value(other);
        let values = java_split(&text, ',');
        if values.len() as i64 == value {
            let joined: Vec<String> = values.iter().map(|v| format!("{symbol}{v}")).collect();
            tree.set_value(other, joined.join(","));
            tree.detach(locant);
        }
    } else {
        if value > 100 {
            return fail("The structure is too large");
        }
        let count = value.max(1);
        let locants: Vec<String> = (0..count)
            .map(|i| format!("{symbol}{}", "'".repeat(i as usize)))
            .collect();
        let el = tree.create("locant", locants.join(","));
        tree.insert_before(multiplier, el);
        tree.detach(locant);
    }
    Ok(())
}

pub(super) fn split_into_locants(text: &str) -> Vec<String> {
    let mut locants = Vec::new();
    let mut in_bracket = false;
    let mut start = 0;
    for (i, c) in text.bytes().enumerate() {
        match c {
            b',' if !in_bracket => {
                locants.push(text[start..i].to_string());
                start = i + 1;
            }
            b'(' | b'[' | b'{' => in_bracket = true,
            b')' | b']' | b'}' => in_bracket = false,
            _ => {}
        }
    }
    locants.push(text[start..].to_string());
    locants
}

pub(super) fn convert_ortho_meta_para(tree: &mut Tree, sub: NodeId) -> Result {
    for locant in tree.children_named(sub, "orthoMetaPara") {
        let text = tree.value(locant);
        let word = match some(text.bytes().next())?.to_ascii_lowercase() {
            b'o' => "ortho",
            b'm' => "meta",
            b'p' => "para",
            _ => return fail("Not ortho, meta or para"),
        };
        tree.set_name(locant, "locant");
        tree.add_attr(locant, "type", "orthoMetaPara");
        if is_two_locants(tree, locant)? {
            tree.set_value(locant, format!("1,{word}"));
        } else {
            tree.set_value(locant, word);
        }
    }
    Ok(())
}

pub(super) fn is_two_locants(tree: &Tree, locant: NodeId) -> Result<bool> {
    let Some(after) = tree.next_sibling(locant) else {
        return Ok(false);
    };
    let name = tree.name(after);
    if name == "multiplier" && attr_is(tree, after, "value", "2") {
        return Ok(true);
    }
    if tree
        .attr(after, "outIDs")
        .is_some_and(|ids| java_split(ids, ',').len() > 1)
    {
        return Ok(true);
    }
    if name == "group"
        && let Some(multiplier) = tree.next_sibling(after)
        && tree.name(multiplier) == "multiplier"
        && attr_is(tree, multiplier, "value", "2")
    {
        let suffix = some(tree.next_sibling_ignoring(multiplier, &["infix", "suffixPrefix"]))?;
        return Ok(tree.name(suffix) == "suffix");
    }
    Ok(false)
}

// ---------------------------------------------------------------- chains

pub(super) fn form_alkane_stems(tree: &mut Tree, sub: NodeId) -> Result {
    let components = tree.children_named(sub, "alkaneStemComponent");
    let mut at = 0;
    while at < components.len() {
        let mut component = components[at];
        at += 1;
        let mut length = number(tree, component)?;
        let mut name = tree.value(component);
        while at < components.len() && tree.next_sibling(component) == Some(components[at]) {
            tree.detach(component);
            component = components[at];
            at += 1;
            length = length.saturating_add(number(tree, component)?);
            name.push_str(&tree.value(component));
        }
        let smiles = repeat("C", length)?;
        let stem = element(
            tree,
            "group",
            &name,
            &[
                ("type", "chain"),
                ("subType", "alkaneStem"),
                ("value", &smiles),
                ("usableAsAJoiner", "yes"),
                ("labels", "numeric"),
            ],
        );
        tree.insert_after(component, stem);
        tree.detach(component);
    }
    Ok(())
}

pub(super) fn process_alkane_stem_modifiers(tree: &mut Tree, sub: NodeId) -> Result {
    for modifier in tree.children_named(sub, "alkaneStemModifier") {
        let alkane = tree.next_sibling(modifier);
        let text = tree.value(modifier);
        let kind = match tree.attr(modifier, "value") {
            Some(kind) => kind.to_string(),
            None => match text.as_str() {
                "n-" => "normal".to_string(),
                "i-" => "iso".to_string(),
                "s-" => "sec".to_string(),
                _ => return fail("Unrecognised alkaneStem modifier"),
            },
        };
        tree.detach(modifier);
        let alkane = some(alkane)?;
        let is_amyl = attr_is(tree, alkane, "subType", "amyl");
        if !is_amyl
            && !(attr_is(tree, alkane, "type", "chain")
                && attr_is(tree, alkane, "subType", "alkaneStem"))
        {
            return fail("AlkaneStem not found after alkaneStemModifier");
        }
        let old = value_attr(tree, alkane)?;
        let length = if is_amyl { 5 } else { old.len() as i64 };
        let has_suffix = is_amyl || tree.first_child_named(sub, "suffix").is_some();
        if kind == "normal" {
            if (length == 1 || length == 2) && text == "n-" {
                let locant = tree.create("locant", "N");
                tree.insert_before(alkane, locant);
            }
            continue;
        }
        let (mut smiles, labels) = modified_stem(&kind, length, has_suffix)?;
        if is_amyl {
            smiles = format!("{}{smiles}", slice(&old, 0, 1)?);
        }
        tree.set_attr(alkane, "value", smiles);
        tree.set_attr(alkane, "labels", labels);
        tree.remove_attr(alkane, "usableAsAJoiner");
    }
    Ok(())
}
/// SMILES and locant labels of an alkane stem of `length` carbons that is
/// modified as `kind` says.
fn modified_stem(kind: &str, length: i64, has_suffix: bool) -> Result<(String, String)> {
    let mut labels = "none".to_string();
    let smiles = match kind {
        "tert" => {
            if !(4..=8).contains(&length) {
                return fail("tert cannot be used with this chain length");
            }
            if length == 8 {
                "C(C)(C)CC(C)(C)C".to_string()
            } else {
                format!("C(C)(C)C{}", repeat("C", length - 4)?)
            }
        }
        "iso" => {
            if length < 3 || ((length == 3 || length == 8) && !has_suffix && length == 3) {
                return fail("iso cannot be used with this chain");
            }
            if length == 8 && !has_suffix {
                "C(C)(C)CC(C)(C)C".to_string()
            } else {
                let mut numbers = String::new();
                for c in 1..=length - 2 {
                    numbers.push_str(&format!("{c}/"));
                }
                numbers.push('/');
                labels = numbers;
                format!("{}C(C)C", repeat("C", length - 3)?)
            }
        }
        "sec" => {
            if length < 3 || !has_suffix {
                return fail("sec cannot be used with this chain");
            }
            format!("C(C)C{}", repeat("C", length - 3)?)
        }
        "neo" => {
            if length < 5 {
                return fail("ChainLength too small for neo modifier");
            }
            format!("{}CC(C)(C)C", repeat("C", length - 5)?)
        }
        _ => return fail("Unrecognised alkaneStem modifier"),
    };
    Ok((smiles, labels))
}

pub(super) fn process_heterogeneous_hydrides(tree: &mut Tree, sub: NodeId) -> Result {
    let mut multipliers = tree.children_named(sub, "multiplier");
    let mut i = 0;
    while i < multipliers.len() {
        let m = multipliers[i];
        i += 1;
        if some(tree.attr(m, "type"))? == "group" {
            continue;
        }
        let multiplied = some(tree.next_sibling(m))?;
        if tree.name(multiplied) != "group" || !attr_is(tree, multiplied, "subType", "heteroStem") {
            continue;
        }
        let count = number(tree, m)?;
        let previous = tree.previous_sibling(m);
        if let Some(locant) = previous
            && tree.name(locant) == "locant"
            && count == locant_count(tree, locant) as i64
            && let Some(suffix) = tree.next_sibling_named(multiplied, "suffix")
            && attr_is(tree, suffix, "type", "inline")
            && name_of(tree, tree.previous_sibling(suffix)) != "multiplier"
        {
            continue;
        }
        let heteroatom = value_attr(tree, multiplied)?;
        if heteroatom == "B"
            && previous.is_none()
            && tree
                .next_sibling(multiplied)
                .is_some_and(|u| tree.name(u) == "unsaturator" && attr_is(tree, u, "value", "1"))
        {
            return fail("Polyboranes are not currently supported");
        }
        let smiles = repeat(&heteroatom, count)?;
        tree.set_attr(multiplied, "value", smiles);
        tree.detach(m);
        i -= 1;
        multipliers.remove(i);
    }
    for m in multipliers {
        join_alternating_heteroatoms(tree, m)?;
    }
    Ok(())
}
/// `disiloxane` and the like: a multiplied pair of heteroatoms before an
/// unsaturator is a chain of alternating atoms.
fn join_alternating_heteroatoms(tree: &mut Tree, m: NodeId) -> Result {
    if some(tree.attr(m, "type"))? == "group" {
        return Ok(());
    }
    let first = some(tree.next_sibling(m))?;
    if tree.name(first) != "heteroatom" {
        return Ok(());
    }
    let Some(second) = tree.next_sibling(first) else {
        return Ok(());
    };
    if tree.name(second) != "heteroatom" {
        return Ok(());
    }
    let Some(unsaturator) = tree.next_sibling_ignoring(second, &["locant", "multiplier"]) else {
        return Ok(());
    };
    if tree.name(unsaturator) == "unsaturator" {
        build_alternating_chain(tree, unsaturator, [m, first, second])?;
    } else if tree.value(unsaturator) == "an"
        && attr_is(tree, unsaturator, "subType", "hantzschWidman")
    {
        check_hydride_not_hw_ring(tree, [m, first, second])?;
    }
    Ok(())
}
fn build_alternating_chain(
    tree: &mut Tree,
    unsaturator: NodeId,
    [m, first, second]: [NodeId; 3],
) -> Result {
    let name = format!(
        "{}{}{}",
        tree.value(m),
        tree.value(first),
        tree.value(second)
    );
    let a = value_attr(tree, first)?;
    let b = value_attr(tree, second)?;
    if attr_is(tree, unsaturator, "value", "1") {
        check_ambiguity_with_hw_ring(&a, &b)?;
    }
    let count = number(tree, m)?;
    let ring = tree
        .previous_sibling(m)
        .is_some_and(|p| matches!(tree.name(p), "cyclo" | "vonBaeyer" | "spiro"));
    let smiles = if ring {
        repeat(&format!("{b}{a}"), count)?
    } else {
        format!("{}{a}", repeat(&format!("{a}{b}"), count - 1)?)
    };
    // Hydrogen counts follow from the standard valencies.
    let smiles = h_digit().replace_all(&smiles, "H?").into_owned();
    tree.detach(first);
    let group = element(
        tree,
        "group",
        &name,
        &[
            ("value", &smiles),
            ("labels", "numeric"),
            ("type", "chain"),
            ("subType", "heteroStem"),
        ],
    );
    if !ring {
        tree.add_attr(group, "usableAsAJoiner", "yes");
    }
    tree.insert_after(second, group);
    tree.detach(second);
    tree.detach(m);
    Ok(())
}
fn check_hydride_not_hw_ring(tree: &Tree, [m, first, second]: [NodeId; 3]) -> Result {
    let expected = number(tree, m)? + 1;
    let located = tree
        .previous_sibling(m)
        .is_some_and(|l| tree.name(l) == "locant" && expected == locant_count(tree, l) as i64);
    if !located {
        let a = value_attr(tree, first)?;
        let b = value_attr(tree, second)?;
        if hw_priority(first_element(&b)?)? > hw_priority(first_element(&a)?)? {
            return fail(
                "heterogeneous hydride with alternating atoms misparsed as a Hantzch-widman ring",
            );
        }
    }
    Ok(())
}

pub(super) fn check_ambiguity_with_hw_ring(first: &str, second: &str) -> Result {
    let a = first_element(first)?;
    let b = first_element(second)?;
    let group_14 = |e: &str| matches!(e, "Si" | "Ge" | "Sn" | "Pb");
    if hw_priority(a)? > hw_priority(b)?
        && matches!(b, "O" | "S" | "Se" | "Te" | "Bi" | "Hg")
        && !(group_14(a) || group_14(b))
    {
        return fail("Hantzch-widman ring misparsed as a heterogeneous hydride");
    }
    Ok(())
}

pub(super) fn process_indicated_hydrogens(tree: &mut Tree, sub: NodeId) -> Result {
    for group in tree.children_named(sub, "indicatedHydrogen") {
        let value = tree.value(group);
        let mut text = without_dash(&value);
        if !ends_with_ignore_case(text, "h") {
            text = unbracketed(text)?;
        }
        for hydrogen in java_split(text, ',') {
            if !ends_with_ignore_case(hydrogen, "h") {
                return fail("Malformed indicated hydrogen element");
            }
            let locant = fix_locant_capitalisation(slice(hydrogen, 0, hydrogen.len() - 1)?);
            let el = element(tree, "indicatedHydrogen", "", &[("locant", &locant)]);
            tree.insert_before(group, el);
        }
        tree.detach(group);
    }
    Ok(())
}
