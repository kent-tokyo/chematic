//! Stereodescriptors: splitting brackets and assigning locants.

use super::*;

// ---------------------------------------------------------------- stereochemistry

pub(super) fn process_stereochemistry(tree: &mut Tree, sub: NodeId) -> Result {
    let mut located_ez = Vec::new();
    for el in tree.children_named(sub, "stereoChemistry") {
        match some(tree.attr(el, "type"))? {
            "stereochemistryBracket" => process_stereo_bracket(tree, el)?,
            "cisOrTrans" => {
                assign_previous_locant(tree, el);
            }
            "EorZ" => {
                let value = tree.value(el).to_ascii_uppercase();
                tree.add_attr(el, "value", value);
                if assign_previous_locant(tree, el) {
                    located_ez.push(el);
                }
            }
            "endoExoSynAnti" => assign_endo_exo_locant(tree, el),
            "alphaOrBeta" => process_alpha_beta(tree, el)?,
            "relativeCisTrans" => process_relative_cis_trans(tree, el)?,
            "opticalRotation" => {
                let value = tree.value(el);
                if value.starts_with("(+/-)") || value.starts_with("(+-)") {
                    let new = element(tree, "stereoChemistry", &value, &[("type", "RAC")]);
                    tree.insert_before(el, new);
                }
            }
            _ => {}
        }
    }
    if !located_ez.is_empty() {
        duplicate_locants_before_ene(tree, &located_ez)?;
    }
    Ok(())
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Group {
    Abs,
    Rac,
    Rel,
}

impl Group {
    fn name(self) -> &'static str {
        match self {
            Group::Abs => "Abs",
            Group::Rac => "Rac",
            Group::Rel => "Rel",
        }
    }
}

pub(super) fn process_stereo_bracket(tree: &mut Tree, bracket: NodeId) -> Result {
    let value = tree.value(bracket);
    let mut text = value.as_str();
    let mut group = None;
    if starts_with_ignore_case(text, "rel-") {
        group = Some(Group::Rel);
        text = &text[4..];
    }
    text = without_dash(text);
    if let Some(m) = racemic().find(text) {
        text = &text[m.end()..];
        group = Some(Group::Rac);
    }
    let text = normalise_binary_brackets(text)?;
    let whole = |tree: &mut Tree, group: Option<Group>| {
        let kind = if group == Some(Group::Rac) {
            "RAC"
        } else {
            "REL"
        };
        let new = element(tree, "stereoChemistry", &value, &[("type", kind)]);
        tree.insert_before(bracket, new);
    };
    if text.is_empty() {
        if matches!(group, Some(Group::Rac | Group::Rel)) {
            whole(tree, group);
        }
    } else {
        let descriptors = split_stereo_descriptors(&text)?;
        let mut exclusive = false;
        if let [only] = descriptors.as_slice() {
            if only.eq_ignore_ascii_case("rel") {
                group = Some(Group::Rel);
                exclusive = true;
            } else if racemic().find(only).is_some_and(|m| m.end() == only.len()) {
                group = Some(Group::Rac);
                exclusive = true;
            }
        }
        if exclusive {
            whole(tree, group);
        } else {
            for descriptor in &descriptors {
                add_stereo_descriptor(tree, bracket, descriptor, group)?;
            }
        }
    }
    tree.detach(bracket);
    Ok(())
}

pub(super) fn add_stereo_descriptor(
    tree: &mut Tree,
    bracket: NodeId,
    descriptor: &str,
    group: Option<Group>,
) -> Result {
    let Some(m) = stereo_term().captures(descriptor) else {
        return fail(format!("Malformed stereochemistry element: {descriptor}"));
    };
    let el = tree.create("stereoChemistry", descriptor);
    let (locant, term) = (&m[1], &m[2]);
    if !locant.is_empty() {
        let locant = fix_locant_capitalisation(&standardize_prime_position(without_dash(locant)));
        tree.add_attr(el, "locant", locant);
    }
    tree.insert_before(bracket, el);
    if r_or_s().is_match(term) {
        tree.add_attr(el, "type", "RorS");
        let mut symbol = term.to_ascii_uppercase().replace('/', "");
        let mut local = group;
        let implied = match symbol.as_str() {
            "RS" | "SR" | "RANDS" | "SANDR" => Some(Group::Rac),
            "R*" | "S*" | "R^*" | "S^*" | "RORS" | "SORR" => Some(Group::Rel),
            _ => None,
        };
        if let Some(implied) = implied {
            local = local.or(Some(implied));
            symbol.truncate(1);
        }
        tree.add_attr(el, "value", symbol);
        tree.add_attr(el, "stereoGroup", local.unwrap_or(Group::Abs).name());
    } else if e_or_z().is_match(term) {
        tree.add_attr(el, "type", "EorZ");
        let mut symbol = term.to_ascii_uppercase();
        if matches!(symbol.as_str(), "EANDZ" | "EORZ" | "E*" | "Z*") {
            symbol = "EZ".to_string();
        }
        tree.add_attr(el, "value", symbol);
    } else if alpha_beta().is_match(term) {
        tree.add_attr(el, "type", "alphaOrBeta");
        let value = greek_letter(term)?;
        tree.add_attr(el, "value", value);
    } else if cis_trans().is_match(term) {
        tree.add_attr(el, "type", "cisOrTrans");
        tree.add_attr(el, "value", term.to_ascii_lowercase());
    } else if endo_exo().is_match(term) {
        tree.add_attr(el, "type", "endoExoSynAnti");
        tree.add_attr(el, "value", term.to_ascii_lowercase());
    } else if axial().is_match(term) {
        tree.add_attr(el, "type", "axial");
        tree.add_attr(el, "value", term);
        tree.add_attr(el, "stereoGroup", group.unwrap_or(Group::Abs).name());
    } else {
        return fail(format!("Malformed stereochemistry element: {descriptor}"));
    }
    Ok(())
}

pub(super) fn greek_letter(text: &str) -> Result<&'static str> {
    match text.bytes().next().map(|c| c.to_ascii_lowercase()) {
        Some(b'a') => Ok("alpha"),
        Some(b'b') => Ok("beta"),
        Some(b'x') => Ok("xi"),
        _ => fail("Malformed alpha/beta stereochemistry element"),
    }
}

/// `(RS)-and-(SR)` to one bracket.
pub(super) fn normalise_binary_brackets(input: &str) -> Result<String> {
    let unchanged = || Ok(input.to_string());
    if input.is_empty() {
        return unchanged();
    }
    let bytes = input.as_bytes();
    let len = bytes.len() - 1;
    let find = |from: usize, c: u8| {
        (from..len)
            .find(|&i| bytes[i] == c)
            .unwrap_or(len.max(from))
    };
    let mut i = find(1, b')');
    if i == len || len < 1 {
        return unchanged();
    }
    let first = &bytes[1..i];
    i += 1;
    if i < len && bytes[i] == b'-' {
        i += 1;
    }
    let rest = input.get(i..).unwrap_or("");
    let racemic = if starts_with_ignore_case(rest, "AND") {
        true
    } else if starts_with_ignore_case(rest, "OR") {
        false
    } else {
        return unchanged();
    };
    i = find(i, b'(');
    if i == len {
        return unchanged();
    }
    let mark = i + 1;
    i = find(i, b')');
    let second = some(bytes.get(mark..i))?;
    if first.len() != second.len() {
        return fail("Alternative stereochemistry brackets are different lengths");
    }
    let mut generated = String::from("(");
    for (&a, &b) in first.iter().zip(second) {
        generated.push(a as char);
        if a == b {
            continue;
        }
        if !matches!(a, b'R' | b'S' | b'r' | b's' | b'E' | b'Z') {
            return fail("Invalid combination of stereo brackets");
        }
        generated.push(if racemic { b as char } else { '*' });
    }
    generated.push(')');
    Ok(generated)
}

pub(super) fn split_stereo_descriptors(bracket: &str) -> Result<Vec<String>> {
    let mut descriptors = Vec::new();
    let mut current = String::new();
    let inner = bracket
        .len()
        .checked_sub(1)
        .and_then(|end| bracket.get(1..end))
        .unwrap_or("");
    for ch in inner.chars() {
        if ch == ',' || (ch == '-' && stereo_term().is_match(&current)) {
            descriptors.push(std::mem::take(&mut current));
        } else {
            current.push(ch);
        }
    }
    descriptors.push(current);
    Ok(descriptors)
}

/// Give a stereochemistry term the locant directly before it.
pub(super) fn assign_previous_locant(tree: &mut Tree, term: NodeId) -> bool {
    if let Some(locant) = tree.previous_token(term)
        && tree.name(locant) == "locant"
        && locant_count(tree, locant) == 1
    {
        let value = tree.value(locant);
        tree.add_attr(term, "locant", value);
        tree.detach(locant);
        return true;
    }
    false
}

pub(super) fn assign_endo_exo_locant(tree: &mut Tree, term: NodeId) {
    if let Some(locant) = tree.previous_token(term)
        && tree.name(locant) == "locant"
        && locant_count(tree, locant) == 1
    {
        let value = tree.value(locant);
        tree.add_attr(term, "locant", value);
        if let Some(group) = tree.next_sibling_named(term, "group")
            && (attr_is(tree, group, "subType", "cyclicUnsaturableHydrocarbon")
                || name_of(tree, tree.previous_sibling(group)) == "vonBaeyer")
        {
            tree.detach(locant);
        }
    }
}

pub(super) fn process_alpha_beta(tree: &mut Tree, term: NodeId) -> Result {
    let value = tree.value(term);
    let mut locants = Vec::new();
    let mut create_locants = false;
    for descriptor in java_split(without_dash(&value), ',') {
        let digits = descriptor.bytes().take_while(u8::is_ascii_digit).count();
        if digits == 0 {
            continue;
        }
        let locant = &descriptor[..digits];
        locants.push(locant.to_string());
        let rest: String = descriptor.chars().filter(|c| !c.is_ascii_digit()).collect();
        if alpha_beta().is_match(&rest) {
            let el = element(
                tree,
                "stereoChemistry",
                descriptor,
                &[("locant", locant), ("type", "alphaOrBeta")],
            );
            tree.insert_before(term, el);
            let letter = greek_letter(&rest)?;
            tree.add_attr(el, "value", letter);
        } else {
            create_locants = true;
        }
    }
    if !create_locants {
        create_locants = true;
        let mut current = term;
        while let Some(group) = tree.next_sibling_named(current, "group") {
            if tree.attr(group, "alphaBetaClockWiseAtomOrdering").is_some() {
                create_locants = false;
                break;
            }
            current = group;
        }
    }
    if create_locants {
        let el = tree.create("locant", locants.join(","));
        tree.insert_after(term, el);
    }
    tree.detach(term);
    Ok(())
}

pub(super) fn process_relative_cis_trans(tree: &mut Tree, term: NodeId) -> Result {
    let value = tree.value(term);
    let mut locants = Vec::new();
    for part in java_split(without_dash(&value), ',') {
        match ["c-", "t-", "r-"].iter().find_map(|p| part.strip_prefix(p)) {
            Some(locant) => locants.push(locant),
            None => return fail("Malformed relativeCisTrans element"),
        }
    }
    let el = tree.create("locant", locants.join(","));
    tree.insert_after(term, el);
    Ok(())
}

/// `(2E)-2-butenylidene` style names state the locant only once.
pub(super) fn duplicate_locants_before_ene(tree: &mut Tree, terms: &[NodeId]) -> Result {
    let mut i = 0;
    while i < terms.len() {
        let mut last = terms[i];
        let start = i;
        while i + 1 < terms.len() && tree.next_sibling(last) == Some(terms[i + 1]) {
            i += 1;
            last = terms[i];
        }
        let grouped = &terms[start..=i];
        i += 1;
        let ene = if grouped.len() > 1 {
            match tree.next_sibling(last) {
                Some(m)
                    if tree.name(m) == "multiplier"
                        && attr_is(tree, m, "value", &grouped.len().to_string()) =>
                {
                    tree.next_sibling(m)
                }
                _ => continue,
            }
        } else {
            tree.next_sibling(last)
        };
        let Some(ene) = ene else { continue };
        let name = tree.name(ene);
        if name != "unsaturator" && name != "suffix" {
            continue;
        }
        let wanted = if name == "unsaturator" {
            "2"
        } else {
            "ylidene"
        };
        if some(tree.attr(ene, "value"))? != wanted {
            return fail("After E/Z stereo expected ene or ylidene");
        }
        let locants: Vec<&str> = grouped
            .iter()
            .filter_map(|&t| tree.attr(t, "locant"))
            .collect();
        let locants = locants.join(",");
        let el = tree.create("locant", locants);
        tree.insert_after(last, el);
    }
    Ok(())
}
