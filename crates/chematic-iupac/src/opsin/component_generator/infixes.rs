//! Suffix prefixes, infixes, peroxy orientation and the lambda convention.

use super::*;

// ---------------------------------------------------------------- suffixes

pub(super) fn process_suffix_prefixes(tree: &mut Tree, sub: NodeId) -> Result {
    for prefix in tree.children_named(sub, "suffixPrefix") {
        let suffix = tree.next_sibling(prefix);
        let Some(suffix) = suffix.filter(|&s| tree.name(s) == "suffix") else {
            return fail("suffix not found after suffixPrefix");
        };
        let value = value_attr(tree, prefix)?;
        tree.add_attr(suffix, "suffixPrefix", value);
        tree.detach(prefix);
    }
    Ok(())
}

pub(super) fn process_infixes(tree: &mut Tree, sub: NodeId) -> Result {
    for el in tree.children(sub).to_vec() {
        if matches!(tree.name(el), "acidSymbols" | "acidWord") {
            orient_peroxo_by_symbols(tree, el)?;
        }
    }
    for infix in tree.children_named(sub, "infix") {
        orient_peroxo_by_ester_locants(tree, infix)?;
    }
    for bracket in tree.children_named(sub, "structuralOpenBracket") {
        check_peroxo_bracket(tree, bracket)?;
    }
    for infix in tree.children_named(sub, "infix") {
        process_infix(tree, infix)?;
    }
    Ok(())
}

pub(super) fn process_infix(tree: &mut Tree, infix: NodeId) -> Result {
    let suffix = tree.next_sibling_ignoring(
        infix,
        &[
            "infix",
            "suffixPrefix",
            "multiplier",
            "structuralOpenBracket",
            "structuralCloseBracket",
        ],
    );
    let Some(suffix) = suffix.filter(|&s| tree.name(s) == "suffix") else {
        return fail("No suffix found next to infix");
    };
    let mut infixes: Vec<String> = match tree.attr(suffix, "infix") {
        None => {
            tree.set_attr(suffix, "infix", "");
            Vec::new()
        }
        Some(value) => java_split(value, ';')
            .into_iter()
            .map(str::to_string)
            .collect(),
    };
    let value = value_attr(tree, infix)?;
    infixes.push(value.clone());

    let before = some(tree.previous_sibling(infix))?;
    let multiplier;
    let bracket;
    let mut known_to_multiply = false;
    if tree.name(before) == "multiplier" {
        multiplier = Some(before);
        if tree
            .previous_sibling_ignoring(infix, &["multiplier", "infix"])
            .is_some_and(|p| tree.name(p) == "suffixPrefix")
        {
            known_to_multiply = true;
        }
        let before_multiplier = some(tree.previous_sibling(before))?;
        if tree.name(before_multiplier) == "multiplier" || infixes.len() > 1 {
            known_to_multiply = true;
        }
        bracket = before_multiplier;
    } else {
        multiplier = None;
        bracket = before;
        tree.detach(infix);
    }
    let repeat_infix = |tree: &mut Tree, infixes: &mut Vec<String>, multiplier: NodeId| -> Result {
        let count = number(tree, multiplier)?;
        if count > 100 {
            return fail("The structure is too large");
        }
        for _ in 1..count {
            infixes.push(value.clone());
        }
        tree.detach(multiplier);
        tree.detach(infix);
        Ok(())
    };
    if tree.name(bracket) == "structuralOpenBracket" {
        let close =
            close_bracket_before(tree, bracket, suffix).or_else(|| tree.next_sibling(suffix));
        let close = some(close)?;
        if tree.name(close) != "structuralCloseBracket" {
            return fail("Matching closing bracket not found around infix/suffix block");
        }
        if let Some(multiplier) = multiplier {
            repeat_infix(tree, &mut infixes, multiplier)?;
        }
        tree.detach(bracket);
        tree.detach(close);
    } else if known_to_multiply {
        repeat_infix(tree, &mut infixes, some(multiplier)?)?;
    } else if multiplier.is_some_and(|m| attr_is(tree, m, "type", "group")) {
        tree.detach(infix);
    }
    let name = tree.value(infix);
    if (name == "amid" || name == "hydrazid")
        && attr_is(tree, infix, "subsequentUnsemanticToken", "o")
        && tree.value(suffix) == "oxy"
    {
        return fail("This infix is a suffix in this context");
    }
    tree.set_attr(suffix, "infix", infixes.join(";"));
    Ok(())
}

pub(super) fn close_bracket_before(tree: &Tree, open: NodeId, suffix: NodeId) -> Option<NodeId> {
    let mut current = tree.next_sibling(open);
    while let Some(el) = current
        && el != suffix
    {
        if tree.name(el) == "structuralCloseBracket" {
            return Some(el);
        }
        current = tree.next_sibling(el);
    }
    None
}

pub(super) fn orient_peroxo_by_symbols(tree: &mut Tree, symbols: NodeId) -> Result {
    let suffix = tree.previous_sibling_named(symbols, "suffix");
    let mut peroxo = None;
    let mut replacements = Vec::new();
    let mut bracketed = false;
    let mut current = tree.previous_sibling(symbols);
    while let Some(el) = current
        && tree.name(el) != "group"
    {
        if tree.name(el) == "suffix" && Some(el) != suffix {
            break;
        }
        match tree.name(el) {
            "structuralCloseBracket" => {
                bracketed = true;
                replacements.clear();
                peroxo = None;
            }
            "structuralOpenBracket" => {
                if let Some(open) = tree.previous_sibling(el)
                    && tree.name(open) == "structuralOpenBracket"
                    && let Some(close) = tree.next_sibling(symbols)
                    && tree.name(close) == "structuralCloseBracket"
                {
                    tree.detach(open);
                    tree.detach(close);
                }
                break;
            }
            "infix" => {
                let value = some(tree.attr(el, "value"))?;
                if value.starts_with("-O-:") {
                    peroxo = Some(el);
                } else if value.starts_with("=O,-O:") {
                    replacements.push(el);
                }
            }
            _ => {}
        }
        current = tree.previous_sibling(el);
    }
    let (Some(peroxo), Some(suffix)) = (peroxo, suffix) else {
        return fail("The word acid may only be separated from a peroxo suffix by a bracket");
    };
    if tree.name(symbols) == "acidSymbols" {
        let value = tree.value(symbols);
        let value = value.trim().replace("-acid", "");
        let pairs = java_split(&value, ',');
        let first = *some(pairs.first())?;
        if pairs.iter().any(|&p| p != first) {
            return fail("Differing symbols for the peroxy groups of one acid are not supported");
        }
        let Some(m) = chalcogen_pair().captures(first) else {
            return fail("Unrecognised chalcogen symbols");
        };
        if m[1] == m[2] {
            if bracketed || first != "OO" || !attr_is(tree, peroxo, "value", "-O-:OO") {
                return fail("Identical symbols are only used for peroxothioic OO-acid");
            }
        } else {
            let (a, b) = (m[1].to_string(), m[2].to_string());
            orient_peroxo(tree, peroxo, &replacements, &a, &b)?;
        }
    }
    let value = format!("{} acid", tree.value(suffix));
    tree.set_value(suffix, value);
    tree.detach(symbols);
    Ok(())
}

pub(super) fn orient_peroxo(
    tree: &mut Tree,
    peroxo: NodeId,
    replacements: &[NodeId],
    first: &str,
    last: &str,
) -> Result {
    if !attr_is(tree, peroxo, "value", "-O-:OO") {
        return fail("Symbols are only used with the unmodified peroxo infix");
    }
    let mut stated: Vec<String> = Vec::new();
    for &replacement in replacements {
        let value = some(tree.attr(replacement, "value"))?;
        stated.push(some(value.get("=O,-O:".len()..))?.to_string());
    }
    let mut given: Vec<String> = Vec::new();
    let mut oriented = String::from("-O-:");
    for symbol in [first, last] {
        match symbol {
            "O" | "S" => oriented.push_str(symbol),
            _ => oriented.push_str(&format!("[{symbol}|2]")),
        }
        match symbol {
            "O" => {}
            "S" => given.push("S".to_string()),
            _ => given.push(format!("[{symbol}H?]")),
        }
    }
    stated.sort();
    given.sort();
    if stated != given {
        return fail("The symbols do not match the replacement of the peroxy group");
    }
    tree.set_attr(peroxo, "value", oriented);
    for &replacement in replacements {
        tree.detach(replacement);
    }
    Ok(())
}

pub(super) fn orient_peroxo_by_ester_locants(tree: &mut Tree, peroxo: NodeId) -> Result {
    if !attr_is(tree, peroxo, "value", "-O-:OO") {
        return Ok(());
    }
    let mut replacements = Vec::new();
    let mut current = tree.previous_sibling(peroxo);
    while let Some(el) = current
        && tree.name(el) == "infix"
        && tree
            .attr(el, "value")
            .is_some_and(|v| v.starts_with("=O,-O:"))
    {
        replacements.push(el);
        current = tree.previous_sibling(el);
    }
    if replacements.is_empty() {
        return Ok(());
    }
    if let Some((first, last)) = ester_chalcogen_pair(tree, peroxo) {
        orient_peroxo(tree, peroxo, &replacements, &first, &last)?;
    }
    Ok(())
}

pub(super) fn ester_chalcogen_pair(tree: &Tree, infix: NodeId) -> Option<(String, String)> {
    let mut word = infix;
    while tree.name(word) != "word" {
        word = tree.parent(word)?;
    }
    let rule = tree.parent(word)?;
    if tree.name(rule) != "wordRule" {
        return None;
    }
    let mut pair: Option<(String, String)> = None;
    for other in tree.children_named(rule, "word") {
        if other == word {
            continue;
        }
        for locant in tree.descendants_named(other, "locant") {
            let value = tree.value(locant);
            for symbols in java_split(&value, ',') {
                if let Some(m) = chalcogen_pair().captures(symbols)
                    && m[1] != m[2]
                {
                    let found = (m[1].to_string(), m[2].to_string());
                    if pair.as_ref().is_some_and(|p| *p != found) {
                        return None;
                    }
                    pair = Some(found);
                }
            }
        }
    }
    pair
}

pub(super) fn check_peroxo_bracket(tree: &Tree, open: NodeId) -> Result {
    let first = tree.next_sibling_ignoring(open, &["multiplier"]);
    if name_of(tree, first) != "infix" {
        // A structural bracket of another kind, e.g. spiro or ring assembly.
        return Ok(());
    }
    let mut peroxo = false;
    let mut closed_before_suffix = false;
    let mut replaced = 0i64;
    let mut replacement: Option<&str> = None;
    let mut differ = false;
    let mut multiplier = 1i64;
    let mut current = tree.next_sibling(open);
    while let Some(el) = current
        && tree.name(el) != "suffix"
    {
        match tree.name(el) {
            "structuralCloseBracket" => {
                closed_before_suffix = true;
                break;
            }
            "multiplier" => multiplier = number(tree, el)?,
            "infix" => {
                let value = some(tree.attr(el, "value"))?;
                if value.starts_with("-O-:") {
                    peroxo = true;
                } else if value.starts_with("=O,-O:") {
                    replaced = replaced.saturating_add(multiplier);
                    differ |= replacement.is_some_and(|r| r != value);
                    replacement = Some(value);
                }
                multiplier = 1;
            }
            _ => {}
        }
        current = tree.next_sibling(el);
    }
    let follows = tree.previous_sibling(open).is_some_and(|p| {
        matches!(tree.name(p), "infix" | "suffixPrefix")
            || attr_is(tree, p, "subsequentUnsemanticToken", "o")
    });
    if !peroxo && (closed_before_suffix || follows) {
        return fail("Only brackets around peroxo infixes may be used in this way");
    }
    if peroxo && replaced > 0 && (replaced != 2 || differ) {
        return fail("It is not stated which oxygen of the peroxy group is replaced");
    }
    Ok(())
}

// ---------------------------------------------------------------- lambda convention

pub(super) fn process_lambda_convention(tree: &mut Tree, sub: NodeId) -> Result {
    let lambdas = tree.children_named(sub, "lambdaConvention");
    let fused = !lambdas.is_empty() && tree.children_named(sub, "group").len() > 1;
    for el in lambdas {
        let text = tree.value(el);
        let mut values: Vec<String> = java_split(without_dash(&text), ',')
            .into_iter()
            .map(str::to_string)
            .collect();
        let (front_locants, to_heteroatoms) = lambda_scope(tree, el, values.len(), fused)?;
        let atoms = if to_heteroatoms {
            lambda_heteroatoms(tree, el, values.len())?
        } else {
            Vec::new()
        };
        for (i, value) in values.iter_mut().enumerate() {
            if let Some(m) = lambda().captures(value) {
                let valency = m[2].to_string();
                let locant = m.get(1).map(|l| fix_locant_capitalisation(l.as_str()));
                if front_locants {
                    match &locant {
                        Some(locant) => *value = locant.clone(),
                        None => return fail("Locant not found for lambda convention"),
                    }
                }
                let target = if to_heteroatoms {
                    *some(atoms.get(i))?
                } else {
                    let new = tree.create("lambdaConvention", "");
                    tree.insert_before(el, new);
                    new
                };
                tree.add_attr(target, "lambda", valency);
                if let Some(locant) = locant {
                    tree.add_attr(target, "locant", locant);
                }
            } else {
                *value = fix_locant_capitalisation(value);
                if to_heteroatoms {
                    let atom = *some(atoms.get(i))?;
                    tree.add_attr(atom, "locant", value.clone());
                } else if !front_locants {
                    return fail("Lambda convention not specified for locant");
                }
            }
        }
        if front_locants {
            tree.set_name(el, "locant");
            tree.set_value(el, values.join(","));
        } else {
            tree.detach(el);
        }
    }
    Ok(())
}
/// Whether the locants of a lambda convention term are also needed in front,
/// and whether they belong to the heteroatoms that follow.
fn lambda_scope(tree: &Tree, el: NodeId, count: usize, fused: bool) -> Result<(bool, bool)> {
    let mut after = tree.next_sibling(el);
    let mut heteroatoms = 0i64;
    let mut multiplier = 1i64;
    while let Some(next) = after {
        match tree.name(next) {
            "heteroatom" => {
                heteroatoms += multiplier;
                multiplier = 1;
            }
            "multiplier" => multiplier = number(tree, next)?,
            _ => break,
        }
        after = tree.next_sibling(next);
    }
    let mut front_locants = false;
    let mut to_heteroatoms = false;
    if count as i64 == heteroatoms {
        let hw = fused
            && after.is_some_and(|a| {
                tree.name(a) == "group" && attr_is(tree, a, "subType", "hantzschWidman")
            });
        to_heteroatoms = !hw;
    } else if let Some(after) = after {
        let mut benzo = heteroatoms == 0
            && tree.next_sibling(el) == Some(after)
            && fused
            && tree.name(after) == "group"
            && matches!(tree.value(after).as_str(), "benzo" | "benz");
        if benzo {
            let next = some(tree.next_sibling(after))?;
            benzo = !matches!(tree.name(next), "fusion" | "locant");
        }
        let spiro = tree.name(after) == "polyCyclicSpiro"
            && matches!(tree.attr(after, "value"), Some("spirobi" | "spiroter"));
        front_locants = benzo || spiro;
    }
    Ok((front_locants, to_heteroatoms))
}
/// The heteroatoms after `el`, with multiplied ones written out.
fn lambda_heteroatoms(tree: &mut Tree, el: NodeId, limit: usize) -> Result<Vec<NodeId>> {
    let mut atoms = Vec::new();
    let mut multiplier = None;
    let mut current = tree.next_sibling(el);
    while let Some(next) = current {
        match tree.name(next) {
            "heteroatom" => {
                atoms.push(next);
                if let Some(m) = multiplier.take() {
                    let count = number(tree, m)?;
                    if count > limit as i64 {
                        return fail("Too many heteroatoms for the lambda convention");
                    }
                    for _ in 1..count {
                        let copy = tree.create("heteroatom", tree.value(next));
                        for (name, value) in tree.attributes(next).to_vec() {
                            tree.set_attr(copy, name, value);
                        }
                        tree.insert_before(next, copy);
                        atoms.push(copy);
                    }
                    tree.detach(m);
                }
            }
            "multiplier" if multiplier.is_none() => multiplier = Some(next),
            _ => break,
        }
        current = tree.next_sibling(next);
    }
    Ok(atoms)
}
