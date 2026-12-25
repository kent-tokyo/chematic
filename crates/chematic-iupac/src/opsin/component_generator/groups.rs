//! Irregularities of particular groups and suffixes.

use super::*;

pub(super) fn handle_suffix_irregularities(tree: &mut Tree, sub: NodeId) -> Result {
    for suffix in tree.children_named(sub, "suffix") {
        match tree.value(suffix).as_str() {
            "ic" | "ous" => {
                if tree.next_token(suffix, true).is_none() {
                    return fail("\"acid\" not found after suffix");
                }
            }
            "quinone" | "quinon" => {
                tree.remove_attr(suffix, "additionalValue");
                tree.set_value(suffix, "one");
                let previous = some(tree.previous_sibling(suffix))?;
                if tree.name(previous) == "multiplier" {
                    let doubled = number(tree, previous)?.saturating_mul(2);
                    tree.set_attr(previous, "value", doubled.to_string());
                } else {
                    let di = element(tree, "multiplier", "di", &[("value", "2")]);
                    tree.insert_before(suffix, di);
                }
            }
            "ylene" | "ylen" => {
                tree.remove_attr(suffix, "additionalValue");
                tree.set_value(suffix, "yl");
                let alkane = some(tree.previous_sibling_named(suffix, "group"))?;
                tree.remove_attr(alkane, "usableAsAJoiner");
                let di = element(tree, "multiplier", "di", &[("value", "2")]);
                tree.insert_before(suffix, di);
            }
            "ylium" => handle_ylium(tree, suffix)?,
            "nitrolic acid" | "nitrolicacid" => handle_nitrolic_acid(tree, sub, suffix)?,
            _ => {}
        }
    }
    Ok(())
}

/// The charge suffix `ylium` and the acylium suffix share a spelling.
pub(super) fn handle_ylium(tree: &mut Tree, suffix: NodeId) -> Result {
    if !attr_is(tree, suffix, "value", "acylium")
        || tree.attr(suffix, "suffixPrefix").is_some()
        || tree.attr(suffix, "infix").is_some()
    {
        return Ok(());
    }
    let group = tree.previous_sibling_named(suffix, "group");
    if group.is_some_and(|g| {
        matches!(
            tree.attr(g, "type"),
            Some("acidStem" | "chalcogenAcidStem" | "nonCarboxylicAcid")
        )
    }) {
        return Ok(());
    }
    let before = some(tree.previous_sibling(suffix))?;
    if tree
        .attr(before, "subsequentUnsemanticToken")
        .is_some_and(|o| ends_with_ignore_case(o, "o"))
    {
        return Ok(());
    }
    if !group.is_some_and(|g| attr_is(tree, g, "subType", "arylSubstituent")) {
        return fail("ylium is intended to be the removal of H-");
    }
    tree.set_attr(suffix, "value", "ylium");
    tree.set_attr(suffix, "type", "charge");
    tree.remove_attr(suffix, "subType");
    Ok(())
}

pub(super) fn handle_nitrolic_acid(tree: &mut Tree, sub: NodeId, suffix: NodeId) -> Result {
    if tree.previous_sibling_named(suffix, "group").is_some() {
        return Ok(());
    }
    if tree.children(sub).len() != 1 {
        return fail("nitrolic acid not expected to have siblings");
    }
    let previous = tree.previous_sibling(sub);
    let Some(previous) = previous.filter(|&p| tree.name(p) == "substituent") else {
        return fail("Expected substituent before nitrolic acid");
    };
    let existing = tree.children_named(previous, "suffix");
    let [yl] = existing.as_slice() else {
        return fail("Only an yl suffix before nitrolic acid is supported");
    };
    if tree.value(*yl) != "yl" {
        return fail("Unexpected suffix found before nitrolic acid");
    }
    tree.detach(*yl);
    for child in tree.children(previous).to_vec() {
        tree.detach(child);
        tree.insert_before(suffix, child);
    }
    tree.detach(previous);
    Ok(())
}

// ---------------------------------------------------------------- ring systems

/// A locant and added hydrogen implied by e.g. `anthrone`.
pub(super) fn handle_anthrone_like(tree: &mut Tree, group: NodeId, value: &str) -> Result {
    if name_of(tree, tree.previous_sibling(group)) == "locant" {
        return Ok(());
    }
    let suffix = tree.next_sibling(group);
    let xanth = matches!(value, "thioxanth" | "selenoxanth" | "telluroxanth");
    if let Some(suffix) = suffix
        && attr_is(tree, suffix, "value", "one")
    {
        let locant = tree.create("locant", "9");
        tree.insert_before(suffix, locant);
        let hydrogen = element(tree, "addedHydrogen", "", &[("locant", "10")]);
        tree.insert_before(locant, hydrogen);
    } else if (value == "xanth" && name_of(tree, suffix) == "suffix") || xanth {
        // OPSIN fails on whatever follows that has no value, e.g. a locant.
        let suffix = some(suffix)?;
        if matches!(some(tree.attr(suffix, "value"))?, "ic" | "ate") {
            return fail("Not a derivative of xanthene");
        }
    }
    Ok(())
}

/// The inorganic reading of e.g. `tetrafluoroboric acid` or `hexafluorophosphate`.
pub(super) fn handle_complex_anion(tree: &mut Tree, group: NodeId, value: &str) -> Result {
    let (acid, suffix) = anion_form(tree, group, value)?;
    let Some(acid) = acid else { return Ok(()) };
    let parent = some(tree.parent(group))?;
    let Some(substituent) = tree
        .previous_sibling(parent)
        .filter(|&s| matches!(tree.name(s), "substituent" | "bracket"))
    else {
        return Ok(());
    };
    let children = tree.children(substituent).to_vec();
    let first = *some(children.first())?;
    let mut smiles = None;
    let mut used_substituent = false;
    if children.len() == 1
        && tree.name(first) == "group"
        && matches!(tree.value(first).as_str(), "fluoro" | "fluor")
    {
        smiles = fluorine_anion(value, acid);
        used_substituent = smiles.is_some();
    } else if tree.name(first) == "multiplier" {
        smiles = multiplied_anion(tree, [substituent, first], value, acid)?;
    }
    let Some(smiles) = smiles else { return Ok(()) };
    tree.set_attr(group, "value", smiles);
    if used_substituent {
        tree.detach(substituent);
    } else {
        tree.set_attr(group, "type", "simpleGroup");
        tree.set_attr(group, "subType", "simpleGroup");
        tree.remove_attr(group, "usableAsAJoiner");
        tree.remove_attr(group, "acceptsAdditiveBonds");
        tree.remove_attr(group, "functionalIDs");
        if let Some(suffix) = suffix {
            tree.detach(suffix);
        }
    }
    Ok(())
}
/// The anion as an acid carries its protons.
fn protons(acid: bool, anion: &str, count: usize) -> String {
    if acid {
        format!("{anion}{}", ".[H+]".repeat(count))
    } else {
        anion.to_string()
    }
}
/// `fluoroboric acid` and the like.
fn fluorine_anion(value: &str, acid: bool) -> Option<String> {
    if value == "bor" {
        Some(protons(acid, "F[B-](F)(F)F", 1))
    } else if value == "antimon" {
        Some(protons(acid, "F[Sb-](F)(F)(F)(F)F", 1))
    } else if value.starts_with("silicic") || value.starts_with("silicat") {
        Some(protons(acid, "F[Si|6-2](F)(F)(F)(F)F", 2))
    } else {
        None
    }
}
/// `hexafluorophosphate`-like names, where the ligands are read elsewhere.
fn multiplied_anion(
    tree: &Tree,
    [substituent, first]: [NodeId; 2],
    value: &str,
    acid: bool,
) -> Result<Option<String>> {
    let count = value_attr(tree, first)?;
    let six = count == "6";
    let smiles = if value == "bor" {
        (count == "4" || (count == "3" && tree.previous_sibling(substituent).is_some()))
            .then(|| protons(acid, "[B-]", 1))
    } else if value == "antimon" && six {
        Some(protons(acid, "[Sb-]", 1))
    } else if value == "arsen" && six {
        Some(protons(acid, "[As-]", 1))
    } else if value.starts_with("phosph") && six {
        Some(protons(acid, "[P-]", 1))
    } else if value.starts_with("silic") && six {
        Some(protons(acid, "[Si|6-2]", 2))
    } else {
        None
    };
    Ok(smiles)
}
/// Whether the anion is named as an acid or as a salt, if either, and the
/// suffix that says so.
fn anion_form(tree: &Tree, group: NodeId, value: &str) -> Result<(Option<bool>, Option<NodeId>)> {
    let mut suffix = None;
    let mut acid = None;
    if value.ends_with("acid") {
        if tree.next_token(group, true).is_none() {
            acid = Some(true);
        }
    } else if value.ends_with("ate") || value.ends_with("at") {
        if tree.next_token(group, true).is_none() {
            acid = Some(false);
        }
    } else {
        suffix = tree.next_sibling(group);
        if let Some(s) = suffix
            && tree.name(s) == "suffix"
            && tree.attr(s, "infix").is_none()
            && tree.next_token(s, true).is_none()
        {
            acid = match some(tree.attr(s, "value"))? {
                "ic" => Some(true),
                "ate" => Some(false),
                _ => None,
            };
        }
    }
    Ok((acid, suffix))
}

/// The last group of the substituent before `sub`.
pub(super) fn last_group_before(tree: &Tree, sub: NodeId) -> Option<NodeId> {
    let previous = tree.previous_sibling(sub)?;
    tree.descendants_named(previous, "group").last().copied()
}

/// With several acid groups, `yl` means one `oyl` and the rest acids.
pub(super) fn mark_multi_acid(tree: &mut Tree, acid: NodeId) -> Result {
    if tree
        .attr(acid, "suffixAppliesTo")
        .is_some_and(|s| java_split(s, ',').len() > 1)
    {
        let suffix = some(tree.next_sibling_named(acid, "suffix"))?;
        tree.add_attr(suffix, "additionalValue", "ic");
    }
    Ok(())
}

/// `keto` or `aldehydo` before a sugar asks for the open chain form.
pub(super) fn handle_open_chain_prefix(tree: &mut Tree, group: NodeId, value: &str) -> Result {
    let previous = tree.previous_sibling(group);
    if name_of(tree, previous) == "locant" && value != "aldehydo" {
        return Ok(());
    }
    let parent = some(tree.parent(group))?;
    let next = tree.next_sibling(parent);
    let mut current = next;
    let mut found = None;
    while let Some(sub) = current {
        if let Some(candidate) = tree.first_child_named(sub, "group")
            && some(tree.attr(candidate, "type"))? == "carbohydrate"
        {
            found = Some((sub, candidate));
            break;
        }
        current = tree.next_sibling(sub);
    }
    let Some((holder, sugar)) = found else {
        if value == "aldehydo" {
            return fail("aldehydo is only a valid prefix before a carbohydrate");
        }
        return Ok(());
    };
    if tree
        .first_child_named(holder, "carbohydrateRingSize")
        .is_some()
    {
        return fail("Carbohydrate has a ring size but the open chain form is indicated");
    }
    if tree
        .children_named(holder, "suffix")
        .iter()
        .any(|&s| attr_is(tree, s, "value", "yl"))
    {
        return fail("Carbohydrate appears to be a glycosyl but the open chain form is indicated");
    }
    if let Some(locant) = tree.previous_sibling_ignoring(sugar, &["stereoChemistry"])
        && tree.name(locant) == "locant"
        && matches!(
            tree.value(locant).as_str(),
            "alpha" | "beta" | "alpha,beta" | "beta,alpha"
        )
    {
        return fail("Carbohydrate is anomeric but the open chain form is indicated");
    }
    let next = some(next)?;
    tree.detach(group);
    for &child in tree.children(parent).to_vec().iter().rev() {
        if tree.name(child) != "hyphen" {
            tree.detach(child);
            tree.insert_child(next, 0, child);
        }
    }
    tree.detach(parent);
    if attr_is(tree, sugar, "subType", "ring") {
        let Some(open) = tree.attr(sugar, "additionalValue").map(str::to_string) else {
            return fail("This carbohydrate can only describe the cyclic form");
        };
        tree.set_attr(sugar, "value", open);
    }
    Ok(())
}

pub(super) fn handle_hydrogen_word(tree: &mut Tree, group: NodeId) -> Result {
    let parent = some(tree.parent(group))?;
    let Some(next) = tree.next_sibling(parent) else {
        return Ok(());
    };
    let ate = *some(tree.children(next).first())?;
    if tree.name(ate) != "group" || !attr_is(tree, ate, "type", "nonCarboxylicAcid") {
        return fail("Hydrogen is not meant as a substituent in this context");
    }
    let mut count = "1".to_string();
    if let Some(m) = tree.previous_sibling(group)
        && tree.name(m) == "multiplier"
    {
        count = value_attr(tree, m)?;
        tree.detach(m);
    }
    tree.add_attr(ate, "numberOfFunctionalAtomsToRemove", count);
    tree.detach(group);
    for &child in tree.children(parent).to_vec().iter().rev() {
        tree.detach(child);
        tree.insert_child(next, 0, child);
    }
    tree.detach(parent);
    Ok(())
}

pub(super) fn handle_azo_like(tree: &mut Tree, group: NodeId) -> Result {
    let enclosing = some(tree.parent(group))?;
    let mut next = tree.next_sibling_ignoring(enclosing, &["hyphen"]);
    if next.is_none() && tree.previous_sibling(enclosing).is_none() {
        let outer = some(tree.parent(enclosing))?;
        next = tree.next_sibling_ignoring(outer, &["hyphen"]);
    }
    let Some(next) = next.filter(|&n| tree.name(n) == "root") else {
        return Ok(());
    };
    let first = *some(tree.children(next).first())?;
    // Suffixes apply to only one of the two fragments.
    if tree.name(first) == "multiplier" || tree.first_child_named(next, "suffix").is_some() {
        return Ok(());
    }
    let two = element(tree, "multiplier", "", &[("value", "2")]);
    tree.insert_child(next, 0, two);
    if let Some(hyphen) = tree.previous_token(group)
        && tree.name(hyphen) != "hyphen"
    {
        // Prevent implicit bracketing.
        let new = tree.create("hyphen", "");
        tree.insert_after(hyphen, new);
    }
    Ok(())
}

pub(super) fn handle_coenzyme_a(tree: &mut Tree, group: NodeId) -> Result {
    let enclosing = some(tree.parent(group))?;
    if let Some(acid) = last_group_before(tree, enclosing)
        && attr_is(tree, acid, "type", "acidStem")
    {
        mark_multi_acid(tree, acid)?;
        if matches!(
            some(tree.attr(acid, "subType"))?,
            "ylForYl" | "ylForNothing"
        ) {
            // `yl` always means an acyl next to coenzyme A.
            tree.set_attr(acid, "subType", "ylForAcyl");
        }
    }
    let container = some(tree.parent(enclosing))?;
    let at = some(tree.position(enclosing))?;
    if at > 0 {
        let preceding = tree.children(container)[..at].to_vec();
        let bracket = tree.create("bracket", "");
        for el in preceding {
            tree.detach(el);
            tree.add_child(bracket, el);
        }
        tree.insert_before(enclosing, bracket);
    }
    Ok(())
}

pub(super) fn element_molecule(smiles: &str) -> Option<&'static str> {
    Some(match smiles {
        "[H]" => "[H][H]",
        "[N]" => "N#N",
        "[O]" => "O=O",
        "[F]" => "FF",
        "[Cl]" => "ClCl",
        "[Br]" => "BrBr",
        "[I]" => "II",
        _ => return None,
    })
}

pub(super) fn handle_group_irregularities(tree: &mut Tree, group: NodeId) -> Result {
    let value = tree.value(group);
    let kind = tree.attr(group, "type").unwrap_or("").to_string();
    let sub_type = tree.attr(group, "subType").unwrap_or("").to_string();
    check_group_context(tree, group, &value, &sub_type)?;
    match value.as_str() {
        "thiophen" | "selenophen" | "tellurophen" => check_thiophenol(tree, group)?,
        "chromen" => handle_chromen(tree, group)?,
        "methylene" | "methylen" => {
            // Not `trimethylenedioxy`.
            if name_of(tree, tree.previous_sibling(group)) != "multiplier" {
                join_alkylenedioxy(tree, group, &value)?;
            }
        }
        "ethylene" | "ethylen" | "propylene" | "propylen" => {
            expand_polyalkylene(tree, group, &value)?;
        }
        "anthr" | "anthran" | "phenanthr" | "acrid" | "xanth" | "thioxanth" | "selenoxanth"
        | "telluroxanth" | "xanthen" => handle_anthrone_like(tree, group, &value)?,
        "phospho" => handle_phospho(tree, group)?,
        "hydrogen" => handle_hydrogen_word(tree, group)?,
        "acryl" => check_acrylamide(tree, group, &sub_type)?,
        "azo" | "azoxy" | "nno-azoxy" | "non-azoxy" | "onn-azoxy" | "diazoamino" | "hydrazo" => {
            handle_azo_like(tree, group)?;
        }
        "coenzyme a" | "coa" => handle_coenzyme_a(tree, group)?,
        "sphinganine" | "icosasphinganine" | "eicosasphinganine" | "phytosphingosine"
        | "sphingosine" | "sphinganin" | "icosasphinganin" | "eicosasphinganin"
        | "phytosphingosin" | "sphingosin" => handle_sphingoid(tree, group)?,
        "sel"
            if sub_type == "heteroStem"
                && tree.attr(group, "subsequentUnsemanticToken").is_none() =>
        {
            check_selenium_chain(tree, group)?
        }
        "keto" | "aldehydo" if sub_type == "simpleSubstituent" => {
            handle_open_chain_prefix(tree, group, &value)?;
        }
        "bor" | "antimon" | "arsen" | "phosphor" | "phosphate" | "phosphat" | "silicicacid"
        | "silicic acid" | "silicate" | "silicat" => handle_complex_anion(tree, group, &value)?,
        "pyruv" => separate_pyruvoyl(tree, group)?,
        _ => handle_group_by_kind(tree, group, &value, [&kind, &sub_type])?,
    }
    mark_amino_acid_salt(tree, group, &kind)
}
fn check_group_context(tree: &Tree, group: NodeId, value: &str, sub_type: &str) -> Result {
    if tree.attr(group, "functionalIDs").is_some()
        && (value.ends_with("ic") || value.ends_with("ous"))
        && tree.next_token(group, true).is_none()
    {
        return fail("\"acid\" not found after group");
    }
    if sub_type == "ousIcAtom" && tree.next_token(group, false).is_none() {
        return fail("counter anion not found");
    }
    Ok(())
}
/// An amino acid after an acid stem makes that a multivalent acid.
fn mark_amino_acid_salt(tree: &mut Tree, group: NodeId, kind: &str) -> Result {
    if kind == "aminoAcid"
        && let Some(parent) = tree.parent(group)
        && let Some(acid) = last_group_before(tree, parent)
        && attr_is(tree, acid, "type", "acidStem")
    {
        mark_multi_acid(tree, acid)?;
    }
    Ok(())
}
fn check_acrylamide(tree: &Tree, group: NodeId, sub_type: &str) -> Result {
    if sub_type == "simpleSubstituent"
        && tree
            .next_token(group, true)
            .is_some_and(|n| tree.value(n) == "amid")
    {
        return fail("amide in acrylamide is not [NH2-]");
    }
    Ok(())
}
fn check_thiophenol(tree: &Tree, group: NodeId) -> Result {
    // `thiophenol` is phenol with O replaced, not thiophene with a hydroxy.
    if !attr_is(tree, group, "subsequentUnsemanticToken", "e")
        && tree
            .next_sibling(group)
            .is_some_and(|s| tree.name(s) == "suffix" && tree.value(s).starts_with("ol"))
        && !tree
            .previous_sibling(group)
            .is_some_and(|l| tree.name(l) == "locant" && locant_count(tree, l) == 1)
    {
        return fail("Phenol with the oxygen replaced, not this ring");
    }
    Ok(())
}
fn handle_chromen(tree: &mut Tree, group: NodeId) -> Result {
    if let Some(locant) = tree.previous_sibling(group)
        && tree.name(locant) == "locant"
        && matches!(tree.value(locant).as_str(), "2" | "3")
    {
        let suffix = tree.next_sibling(group);
        if suffix.is_none_or(|s| tree.name(s) == "locant") {
            tree.set_attr(group, "value", "O1CCCc2ccccc12");
            tree.add_attr(group, "addBond", "2 locant required");
            tree.add_attr(group, "frontLocantsExpected", "2,3");
        }
    }
    Ok(())
}
fn handle_phospho(tree: &mut Tree, group: NodeId) -> Result {
    // P(=O)=O in organic names, P(=O)(O)O in biochemical ones.
    let rule = parent_word_rule(tree, group)?;
    let biochemical = tree
        .descendants_named(rule, "group")
        .into_iter()
        .any(|other| {
            let kind = tree.attr(other, "type");
            let sub_type = tree.attr(other, "subType");
            sub_type == Some("biochemical")
                || matches!(kind, Some("carbohydrate" | "aminoAcid"))
                || (sub_type == Some("ylForAcyl")
                    && matches!(tree.value(other).as_str(), "glycol" | "diglycol"))
                || (sub_type == Some("ylForYl") && tree.value(other) == "glycer")
        });
    if biochemical {
        tree.set_attr(group, "value", "-P(=O)(O)O");
        tree.add_attr(group, "usableAsAJoiner", "yes");
    }
    Ok(())
}
fn handle_sphingoid(tree: &mut Tree, group: NodeId) -> Result {
    let enclosing = some(tree.parent(group))?;
    if let Some(acid) = last_group_before(tree, enclosing)
        && attr_is(tree, acid, "subType", "alkaneStem")
    {
        let holder = some(tree.parent(acid))?;
        let inline: Vec<NodeId> = tree
            .children_named(holder, "suffix")
            .into_iter()
            .filter(|&s| attr_is(tree, s, "type", "inline"))
            .collect();
        if let [yl] = inline.as_slice()
            && attr_is(tree, *yl, "value", "yl")
        {
            // `yl` next to a fatty acid means acyl.
            tree.set_attr(*yl, "value", "oyl");
        }
    }
    Ok(())
}
fn check_selenium_chain(tree: &Tree, group: NodeId) -> Result {
    if let Some(en) = tree.next_sibling(group)
        && tree.name(en) == "unsaturator"
        && tree.value(en) == "en"
        && let Some(ium) = tree.next_sibling(en)
        && tree.name(ium) == "suffix"
        && tree.value(ium) == "ium"
    {
        return fail("This does not indicate a chain of selenium atoms");
    }
    Ok(())
}
fn separate_pyruvoyl(tree: &mut Tree, group: NodeId) -> Result {
    let parent = some(tree.parent(group))?;
    if let Some(preceding) = tree.previous_sibling(parent)
        && tree.previous_sibling(preceding).is_some()
        && let Some(other) = tree.first_child_named(preceding, "group")
        && matches!(tree.value(other).as_str(), "thio" | "seleno" | "telluro")
        && tree.next_sibling(other).is_none()
    {
        // Discourage reading the chalcogen term as functional replacement.
        let hyphen = tree.create("hyphen", "");
        tree.insert_after(other, hyphen);
    }
    Ok(())
}
/// The irregularities that go with a type of group, not with one name.
fn handle_group_by_kind(
    tree: &mut Tree,
    group: NodeId,
    value: &str,
    [kind, sub_type]: [&str; 2],
) -> Result {
    match () {
        _ if kind == "aminoAcid" => {
            if sub_type == "endInIc" {
                let applies = some(tree.attr(group, "suffixAppliesTo"))?;
                if java_split(applies, ',').len() == 2 {
                    let yl = some(tree.next_sibling(group))?;
                    if tree.attr(yl, "value") == Some("yl") {
                        tree.add_attr(yl, "additionalValue", "ic");
                    }
                }
            } else if value == "asparag"
                && let Some(ine) = tree.next_sibling(group)
                && tree.name(ine) == "ine"
                && let Some(acid) = tree.next_sibling(ine)
                && tree.name(acid) == "suffix"
                && tree.value(acid) == "ic acid"
            {
                tree.set_attr(group, "value", "N[C@@H](CC(O)=O)C");
            }
        }
        _ if sub_type == "saltComponent" => {
            if tree.children(NodeId::ROOT).len() <= 1 {
                return fail("Group expected to be part of a salt but only one component found");
            }
            if let Some(first) = value.bytes().next().filter(|c| (b'1'..=b'9').contains(c)) {
                if name_of(tree, tree.previous_sibling(group)) == "multiplier" {
                    return fail("Unexpected multiplier found");
                }
                let digit = (first as char).to_string();
                let multiplier = element(
                    tree,
                    "multiplier",
                    &digit,
                    &[("type", "basic"), ("value", &digit)],
                );
                tree.insert_before(group, multiplier);
                tree.set_value(group, &value[1..]);
            }
        }
        _ if kind == "elementaryAtom" => {
            if let Some(two) = tree.previous_sibling(group)
                && attr_is(tree, two, "value", "2")
                && tree.counts(NodeId::ROOT).1 == 2
                && let Some(smiles) = element_molecule(some(tree.attr(group, "value"))?)
            {
                let new = element(
                    tree,
                    "group",
                    value,
                    &[
                        ("type", "simpleGroup"),
                        ("subType", "simpleGroup"),
                        ("value", smiles),
                    ],
                );
                tree.insert_after(group, new);
                tree.detach(group);
                tree.detach(two);
            }
        }
        _ => {}
    }
    Ok(())
}

pub(super) fn move_detachable_replacements(tree: &mut Tree, bracket: NodeId) -> Result {
    let Some(last) = tree
        .children(bracket)
        .iter()
        .rposition(|&c| tree.name(c) == "heteroatom")
    else {
        return Ok(());
    };
    let mut rightmost = None;
    let mut current = tree.next_sibling(bracket);
    while let Some(el) = current {
        if let Some(group) = tree.first_child_named(el, "group") {
            rightmost = Some(group);
        }
        current = tree.next_sibling(el);
    }
    let Some(rightmost) = rightmost else {
        return fail("Unable to find group for a detachable replacement");
    };
    let parent = some(tree.parent(rightmost))?;
    for i in (0..=last).rev() {
        let child = tree.children(bracket)[i];
        tree.detach(child);
        tree.insert_child(parent, 0, child);
    }
    Ok(())
}
