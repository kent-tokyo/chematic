//! `ComponentGenerator`: rewrite a parse tree before fragments are built, e.g.
//! locants are normalised, stereochemistry brackets are split, brackets are
//! nested and ring systems given by rule get their SMILES.

use std::sync::OnceLock;

use regex_lite::Regex;

use super::Error;
use super::tree::{NodeId, Tree};

type Result<T = ()> = std::result::Result<T, Error>;

/// Longest SMILES that a rule may generate here.
const MAX_GENERATED: usize = 100_000;

macro_rules! regex {
    ($name:ident, $pattern:expr) => {
        fn $name() -> &'static Regex {
            static RE: OnceLock<Regex> = OnceLock::new();
            RE.get_or_init(|| Regex::new($pattern).expect("fixed pattern"))
        }
    };
}

macro_rules! element_symbols {
    () => {
        "(?:He|Li|Be|B|C|N|O|F|Ne|Na|Mg|Al|Si|P|S|Cl|Ar|K|Ca|Sc|Ti|V|Cr|Mn|Fe|Co|Ni|Cu|Zn|Ga|Ge|As|Se|Br|Kr|Rb|Sr|Y|Zr|Nb|Mo|Tc|Ru|Rh|Pd|Ag|Cd|In|Sn|Sb|Te|I|Xe|Cs|Ba|La|Ce|Pr|Nd|Pm|Sm|Eu|Gd|Tb|Dy|Ho|Er|Tm|Yb|Lu|Hf|Ta|W|Re|Os|Ir|Pt|Au|Hg|Tl|Pb|Po|At|Rn|Fr|Ra|Ac|Th|Pa|U|Np|Pu|Am|Cm|Bk|Cf|Es|Fm|Md|No|Lr|Rf|Db|Sg|Bh|Hs|Mt|Ds)"
    };
}

regex!(fusion_numbers, r"^\[\d+(,\d+)*\]$");
regex!(comma_or_dot, r"[.,]");
regex!(annulene, r"(?i)^[\[({]([1-9]\d*)[\])}]annul(en|yn)$");
regex!(
    stereo_term,
    r"^(.*?)(SR|R/?S|r/?s|[Rr]\^?[*]|[Ss]\^?[*]|[Ee][Zz]|[EZ][*]|[RSEZrsezabx]|[cC][iI][sS]|[tT][rR][aA][nN][sS]|[aA][lL][pP][hH][aA]|[bB][eE][tT][aA]|[xX][iI]|[eE][xX][oO]|[eE][nN][dD][oO]|[sS][yY][nN]|[aA][nN][tT][iI]|M|P|Ra|Sa|Sp|Rp|R(?:[Oo][Rr]|[Aa][Nn][Dd])S|S(?:[Oo][Rr]|[Aa][Nn][Dd])R|E(?:[Oo][Rr]|[Aa][Nn][Dd])Z|Z(?:[Oo][Rr]|[Aa][Nn][Dd])E)$"
);
regex!(racemic, r"(?i)^rac(\.|em(\.|ic)?)?-?");
regex!(
    r_or_s,
    r"^(?:[Rr]/?\^?[*Ss]?|[Ss]\^?[*Rr]?|R(?:[Oo][Rr]|[Aa][Nn][Dd])S|S(?:[Oo][Rr]|[Aa][Nn][Dd])R)$"
);
regex!(e_or_z, r"^(?:[EZez]|[Ee][Zz]|[EZ]\*|EandZ|EorZ)$");
regex!(
    alpha_beta,
    r"^(?:a|b|x|[aA][lL][pP][hH][aA]|[bB][eE][tT][aA]|[xX][iI])$"
);
regex!(cis_trans, r"^(?:[cC][iI][sS]|[tT][rR][aA][nN][sS])$");
regex!(
    endo_exo,
    r"^(?:[eE][xX][oO]|[eE][nN][dD][oO]|[sS][yY][nN]|[aA][nN][tT][iI])$"
);
regex!(chalcogen_pair, r"^(O|S|Se|Te)(O|S|Se|Te)-?$");
regex!(axial, r"^(?:M|P|Ra|Sa|Sp|Rp)$");
regex!(lambda, r"(?i)^(\S+)?lambda\D*(\d+)\D*$");
regex!(h_digit, r"H\d");
regex!(non_digit, r"\D+");
regex!(
    added_hydrogen_bracket,
    r"(?i)^[1-9][0-9]*(\^[1-9][0-9]*)?[a-g]?'*H(,[1-9][0-9]*(\^[1-9][0-9]*)?[a-g]?'*H)*$"
);
regex!(rs_bracket, r"(?i)^(?:[RS]|R[,/]?S)$");
regex!(
    superscripted_locant,
    concat!(
        "^(",
        element_symbols!(),
        r"'*)[\^\[({~*<]*(?:[sS][uU][pP][ ]?)?([^\^\[({~*<\])}>]+(?:\^[^\^\[({~*<\])}>]+)?)[^\[({]*"
    )
);
regex!(
    iupac2004_element_locant,
    concat!(r"^(\d+'*)-(", element_symbols!(), r"'*)(.*)$")
);
regex!(numeric_letter_prime, r"^(\d+)('+)([a-z])$");
regex!(greek, r"(?i)alpha|beta|gamma|delta|epsilon|zeta|eta|omega");
regex!(
    inline_suffix_group,
    r"^(?:carbonyl|oxy|sulfenyl|sulfinyl|sulfonyl|selenenyl|seleninyl|selenonyl|tellurenyl|tellurinyl|telluronyl)$"
);
regex!(element_symbol, r"[A-Z][a-z]?");

// ---------------------------------------------------------------- helpers

/// `String.split` in Java: trailing empty parts are dropped.
fn java_split(text: &str, separator: char) -> Vec<&str> {
    let mut parts: Vec<&str> = text.split(separator).collect();
    trim_trailing_empty(&mut parts, text);
    parts
}

fn split_on<'a>(regex: &Regex, text: &'a str) -> Vec<&'a str> {
    let mut parts: Vec<&str> = regex.split(text).collect();
    trim_trailing_empty(&mut parts, text);
    parts
}

fn trim_trailing_empty(parts: &mut Vec<&str>, text: &str) {
    if text.is_empty() {
        return;
    }
    while parts.last().is_some_and(|p| p.is_empty()) {
        parts.pop();
    }
}

fn fail<T>(message: impl Into<String>) -> Result<T> {
    Err(Error::new(message))
}

/// Where OPSIN would throw because the tree has an unexpected shape.
fn some<T>(value: Option<T>) -> Result<T> {
    value.ok_or_else(|| Error::new("Unexpected parse tree"))
}

fn int(text: &str) -> Result<i64> {
    text.parse::<i32>()
        .map(i64::from)
        .map_err(|_| Error::new(format!("Not a number: {text}")))
}

fn repeat(text: &str, times: i64) -> Result<String> {
    let times = usize::try_from(times).unwrap_or(0);
    if times.saturating_mul(text.len()) > MAX_GENERATED {
        return fail("The structure is too large");
    }
    Ok(text.repeat(times))
}

fn starts_with_ignore_case(text: &str, prefix: &str) -> bool {
    text.as_bytes()
        .get(..prefix.len())
        .is_some_and(|s| s.eq_ignore_ascii_case(prefix.as_bytes()))
}

fn ends_with_ignore_case(text: &str, suffix: &str) -> bool {
    text.len() >= suffix.len()
        && text.as_bytes()[text.len() - suffix.len()..].eq_ignore_ascii_case(suffix.as_bytes())
}

fn without_dash(text: &str) -> &str {
    text.strip_suffix('-').unwrap_or(text)
}

fn slice(text: &str, from: usize, to: usize) -> Result<&str> {
    some(text.get(from..to))
}

/// `(1,2)` to `1,2`.
fn unbracketed(text: &str) -> Result<&str> {
    some(text.len().checked_sub(1).and_then(|end| text.get(1..end)))
}

fn name_of(tree: &Tree, id: Option<NodeId>) -> &'static str {
    id.map_or("", |id| tree.name(id))
}

fn attr_is(tree: &Tree, id: NodeId, name: &str, value: &str) -> bool {
    tree.attr(id, name) == Some(value)
}

fn element(
    tree: &mut Tree,
    name: &'static str,
    text: &str,
    attrs: &[(&'static str, &str)],
) -> NodeId {
    let id = tree.create(name, text);
    for &(name, value) in attrs {
        tree.add_attr(id, name, value);
    }
    id
}

fn number(tree: &Tree, id: NodeId) -> Result<i64> {
    int(some(tree.attr(id, "value"))?)
}

fn value_attr(tree: &Tree, id: NodeId) -> Result<String> {
    Ok(some(tree.attr(id, "value"))?.to_string())
}

fn locant_count(tree: &Tree, id: NodeId) -> usize {
    java_split(&tree.value(id), ',').len()
}

fn fix_locant_capitalisation(locant: &str) -> String {
    let bytes = locant.as_bytes();
    if bytes.len() >= 2 {
        let last = bytes[bytes.len() - 1];
        if (b'A'..=b'G').contains(&last) && bytes[..bytes.len() - 1].iter().all(u8::is_ascii_digit)
        {
            return locant.to_ascii_lowercase();
        }
    }
    locant.to_string()
}

fn hw_priority(element: &str) -> Result<u8> {
    const ORDER: [&str; 23] = [
        "Hg", "Tl", "In", "Ga", "Al", "B", "Pb", "Sn", "Ge", "Si", "Bi", "Sb", "As", "P", "N",
        "Te", "Se", "S", "O", "I", "Br", "Cl", "F",
    ];
    some(ORDER.iter().position(|&e| e == element)).map(|at| at as u8 + 1)
}

fn first_element(smiles: &str) -> Result<&str> {
    element_symbol()
        .find(smiles)
        .map(|m| m.as_str())
        .ok_or_else(|| Error::new("Failed to extract element from heteroatom"))
}

// ---------------------------------------------------------------- driver

/// Apply every rewrite to the parse tree of one candidate parse.
pub fn process_parse(tree: &mut Tree) -> Result {
    let subs = tree.descendants_among(NodeId::ROOT, &["substituent", "root"]);
    for &sub in &subs {
        resolve_ambiguities(tree, sub)?;
        process_locants(tree, sub)?;
        convert_ortho_meta_para(tree, sub)?;
        form_alkane_stems(tree, sub)?;
        process_alkane_stem_modifiers(tree, sub)?;
        process_heterogeneous_hydrides(tree, sub)?;
        process_indicated_hydrogens(tree, sub)?;
        process_stereochemistry(tree, sub)?;
        process_infixes(tree, sub)?;
        process_suffix_prefixes(tree, sub)?;
        process_lambda_convention(tree, sub)?;
    }
    let groups = tree.descendants_named(NodeId::ROOT, "group");
    let mut brackets = Vec::new();
    find_and_structure_brackets(tree, &subs, &mut brackets)?;
    for &sub in &subs {
        process_hydrocarbon_rings(tree, sub)?;
        handle_suffix_irregularities(tree, sub)?;
    }
    for &group in &groups {
        detect_alkane_bridges(tree, group)?;
        process_phane_skeleton(tree, group)?;
        process_rings(tree, group)?;
        handle_group_irregularities(tree, group)?;
    }
    for &bracket in &brackets {
        move_detachable_replacements(tree, bracket)?;
    }
    Ok(())
}

// ---------------------------------------------------------------- ambiguities

fn resolve_ambiguities(tree: &mut Tree, sub: NodeId) -> Result {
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

fn process_locants(tree: &mut Tree, sub: NodeId) -> Result {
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

fn process_locant(tree: &mut Tree, locant: NodeId) -> Result {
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

fn standardize_locant(text: &str) -> Result<String> {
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

fn standardize_prime_position(locant: &str) -> String {
    if locant.contains('\'')
        && let Some(m) = numeric_letter_prime().captures(locant)
    {
        return format!("{}{}{}", &m[1], &m[3], &m[2]);
    }
    locant.to_string()
}

fn is_element_symbol(text: &str) -> bool {
    element_symbol()
        .find(text)
        .is_some_and(|m| m.start() == 0 && m.end() == text.len())
}

/// `N,N-di` style: an element symbol after a multiplier joins its locants.
fn convert_to_element_style_locant(tree: &mut Tree, locant: NodeId) -> Result {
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

fn split_into_locants(text: &str) -> Vec<String> {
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

fn convert_ortho_meta_para(tree: &mut Tree, sub: NodeId) -> Result {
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

fn is_two_locants(tree: &Tree, locant: NodeId) -> Result<bool> {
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

fn form_alkane_stems(tree: &mut Tree, sub: NodeId) -> Result {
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

fn process_alkane_stem_modifiers(tree: &mut Tree, sub: NodeId) -> Result {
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
        let mut labels = "none".to_string();
        let mut smiles = match kind.as_str() {
            "normal" => {
                if (length == 1 || length == 2) && text == "n-" {
                    let locant = tree.create("locant", "N");
                    tree.insert_before(alkane, locant);
                }
                continue;
            }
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
        if is_amyl {
            smiles = format!("{}{smiles}", slice(&old, 0, 1)?);
        }
        tree.set_attr(alkane, "value", smiles);
        tree.set_attr(alkane, "labels", labels);
        tree.remove_attr(alkane, "usableAsAJoiner");
    }
    Ok(())
}

fn process_heterogeneous_hydrides(tree: &mut Tree, sub: NodeId) -> Result {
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
        if some(tree.attr(m, "type"))? == "group" {
            continue;
        }
        let first = some(tree.next_sibling(m))?;
        if tree.name(first) != "heteroatom" {
            continue;
        }
        let Some(second) = tree.next_sibling(first) else {
            continue;
        };
        if tree.name(second) != "heteroatom" {
            continue;
        }
        let Some(unsaturator) = tree.next_sibling_ignoring(second, &["locant", "multiplier"])
        else {
            continue;
        };
        if tree.name(unsaturator) == "unsaturator" {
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
        } else if tree.value(unsaturator) == "an"
            && attr_is(tree, unsaturator, "subType", "hantzschWidman")
        {
            let expected = number(tree, m)? + 1;
            let located = tree.previous_sibling(m).is_some_and(|l| {
                tree.name(l) == "locant" && expected == locant_count(tree, l) as i64
            });
            if !located {
                let a = value_attr(tree, first)?;
                let b = value_attr(tree, second)?;
                if hw_priority(first_element(&b)?)? > hw_priority(first_element(&a)?)? {
                    return fail(
                        "heterogeneous hydride with alternating atoms misparsed as a Hantzch-widman ring",
                    );
                }
            }
        }
    }
    Ok(())
}

fn check_ambiguity_with_hw_ring(first: &str, second: &str) -> Result {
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

fn process_indicated_hydrogens(tree: &mut Tree, sub: NodeId) -> Result {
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

// ---------------------------------------------------------------- stereochemistry

fn process_stereochemistry(tree: &mut Tree, sub: NodeId) -> Result {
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
enum Group {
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

fn process_stereo_bracket(tree: &mut Tree, bracket: NodeId) -> Result {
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

fn add_stereo_descriptor(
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

fn greek_letter(text: &str) -> Result<&'static str> {
    match text.bytes().next().map(|c| c.to_ascii_lowercase()) {
        Some(b'a') => Ok("alpha"),
        Some(b'b') => Ok("beta"),
        Some(b'x') => Ok("xi"),
        _ => fail("Malformed alpha/beta stereochemistry element"),
    }
}

/// `(RS)-and-(SR)` to one bracket.
fn normalise_binary_brackets(input: &str) -> Result<String> {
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

fn split_stereo_descriptors(bracket: &str) -> Result<Vec<String>> {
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
fn assign_previous_locant(tree: &mut Tree, term: NodeId) -> bool {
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

fn assign_endo_exo_locant(tree: &mut Tree, term: NodeId) {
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

fn process_alpha_beta(tree: &mut Tree, term: NodeId) -> Result {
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

fn process_relative_cis_trans(tree: &mut Tree, term: NodeId) -> Result {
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
fn duplicate_locants_before_ene(tree: &mut Tree, terms: &[NodeId]) -> Result {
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

// ---------------------------------------------------------------- suffixes

fn process_suffix_prefixes(tree: &mut Tree, sub: NodeId) -> Result {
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

fn process_infixes(tree: &mut Tree, sub: NodeId) -> Result {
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

fn process_infix(tree: &mut Tree, infix: NodeId) -> Result {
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

fn close_bracket_before(tree: &Tree, open: NodeId, suffix: NodeId) -> Option<NodeId> {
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

fn orient_peroxo_by_symbols(tree: &mut Tree, symbols: NodeId) -> Result {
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

fn orient_peroxo(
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

fn orient_peroxo_by_ester_locants(tree: &mut Tree, peroxo: NodeId) -> Result {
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

fn ester_chalcogen_pair(tree: &Tree, infix: NodeId) -> Option<(String, String)> {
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

fn check_peroxo_bracket(tree: &Tree, open: NodeId) -> Result {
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

fn process_lambda_convention(tree: &mut Tree, sub: NodeId) -> Result {
    let lambdas = tree.children_named(sub, "lambdaConvention");
    let fused = !lambdas.is_empty() && tree.children_named(sub, "group").len() > 1;
    for el in lambdas {
        let text = tree.value(el);
        let mut values: Vec<String> = java_split(without_dash(&text), ',')
            .into_iter()
            .map(str::to_string)
            .collect();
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
        if values.len() as i64 == heteroatoms {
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
        let mut atoms = Vec::new();
        if to_heteroatoms {
            let mut multiplier = None;
            let mut current = tree.next_sibling(el);
            while let Some(next) = current {
                match tree.name(next) {
                    "heteroatom" => {
                        atoms.push(next);
                        if let Some(m) = multiplier.take() {
                            let count = number(tree, m)?;
                            if count > values.len() as i64 {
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
        }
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

// ---------------------------------------------------------------- brackets

fn find_and_structure_brackets(
    tree: &mut Tree,
    subs: &[NodeId],
    brackets: &mut Vec<NodeId>,
) -> Result {
    let mut level = 0i32;
    let mut open = None;
    let mut nested = false;
    for &sub in subs {
        for child in tree.children(sub).to_vec() {
            match tree.name(child) {
                "openbracket" => {
                    level += 1;
                    if open.is_none() {
                        open = Some(child);
                    } else {
                        nested = true;
                    }
                }
                "closebracket" => {
                    level -= 1;
                    if level == 0 {
                        let bracket = structure_bracket(tree, some(open)?, child)?;
                        brackets.push(bracket);
                        if nested {
                            if brackets.len() > 200 {
                                return fail("Too many brackets");
                            }
                            let inner = tree.descendants_among(bracket, &["substituent", "root"]);
                            find_and_structure_brackets(tree, &inner, brackets)?;
                        }
                        open = None;
                        nested = false;
                    }
                }
                _ => {}
            }
        }
    }
    if level != 0 {
        return fail("Brackets do not match");
    }
    Ok(())
}

fn structure_bracket(tree: &mut Tree, open: NodeId, close: NodeId) -> Result<NodeId> {
    let bracket = tree.create("bracket", "");
    let mut current = some(tree.parent(open))?;
    tree.insert_before(current, bracket);
    loop {
        let first = *some(tree.children(current).first())?;
        if first == open {
            break;
        }
        tree.detach(first);
        tree.add_child(bracket, first);
    }
    let last = some(tree.parent(close))?;
    while current != last {
        let next = tree.next_sibling(current);
        tree.detach(current);
        tree.add_child(bracket, current);
        current = next.ok_or_else(|| Error::new("Brackets within a word do not match"))?;
    }
    tree.detach(current);
    tree.add_child(bracket, current);
    let mut rest = tree.next_sibling(close);
    while let Some(el) = rest {
        rest = tree.next_sibling(el);
        tree.detach(el);
        tree.add_child(bracket, el);
    }
    tree.detach(open);
    tree.detach(close);
    Ok(bracket)
}

// ---------------------------------------------------------------- rings

fn ring_closure(number: i64) -> String {
    if number > 9 {
        format!("%{number}")
    } else {
        number.to_string()
    }
}

/// The ring system of a multiplied stem, e.g. `pentacene` or `[8]annulene`.
fn process_hydrocarbon_rings(tree: &mut Tree, sub: NodeId) -> Result {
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

fn replace_with_ring(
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

fn fused_series_smiles(class: &str, n: i64) -> Result<String> {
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

fn handle_suffix_irregularities(tree: &mut Tree, sub: NodeId) -> Result {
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
fn handle_ylium(tree: &mut Tree, suffix: NodeId) -> Result {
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

fn handle_nitrolic_acid(tree: &mut Tree, sub: NodeId, suffix: NodeId) -> Result {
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

fn detect_alkane_bridges(tree: &mut Tree, group: NodeId) -> Result {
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

fn process_phane_skeleton(tree: &mut Tree, group: NodeId) -> Result {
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

fn process_rings(tree: &mut Tree, group: NodeId) -> Result {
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

struct SpiroBridge {
    length: i64,
    locant: Option<i64>,
    superscripted: bool,
}

fn spiro_bridges(text: &str) -> Result<Vec<SpiroBridge>> {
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
fn ring_opening_position(smiles: &str, locant: i64) -> Result<usize> {
    let position = smiles
        .match_indices('C')
        .nth(some(usize::try_from(locant - 1).ok())?);
    match position {
        Some((at, _)) => Ok(at + 1),
        None => fail("Unable to find atom indicated by superscript in spiro descriptor"),
    }
}

fn process_spiro(tree: &mut Tree, chain: NodeId, spiro: NodeId) -> Result {
    let value = tree.value(spiro);
    let mut bridges = spiro_bridges(without_dash(&value))?;
    let mut spiros = 1i64;
    if let Some(m) = tree.previous_sibling(spiro)
        && tree.name(m) == "multiplier"
        && attr_is(tree, m, "type", "basic")
    {
        spiros = number(tree, m)?;
        tree.detach(m);
    }
    let superscripts = bridges.iter().any(|b| b.superscripted);
    let mut carbons: i64 = bridges.iter().map(|b| b.length).sum::<i64>() + spiros;
    let expected = some(tree.attr(chain, "value"))?.len() as i64;
    if carbons != expected {
        if carbons > expected && bridges.len() > 2 && !superscripts {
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

/// Turn a chain group into a ring with the given SMILES.
fn make_ring(tree: &mut Tree, chain: NodeId, smiles: String) {
    tree.set_attr(chain, "value", smiles);
    tree.set_attr(chain, "type", "ring");
    tree.remove_attr(chain, "usableAsAJoiner");
}

struct Bridge {
    length: i64,
    /// Attachment positions and ring closure labels of a secondary bridge.
    ends: Option<[(i64, i64); 2]>,
}

/// The atoms of the SMILES of an unbranched chain.
fn chain_atoms(smiles: &str) -> Result<std::collections::VecDeque<String>> {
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

fn von_baeyer_bridges(text: &str, chain_length: i64) -> Result<Vec<Bridge>> {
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

fn process_von_baeyer(tree: &mut Tree, chain: NodeId, bracket: NodeId) -> Result {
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
    let mut locations: std::collections::HashMap<i64, Vec<i64>> = Default::default();
    for bridge in &bridges {
        if let Some(ends) = bridge.ends {
            for (position, label) in ends {
                locations.entry(position).or_default().push(label);
            }
        }
    }
    let closures = |smiles: &mut String, atom: i64| {
        for &label in locations.get(&atom).into_iter().flatten() {
            smiles.push_str(&ring_closure(label));
        }
    };
    let take = |atoms: &mut std::collections::VecDeque<String>| some(atoms.pop_front());

    let mut smiles = String::new();
    let mut atom = 1i64;
    for (at, bridge) in bridges.iter().take(3).enumerate() {
        if at == 0 {
            smiles.push_str(&take(&mut atoms)?);
            smiles.push('1');
            closures(&mut smiles, atom);
            smiles.push('(');
        }
        for _ in 0..bridge.length {
            atom += 1;
            smiles.push_str(&take(&mut atoms)?);
            closures(&mut smiles, atom);
        }
        match at {
            0 => {
                atom += 1;
                smiles.push_str(&take(&mut atoms)?);
                smiles.push('2');
                closures(&mut smiles, atom);
            }
            1 => smiles.push_str("1)"),
            _ => smiles.push('2'),
        }
    }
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
                smiles.push_str(&take(&mut atoms)?);
                if i == 0 {
                    smiles.push_str(&ring_closure(labels[0]));
                }
                closures(&mut smiles, atom);
            }
            smiles.push_str(&ring_closure(labels[1]));
        }
        if !dependent.is_empty() && dependent.len() == secondary.len() {
            return fail("Unable to resolve all dependent bridges");
        }
        secondary = dependent;
    }
    make_ring(tree, chain, smiles);
    tree.detach(bracket);
    Ok(())
}

fn process_cyclised_chain(tree: &mut Tree, chain: NodeId, cyclo: NodeId) -> Result {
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
fn join_alkylenedioxy(tree: &mut Tree, group: NodeId, value: &str) -> Result {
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

fn parent_word_rule(tree: &Tree, mut id: NodeId) -> Result<NodeId> {
    loop {
        id = some(tree.parent(id))?;
        if tree.name(id) == "wordRule" {
            return Ok(id);
        }
    }
}

/// `diethylene glycol`, `triethylenetetramine`, `dipropylene glycol`.
fn expand_polyalkylene(tree: &mut Tree, group: NodeId, value: &str) -> Result {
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

/// A locant and added hydrogen implied by e.g. `anthrone`.
fn handle_anthrone_like(tree: &mut Tree, group: NodeId, value: &str) -> Result {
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
fn handle_complex_anion(tree: &mut Tree, group: NodeId, value: &str) -> Result {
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
    let protons = |anion: &str, count: usize| {
        if acid {
            format!("{anion}{}", ".[H+]".repeat(count))
        } else {
            anion.to_string()
        }
    };
    let mut smiles = None;
    let mut used_substituent = false;
    if children.len() == 1
        && tree.name(first) == "group"
        && matches!(tree.value(first).as_str(), "fluoro" | "fluor")
    {
        smiles = if value == "bor" {
            Some(protons("F[B-](F)(F)F", 1))
        } else if value == "antimon" {
            Some(protons("F[Sb-](F)(F)(F)(F)F", 1))
        } else if value.starts_with("silicic") || value.starts_with("silicat") {
            Some(protons("F[Si|6-2](F)(F)(F)(F)F", 2))
        } else {
            None
        };
        used_substituent = smiles.is_some();
    } else if tree.name(first) == "multiplier" {
        let count = value_attr(tree, first)?;
        let six = count == "6";
        smiles = if value == "bor" {
            (count == "4" || (count == "3" && tree.previous_sibling(substituent).is_some()))
                .then(|| protons("[B-]", 1))
        } else if value == "antimon" && six {
            Some(protons("[Sb-]", 1))
        } else if value == "arsen" && six {
            Some(protons("[As-]", 1))
        } else if value.starts_with("phosph") && six {
            Some(protons("[P-]", 1))
        } else if value.starts_with("silic") && six {
            Some(protons("[Si|6-2]", 2))
        } else {
            None
        };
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

/// The last group of the substituent before `sub`.
fn last_group_before(tree: &Tree, sub: NodeId) -> Option<NodeId> {
    let previous = tree.previous_sibling(sub)?;
    tree.descendants_named(previous, "group").last().copied()
}

/// With several acid groups, `yl` means one `oyl` and the rest acids.
fn mark_multi_acid(tree: &mut Tree, acid: NodeId) -> Result {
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
fn handle_open_chain_prefix(tree: &mut Tree, group: NodeId, value: &str) -> Result {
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

fn handle_hydrogen_word(tree: &mut Tree, group: NodeId) -> Result {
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

fn handle_azo_like(tree: &mut Tree, group: NodeId) -> Result {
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

fn handle_coenzyme_a(tree: &mut Tree, group: NodeId) -> Result {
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

fn element_molecule(smiles: &str) -> Option<&'static str> {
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

fn handle_group_irregularities(tree: &mut Tree, group: NodeId) -> Result {
    let value = tree.value(group);
    if tree.attr(group, "functionalIDs").is_some()
        && (value.ends_with("ic") || value.ends_with("ous"))
        && tree.next_token(group, true).is_none()
    {
        return fail("\"acid\" not found after group");
    }
    let kind = tree.attr(group, "type").unwrap_or("").to_string();
    let sub_type = tree.attr(group, "subType").unwrap_or("").to_string();
    if sub_type == "ousIcAtom" && tree.next_token(group, false).is_none() {
        return fail("counter anion not found");
    }
    match value.as_str() {
        "thiophen" | "selenophen" | "tellurophen" => {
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
        }
        "chromen" => {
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
        }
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
        "phospho" => {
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
        }
        "hydrogen" => handle_hydrogen_word(tree, group)?,
        "acryl" => {
            if sub_type == "simpleSubstituent"
                && tree
                    .next_token(group, true)
                    .is_some_and(|n| tree.value(n) == "amid")
            {
                return fail("amide in acrylamide is not [NH2-]");
            }
        }
        "azo" | "azoxy" | "nno-azoxy" | "non-azoxy" | "onn-azoxy" | "diazoamino" | "hydrazo" => {
            handle_azo_like(tree, group)?;
        }
        "coenzyme a" | "coa" => handle_coenzyme_a(tree, group)?,
        "sphinganine" | "icosasphinganine" | "eicosasphinganine" | "phytosphingosine"
        | "sphingosine" | "sphinganin" | "icosasphinganin" | "eicosasphinganin"
        | "phytosphingosin" | "sphingosin" => {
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
        }
        "sel"
            if sub_type == "heteroStem"
                && tree.attr(group, "subsequentUnsemanticToken").is_none() =>
        {
            if let Some(en) = tree.next_sibling(group)
                && tree.name(en) == "unsaturator"
                && tree.value(en) == "en"
                && let Some(ium) = tree.next_sibling(en)
                && tree.name(ium) == "suffix"
                && tree.value(ium) == "ium"
            {
                return fail("This does not indicate a chain of selenium atoms");
            }
        }
        "keto" | "aldehydo" if sub_type == "simpleSubstituent" => {
            handle_open_chain_prefix(tree, group, &value)?;
        }
        "bor" | "antimon" | "arsen" | "phosphor" | "phosphate" | "phosphat" | "silicicacid"
        | "silicic acid" | "silicate" | "silicat" => handle_complex_anion(tree, group, &value)?,
        "pyruv" => {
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
        }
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
                    &value,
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
    if kind == "aminoAcid"
        && let Some(parent) = tree.parent(group)
        && let Some(acid) = last_group_before(tree, parent)
        && attr_is(tree, acid, "type", "acidStem")
    {
        mark_multi_acid(tree, acid)?;
    }
    Ok(())
}

fn move_detachable_replacements(tree: &mut Tree, bracket: NodeId) -> Result {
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
