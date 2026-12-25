//! `ComponentGenerator`: rewrite a parse tree before fragments are built, e.g.
//! locants are normalised, stereochemistry brackets are split, brackets are
//! nested and ring systems given by rule get their SMILES.

use std::sync::OnceLock;

use regex_lite::Regex;

use super::Error;
use super::tree::{NodeId, Tree};

mod groups;
mod infixes;
mod locants;
mod rings;
mod stereo;

use groups::*;
use infixes::*;
use locants::*;
use rings::*;
use stereo::*;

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
