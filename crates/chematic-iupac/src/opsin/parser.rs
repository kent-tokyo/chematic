//! `Parser`: a name to its candidate parse trees, best first.

use super::cas;
use super::lexicon::{NO_ELEMENT, Pattern, lexicon};
use super::tree::{NodeId, Tree};
use super::word_rules;
use super::words::{Reading, Word, tokenize};
use super::{Error, preprocess};

/// Most combinations of the readings of the words.
const MAX_COMBINATIONS: usize = 128;

/// Parse `name` as written by a user. Each tree has a `molecule` root.
pub fn parse(name: &str) -> Result<Vec<Tree>, Error> {
    let name = preprocess(name)?;
    let mut trees = parse_preprocessed(&name)?;
    // Fewer elements are preferred, and any word rule to a lone substituent.
    trees.sort_by_key(|tree| {
        let first = tree.first_child_named(NodeId::ROOT, "wordRule");
        let substituent = first.is_some_and(|w| tree.attr(w, "wordRule") == Some("substituent"));
        let (elements, childless) = tree.counts(NodeId::ROOT);
        (substituent, childless, elements)
    });
    Ok(trees)
}

/// `[1:2]` at the end of a name: the offset where it starts and the ratios.
fn stoichiometry(name: &str) -> Option<(usize, &str)> {
    let inner = name.strip_suffix([')', ']', '}'])?;
    let open = inner.rfind(['(', '[', '{'])?;
    let ratios = &inner[open + 1..];
    let mut count = 0;
    for part in ratios.split([':', '/']) {
        if part != "?" && (part.is_empty() || !part.bytes().all(|b| b.is_ascii_digit())) {
            return None;
        }
        count += 1;
    }
    if count < 2 {
        return None;
    }
    let start = if name[..open].ends_with(' ') {
        open - 1
    } else {
        open
    };
    Some((start, ratios))
}

fn ratios(text: &str) -> Result<Vec<u32>, Error> {
    let mut parts: Vec<&str> = text.split(':').collect();
    if parts.len() == 1 {
        parts = text.split('/').collect();
    }
    parts
        .iter()
        .map(|&part| match part {
            "?" => Ok(1),
            _ => part
                .parse::<u32>()
                .ok()
                .filter(|&r| r >= 1)
                .ok_or_else(|| Error::new(format!("Invalid stoichiometry ratio: {part}"))),
        })
        .collect()
}

fn parse_preprocessed(name: &str) -> Result<Vec<Tree>, Error> {
    let (name, components) = match stoichiometry(name) {
        Some((start, text)) => (&name[..start], Some(ratios(text)?)),
        None => (name, None),
    };
    // A CAS index name is put back in order when that works.
    let mut words = None;
    if name.contains(", ") {
        words = cas::uninvert(name)
            .and_then(|uninverted| tokenize(&uninverted, false))
            .unwrap_or(None);
    }
    let remove_spaces = words.is_none();
    let words = match words {
        Some(words) => words,
        None => tokenize(name, true)?.ok_or_else(|| Error::new(format!("{name} is unparsable")))?,
    };

    let mut combinations = 1;
    for word in &words {
        combinations *= word.readings.len();
        if combinations > MAX_COMBINATIONS {
            return Err(Error::new(
                "Too many different combinations of word interpretation are possible",
            ));
        }
    }
    let mut trees = Vec::new();
    let mut failure = None;
    for combination in 0..combinations {
        // The first word varies slowest and later readings come first.
        let mut rest = combination;
        let mut chosen = vec![0; words.len()];
        for (i, word) in words.iter().enumerate().rev() {
            chosen[i] = word.readings.len() - 1 - rest % word.readings.len();
            rest /= word.readings.len();
        }
        let (mut tree, groups) = build(name, &words, &chosen)?;
        let expected = components.as_ref().map(Vec::len);
        if word_rules::group(&mut tree, remove_spaces, expected, groups).is_err() {
            continue;
        }
        match finish(&mut tree, name, components.as_deref()) {
            Ok(()) => trees.push(tree),
            Err(error) => failure = Some(error),
        }
    }
    if trees.is_empty() {
        return Err(failure.unwrap_or_else(|| {
            Error::new(format!(
                "{name} could be parsed but the meaning of the words is unclear"
            ))
        }));
    }
    Ok(trees)
}

/// The tree of one reading per word, and the words of each mixture component.
fn build(name: &str, words: &[Word], chosen: &[usize]) -> Result<(Tree, Vec<Vec<NodeId>>), Error> {
    let mut tree = Tree::new("molecule");
    tree.set_attr(NodeId::ROOT, "name", name);
    let mut groups = Vec::new();
    let mut group = Vec::new();
    for (word, &i) in words.iter().zip(chosen) {
        let element = tree.create("word", "");
        tree.add_child(NodeId::ROOT, element);
        group.push(element);
        if word.ends_component {
            groups.push(std::mem::take(&mut group));
        }
        let value = word.text.strip_prefix('-').unwrap_or(&word.text);
        write_word(&mut tree, element, value, &word.readings[i])?;
    }
    if !group.is_empty() {
        groups.push(group);
    }
    Ok((tree, groups))
}

/// `Parser.writeWordXML`.
fn write_word(tree: &mut Tree, word: NodeId, value: &str, reading: &Reading) -> Result<(), Error> {
    let lexicon = lexicon();
    let kind = reading.word_type()?;
    tree.set_attr(word, "type", kind.as_str());
    tree.set_attr(word, "value", value);
    let mut last_chunk = word;
    for chunk in reading.chunks() {
        let element = tree.create("substituent", "");
        tree.add_child(word, element);
        last_chunk = element;
        let mut last_token: Option<NodeId> = None;
        for i in chunk {
            let text = reading.tokens[i].as_str();
            let symbol = &lexicon.symbols[usize::from(reading.symbols[i])];
            let index = match symbol.token_element(text) {
                Some(index) => index,
                None if !matches!(symbol.pattern, Pattern::None) => symbol.pattern_element,
                None => {
                    return Err(Error::new(format!(
                        "OPSIN bug: no element for token: {text}"
                    )));
                }
            };
            if index != NO_ELEMENT {
                let template = &lexicon.elements[usize::from(index)];
                let token = tree.create(template.tag, text);
                for &(name, value) in &template.attributes {
                    // A token may repeat an attribute of its list; OPSIN reads
                    // the first.
                    if tree.attr(token, name).is_none() {
                        tree.set_attr(token, name, value);
                    }
                }
                tree.add_child(element, token);
                last_token = Some(token);
            } else if let Some(token) = last_token
                && !text.is_empty()
            {
                let mut unread = tree
                    .attr(token, "subsequentUnsemanticToken")
                    .unwrap_or("")
                    .to_string();
                unread.push_str(text);
                tree.set_attr(token, "subsequentUnsemanticToken", unread);
            }
        }
    }
    match kind.as_str() {
        "full" => tree.set_name(last_chunk, "root"),
        "functionalTerm" => tree.set_name(last_chunk, "functionalTerm"),
        _ => {}
    }
    Ok(())
}

/// Stoichiometry and salt checks after the words are grouped.
fn finish(tree: &mut Tree, name: &str, components: Option<&[u32]>) -> Result<(), Error> {
    let rules = tree.children_named(NodeId::ROOT, "wordRule");
    if let Some(components) = components {
        if rules.len() != components.len() {
            return Err(Error::new(format!(
                "Component and stoichiometry mismatch: {} components but {} ratios",
                rules.len(),
                components.len()
            )));
        }
        for (&rule, ratio) in rules.iter().zip(components) {
            tree.set_attr(rule, "stoichiometry", ratio.to_string());
        }
    }
    if tree.attr(NodeId::ROOT, "isSalt").is_some() && rules.len() < 2 {
        return Err(Error::new(format!(
            "{name} is apparently a salt, but the name only contained one component"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rules(name: &str) -> Vec<String> {
        let trees = parse(name).expect("parses");
        trees[0]
            .children(NodeId::ROOT)
            .iter()
            .map(|&rule| trees[0].attr(rule, "wordRule").unwrap_or("").to_string())
            .collect()
    }

    #[test]
    fn groups_words_like_opsin() {
        assert_eq!(rules("ethanol"), ["simple"]);
        assert_eq!(rules("sodium chloride"), ["simple", "simple"]);
        assert_eq!(rules("acetic acid ethyl ester"), ["functionalClassEster"]);
        assert_eq!(rules("ethyl acetate"), ["ester"]);
        assert_eq!(rules("acetone oxime"), ["carbonylDerivative"]);
        assert_eq!(rules("benzene sulfonamide"), ["simple"]);
    }

    #[test]
    fn reads_cas_index_names_and_ratios() {
        let trees = parse("Acetic acid, 2-chloro-").expect("parses");
        assert_eq!(
            trees[0].attr(NodeId::ROOT, "name"),
            Some("Acetic acid, 2-chloro-")
        );
        assert_eq!(rules("sodium sulfate (2:1)"), ["simple", "simple"]);
        assert!(parse("sodium sulfate (1:1:1)").is_err());
        assert!(parse("notachemical").is_err());
        assert!(parse("").is_err());
    }
}
