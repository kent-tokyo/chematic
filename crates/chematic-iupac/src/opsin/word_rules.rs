//! `WordRules`: group the words of a name, as in functional class
//! nomenclature (`acetic acid ethyl ester`).

use super::Error;
use super::electronegativity::PAULING;
use super::tree::{NodeId, Tree};
use super::word_rule_table::WORD_RULES;
use super::words::WordType;

#[derive(Debug, Clone, Copy)]
pub(super) enum EndsWith {
    Acid,
    AteGroup,
}

/// The expressions of `endsWithRegex`, matched ignoring case.
#[derive(Debug, Clone, Copy)]
pub(super) enum Pattern {
    /// Ends with one of these, possibly followed by closing brackets.
    Endings(&'static [&'static str]),
    NotIcOrOus,
    /// `diacetic acid` or `diacetate`, possibly after `N,N-`.
    Diacetic,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct WordDescription {
    pub kind: WordType,
    pub value: Option<&'static str>,
    pub functional_type: Option<&'static str>,
    pub functional_subtype: Option<&'static str>,
    pub ends_with: Option<EndsWith>,
    pub pattern: Option<Pattern>,
    pub group_type: Option<&'static str>,
    pub group_subtype: Option<&'static str>,
}

impl WordDescription {
    pub(super) const ANY: WordDescription = WordDescription {
        kind: WordType::Full,
        value: None,
        functional_type: None,
        functional_subtype: None,
        ends_with: None,
        pattern: None,
        group_type: None,
        group_subtype: None,
    };
}

#[derive(Debug)]
pub(super) struct Rule {
    pub name: &'static str,
    pub kind: &'static str,
    pub words: &'static [WordDescription],
}

fn ends_with_any(text: &str, endings: &[&str]) -> bool {
    endings.iter().any(|e| text.ends_with(e))
}

impl Pattern {
    fn matches(self, value: &str) -> bool {
        let value = value.to_ascii_lowercase();
        match self {
            Pattern::Endings(endings) => {
                ends_with_any(value.trim_end_matches([']', ')', '}']), endings)
            }
            Pattern::NotIcOrOus => !ends_with_any(&value, &["ic", "ous"]),
            Pattern::Diacetic => {
                let rest = value.strip_prefix("n,n-").unwrap_or(&value);
                matches!(
                    rest,
                    "diacetic acid" | "diaceticacid" | "diacetat" | "diacetate"
                )
            }
        }
    }
}

fn electronegativity(element: &str) -> Option<f64> {
    PAULING.iter().find(|e| e.0 == element).map(|e| e.1)
}

/// `FragmentTools.isCovalent`.
fn is_covalent(a: &str, b: &str) -> bool {
    let (Some(a), Some(b)) = (electronegativity(a), electronegativity(b)) else {
        return false;
    };
    let half_sum = (a + b) / 2.0;
    half_sum >= 1.6 && (a - b).abs() < 1.76 * half_sum - 3.03
}

/// The element symbol of an elementary atom written as SMILES.
fn element_of_atom(smiles: &str) -> &str {
    if !smiles.starts_with('[') {
        return smiles;
    }
    let bytes = smiles.as_bytes();
    let end = bytes.len() - 1;
    match (1..end).find(|&i| bytes[i].is_ascii_alphabetic()) {
        Some(i) if i + 1 < end && bytes[i + 1].is_ascii_alphabetic() => &smiles[i..i + 2],
        Some(i) => &smiles[i..i + 1],
        None => smiles,
    }
}

/// The first element symbol in a SMILES string.
fn first_element(smiles: &str) -> &str {
    let bytes = smiles.as_bytes();
    match bytes.iter().position(|b| b.is_ascii_uppercase()) {
        Some(i) if bytes.get(i + 1).is_some_and(u8::is_ascii_lowercase) => &smiles[i..i + 2],
        Some(i) => &smiles[i..i + 1],
        None => "",
    }
}

fn bug(what: &str) -> Error {
    Error::new(format!("OPSIN bug: {what}"))
}

/// Group the words of `tree` (children of its root) into word rules. Each
/// entry of `groups` is a run of words between mixture delimiters.
pub(super) fn group(
    tree: &mut Tree,
    remove_spaces: bool,
    expected_components: Option<usize>,
    groups: Vec<Vec<NodeId>>,
) -> Result<(), Error> {
    let mut rules = Grouping {
        tree,
        remove_spaces,
        expected_components,
    };
    for mut words in groups {
        let mut i = 0;
        while i < words.len() {
            if rules.match_rule(&mut words, i)? {
                i = 0;
            } else {
                i += 1;
            }
        }
    }
    for &child in rules.tree.children(NodeId::ROOT) {
        if rules.tree.name(child) != "wordRule" {
            return Err(Error::new(format!(
                "Unable to assign wordRule to: {}",
                rules.tree.attr(child, "value").unwrap_or("")
            )));
        }
    }
    Ok(())
}

struct Grouping<'a> {
    tree: &'a mut Tree,
    remove_spaces: bool,
    expected_components: Option<usize>,
}

impl Grouping<'_> {
    fn attr(&self, id: NodeId, name: &str) -> &str {
        self.tree.attr(id, name).unwrap_or("")
    }

    fn is_type(&self, id: NodeId, kind: WordType) -> bool {
        self.attr(id, "type") == kind.as_str()
    }

    /// The last leaf below `word`.
    fn last_element(&self, word: NodeId) -> NodeId {
        let mut at = word;
        while let Some(&last) = self.tree.children(at).last() {
            at = last;
        }
        at
    }

    fn last_group(&self, word: NodeId) -> Option<NodeId> {
        let last = self.last_element(word);
        if self.tree.name(last) == "group" {
            return Some(last);
        }
        let parent = self.tree.parent(last)?;
        self.tree.children_named(parent, "group").last().copied()
    }

    fn ends_with(&self, word: NodeId, what: EndsWith) -> bool {
        let tree = &*self.tree;
        let mut last = self.last_element(word);
        while matches!(
            tree.name(last),
            "closebracket" | "structuralCloseBracket" | "isotopeSpecification"
        ) {
            match tree.previous_sibling(last) {
                Some(previous) => last = previous,
                None => return false,
            }
        }
        let functional_group = |id| tree.attr(id, "functionalIDs").is_some();
        match what {
            EndsWith::Acid => {
                let acid = |text: &str| {
                    let stem = text
                        .strip_suffix("acid")
                        .map_or(text, |s| s.strip_suffix(' ').unwrap_or(s));
                    ends_with_any(stem, &["ic", "ous"])
                };
                match tree.name(last) {
                    "suffix" => acid(self.attr(last, "value")),
                    "group" => {
                        functional_group(last)
                            && (acid(&tree.value(last)) || self.attr(last, "type") == "aminoAcid")
                    }
                    _ => false,
                }
            }
            EndsWith::AteGroup => {
                let ate =
                    |text: &str| ends_with_any(text, &["at", "it", "amid", "ate", "ite", "amide"]);
                if tree.name(last) == "group" {
                    return functional_group(last) && ate(&tree.value(last));
                }
                let mut suffix = Some(last).filter(|&l| tree.name(l) == "suffix");
                while let Some(at) = suffix {
                    let value = self.attr(at, "value");
                    // A glycoside suffix is not always the last one.
                    if (ate(value) && value != "olate") || value == "glycoside" {
                        return true;
                    }
                    let mut previous = tree.previous_sibling(at);
                    while previous.is_some_and(|p| tree.name(p) != "suffix") {
                        previous = previous.and_then(|p| tree.previous_sibling(p));
                    }
                    suffix = previous;
                }
                false
            }
        }
    }

    fn matches(&self, word: NodeId, wanted: &WordDescription) -> Result<bool, Error> {
        if !self.is_type(word, wanted.kind) {
            return Ok(false);
        }
        if wanted.functional_type.is_some() || wanted.functional_subtype.is_some() {
            if !self.is_type(word, WordType::FunctionalTerm) {
                return Ok(false);
            }
            let mut last = self.last_element(word);
            while matches!(
                self.tree.name(last),
                "closebracket" | "structuralCloseBracket"
            ) {
                last = self
                    .tree
                    .previous_sibling(last)
                    .ok_or_else(|| bug("no functional element in a functionalTerm"))?;
            }
            let differs = |wanted: Option<&str>, name| {
                wanted.is_some_and(|w| self.tree.attr(last, name) != Some(w))
            };
            if differs(wanted.functional_type, "type")
                || differs(wanted.functional_subtype, "subType")
            {
                return Ok(false);
            }
        }
        if wanted.ends_with.is_some_and(|e| !self.ends_with(word, e)) {
            return Ok(false);
        }
        let value = self.attr(word, "value");
        if wanted.value.is_some_and(|v| value.to_lowercase() != v) {
            return Ok(false);
        }
        if wanted.pattern.is_some_and(|p| !p.matches(value)) {
            return Ok(false);
        }
        let group_differs = |wanted: Option<&str>, name| {
            wanted.is_some_and(|w| {
                self.last_group(word)
                    .is_none_or(|g| self.tree.attr(g, name) != Some(w))
            })
        };
        Ok(!group_differs(wanted.group_type, "type")
            && !group_differs(wanted.group_subtype, "subType"))
    }

    /// Replace `words[i]` by a word rule holding it and the words after it.
    fn wrap(
        &mut self,
        words: &mut Vec<NodeId>,
        i: usize,
        count: usize,
        rule: &'static str,
        kind: &'static str,
    ) -> Result<(), Error> {
        let parent = self.tree.parent(words[i]).ok_or_else(|| bug("no parent"))?;
        let at = self
            .tree
            .position(words[i])
            .ok_or_else(|| bug("no index"))?;
        let element = self.tree.create("wordRule", "");
        let mut values = Vec::new();
        for word in words.drain(i..i + count) {
            self.tree.detach(word);
            self.tree.add_child(element, word);
            values.push(self.tree.attr(word, "value").unwrap_or("").to_string());
        }
        self.tree.set_attr(element, "type", kind);
        self.tree.set_attr(element, "wordRule", rule);
        self.tree.set_attr(element, "value", values.join(" "));
        self.tree.insert_child(parent, at, element);
        words.insert(i, element);
        Ok(())
    }

    fn match_rule(&mut self, words: &mut Vec<NodeId>, i: usize) -> Result<bool, Error> {
        'rules: for rule in WORD_RULES {
            let mut count = rule.words.len();
            if i + count > words.len() {
                continue;
            }
            for (j, wanted) in rule.words.iter().enumerate() {
                if !self.matches(words[i + j], wanted)? {
                    continue 'rules;
                }
            }
            let mut name = rule.name;
            match rule.name {
                "functionGroupAsGroup" => {
                    let functional = words[i + count - 1];
                    if self.attr(functional, "type") != "functionalTerm" || count > 2 {
                        return Err(bug("problem with functionGroupAsGroup"));
                    }
                    self.make_group(functional)?;
                    if count == 2 {
                        self.join(words, words[i], functional)?;
                        count = 1;
                    }
                    name = "simple";
                }
                "carbonylDerivative" | "acidReplacingFunctionalGroup" => {
                    // A substituent locants onto the functional term, as in
                    // `acetone 4,4-diphenylsemicarbazone`.
                    let mut j = 1;
                    while j + 1 < count {
                        if self.is_type(words[i + j], WordType::Substituent) {
                            self.join(words, words[i + j], words[i + j + 1])?;
                            count -= 1;
                            let word = words[i + j];
                            let term = self.only(word, "functionalTerm")?;
                            self.tree.set_name(term, "root");
                            let group = self.only(term, "functionalGroup")?;
                            self.tree.set_name(group, "group");
                            self.tree.set_attr(word, "type", "full");
                        }
                        j += 1;
                    }
                }
                "additionCompound" | "oxide" => {
                    // Is the second word a counter ion rather than bonded?
                    let first = words[i];
                    let mut atoms = self.tree.descendants_named(first, "group");
                    atoms.retain(|&g| self.tree.attr(g, "type") == Some("elementaryAtom"));
                    if let [atom] = atoms[..] {
                        let smiles = self.attr(atom, "value").to_string();
                        let element = element_of_atom(&smiles);
                        if rule.name == "oxide" {
                            if count != 2 {
                                return Err(bug("problem with oxide"));
                            }
                            let oxide = words[i + 1];
                            let other = self.element_of_word(oxide)?;
                            if !is_covalent(element, &other) || element == "Ag" || element == "Au" {
                                let group = self.make_group(oxide)?;
                                self.set_oxide_smiles(group, atom)?;
                                self.wrap(words, i, 1, "simple", "full")?;
                                continue 'rules;
                            }
                        } else {
                            for j in 1..count {
                                let other = self.element_of_word(words[i + j])?;
                                if is_covalent(element, &other) {
                                    continue;
                                }
                                let halogen =
                                    matches!(other.as_str(), "F" | "Cl" | "Br" | "I" | "At" | "Ts");
                                let mut bonded = false;
                                if halogen && count == 2 {
                                    let heavy = matches!(other.as_str(), "Cl" | "Br" | "I");
                                    let word = words[i + j];
                                    bonded = match element {
                                        // Grignard reagents.
                                        "Mg" => self.tree.children(first).len() > 1,
                                        "Al" => heavy,
                                        "Ti" => heavy && self.state_is(atom, word, 4)?,
                                        "V" => other == "Cl" && self.state_is(atom, word, 4)?,
                                        "Zr" | "Hf" => {
                                            other == "Br" && self.state_is(atom, word, 4)?
                                        }
                                        "U" => {
                                            matches!(other.as_str(), "F" | "Cl")
                                                && self.state_is(atom, word, 6)?
                                        }
                                        "Np" | "Pu" => {
                                            other == "F" && self.state_is(atom, word, 6)?
                                        }
                                        _ => false,
                                    };
                                } else if matches!(other.as_str(), "H" | "C") && count == 2 {
                                    bonded = element == "Al";
                                }
                                if !bonded {
                                    continue 'rules;
                                }
                            }
                        }
                    }
                }
                "potentialAlcoholEster" => {
                    if self.expected_components == Some(self.tree.children(NodeId::ROOT).len()) {
                        continue;
                    }
                    let last = i + count - 1;
                    if self.tree.attr(words[last], "isSalt").is_some() {
                        continue;
                    }
                    if let Some(&next) = words.get(last + 1)
                        && self.is_type(next, WordType::FunctionalTerm)
                        && self.attr(next, "value").eq_ignore_ascii_case("salt")
                    {
                        continue;
                    }
                }
                "monovalentFunctionalGroup" => {
                    let last = self.tree.value(self.last_element(words[0]));
                    if last == "oxy" || last == "oxo" {
                        return Err(Error::new(format!(
                            "{}{} is unlikely to be intended to be a molecule",
                            self.tree.value(words[0]),
                            self.tree.value(words[1])
                        )));
                    }
                }
                _ => {}
            }
            self.wrap(words, i, count, name, rule.kind)?;
            return Ok(true);
        }
        self.no_rule(words, i)
    }

    fn no_rule(&mut self, words: &mut Vec<NodeId>, i: usize) -> Result<bool, Error> {
        let first = words[i];
        let is_word = self.tree.name(first) == "word";
        if is_word && self.is_type(first, WordType::Full) {
            self.wrap(words, i, 1, "simple", "full")?;
            return Ok(false);
        } else if self.remove_spaces && self.is_type(first, WordType::Substituent) {
            // `2-ethyl toluene` is `2-ethyltoluene`.
            if let Some(&next) = words.get(i + 1)
                && (self.is_type(next, WordType::Full) || self.is_type(next, WordType::Substituent))
            {
                self.join(words, first, next)?;
                return Ok(true);
            }
        } else if self.is_type(first, WordType::FunctionalTerm)
            && self.attr(first, "value").eq_ignore_ascii_case("salt")
        {
            let previous = i
                .checked_sub(1)
                .map(|p| words[p])
                .ok_or_else(|| Error::new("The word salt appeared in an unexpected location"))?;
            self.tree.set_attr(previous, "isSalt", "yes");
            words.remove(i);
            self.tree.detach(first);
            self.tree.set_attr(NodeId::ROOT, "isSalt", "yes");
            return Ok(true);
        }
        if words.len() == 1
            && i == 0
            && is_word
            && self.is_type(first, WordType::Substituent)
            && self.attr(first, "value").eq_ignore_ascii_case("dihydrogen")
        {
            self.make_dihydrogen(first);
            return Ok(true);
        }
        Ok(false)
    }

    fn only(&self, id: NodeId, name: &str) -> Result<NodeId, Error> {
        match self.tree.descendants_named(id, name)[..] {
            [one] => Ok(one),
            _ => Err(bug(&format!("expected one {name}"))),
        }
    }

    /// Append `second` to the last substituent of `first`.
    fn join(
        &mut self,
        words: &mut Vec<NodeId>,
        first: NodeId,
        second: NodeId,
    ) -> Result<(), Error> {
        words.retain(|&w| w != second);
        self.tree.detach(second);
        let last = self
            .tree
            .children_named(first, "substituent")
            .last()
            .copied()
            .ok_or_else(|| bug("substituent element not found"))?;
        let ends_with_hyphen = self
            .tree
            .children(last)
            .last()
            .is_some_and(|&c| self.tree.name(c) == "hyphen");
        if !ends_with_hyphen {
            let hyphen = self.tree.create("hyphen", "-");
            self.tree.add_child(last, hyphen);
        }
        for element in self.tree.children(second).to_vec().into_iter().rev() {
            self.tree.detach(element);
            self.tree.insert_after(last, element);
        }
        if self.is_type(second, WordType::Full) {
            self.tree.set_attr(first, "type", "full");
        }
        let value = format!(
            "{}{}",
            self.attr(first, "value"),
            self.attr(second, "value")
        );
        self.tree.set_attr(first, "value", value);
        Ok(())
    }

    /// Turn a functional term into a full word, as for `chloride` alone.
    fn make_group(&mut self, word: NodeId) -> Result<NodeId, Error> {
        self.tree.set_attr(word, "type", "full");
        let term = self.only(word, "functionalTerm")?;
        self.tree.set_name(term, "root");
        let groups = self.tree.children_named(term, "functionalGroup");
        let [group] = groups[..] else {
            return Err(bug("expected one functionalGroup"));
        };
        self.tree.set_name(group, "group");
        self.tree.set_attr(group, "type", "simpleGroup");
        // OPSIN adds a second `subType` here and goes on reading the first.
        if self.tree.attr(group, "subType").is_none() {
            self.tree.set_attr(group, "subType", "simpleGroup");
        }
        Ok(group)
    }

    fn make_dihydrogen(&mut self, word: NodeId) {
        self.tree.set_attr(word, "type", "full");
        for child in self.tree.children(word).to_vec() {
            self.tree.detach(child);
        }
        let root = self.tree.create("root", "");
        let group = self.tree.create("group", "dihydrogen");
        self.tree.set_attr(group, "type", "simpleGroup");
        self.tree.set_attr(group, "subType", "simpleGroup");
        self.tree.set_attr(group, "value", "[H][H]");
        self.tree.add_child(root, group);
        self.tree.add_child(word, root);
    }

    /// `[O-2]`, or `[O-][O-]` for a multiplied oxide of an element with no
    /// oxidation state above two.
    fn set_oxide_smiles(&mut self, group: NodeId, atom: NodeId) -> Result<(), Error> {
        let multiplier = self
            .tree
            .previous_sibling(group)
            .filter(|&p| self.tree.name(p) == "multiplier");
        let mut chain = None;
        if let Some(multiplier) = multiplier {
            let count: usize = self
                .attr(multiplier, "value")
                .parse()
                .map_err(|_| bug("multiplier value"))?;
            let high = self
                .tree
                .attr(atom, "commonOxidationStatesAndMax")
                .and_then(|v| v.split(':').nth(1))
                .and_then(|v| v.parse::<i32>().ok());
            if count > 1 && high.is_none_or(|h| h <= 2) {
                chain = Some((multiplier, count));
            }
        }
        let smiles = self.attr(group, "value");
        let element = match smiles {
            "O" => "O",
            "S" => "S",
            _ if smiles.starts_with("[Se") => "Se",
            _ if smiles.starts_with("[Te") => "Te",
            _ => return Err(bug("unexpected smiles for an oxide")),
        };
        let new = match chain {
            Some((multiplier, count)) => {
                self.tree.detach(multiplier);
                let middle = format!("[{element}]").repeat(count.saturating_sub(2));
                format!("[{element}-]{middle}[{element}-]")
            }
            None => format!("[{element}-2]"),
        };
        self.tree.set_attr(group, "value", new);
        Ok(())
    }

    fn element_of_word(&self, word: NodeId) -> Result<String, Error> {
        let group = self.only(word, "functionalGroup")?;
        Ok(first_element(self.attr(group, "value")).to_string())
    }

    /// Whether the multiplier of the other word, or the oxidation number of
    /// the atom, is `expected`.
    fn state_is(&self, atom: NodeId, word: NodeId, expected: u32) -> Result<bool, Error> {
        let group = self.only(word, "functionalGroup")?;
        let found = match self.tree.previous_sibling(group) {
            Some(p) if self.tree.name(p) == "multiplier" => Some(p),
            _ => self
                .tree
                .next_sibling(atom)
                .filter(|&n| self.tree.name(n) == "oxidationNumberSpecifier"),
        };
        Ok(found.is_some_and(|f| self.attr(f, "value").parse() == Ok(expected)))
    }
}
