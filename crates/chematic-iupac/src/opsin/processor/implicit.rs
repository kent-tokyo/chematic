//! Brackets a name leaves out.

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::chem::FragId;
use super::super::tree::NodeId;
use super::nav::{bracket_of, next_group, preceding_substituents};

type Result<T> = std::result::Result<T, Error>;

const CARBON: u8 = 6;
const SILICON: u8 = 14;

fn missing() -> Error {
    Error::new("Missing element while bracketing")
}

/// `N`, `O'`, `N5`, `O4a'` and the like.
pub(crate) fn is_element_or_amino_acid_locant(locant: &str) -> bool {
    let b = locant.as_bytes();
    let mut i = 0;
    if !b.first().is_some_and(u8::is_ascii_uppercase) {
        return false;
    }
    i += 1;
    if b.get(i).is_some_and(u8::is_ascii_lowercase) {
        i += 1;
    }
    while b.get(i) == Some(&b'\'') {
        i += 1;
    }
    let digits = |i: &mut usize| {
        let start = *i;
        while b.get(*i).is_some_and(u8::is_ascii_digit) {
            *i += 1;
        }
        *i > start
    };
    if digits(&mut i) {
        if b.get(i) == Some(&b'^') {
            i += 1;
            if !digits(&mut i) {
                return false;
            }
        }
        if b.get(i).is_some_and(u8::is_ascii_lowercase) {
            i += 1;
        }
        while b.get(i) == Some(&b'\'') {
            i += 1;
        }
    }
    i == b.len()
}

/// The joiner being considered for an implicit bracket.
struct JoinedPrefix {
    substituent: NodeId,
    frag: FragId,
    expected: i64,
    per_halo: bool,
}

struct JoinerCandidate {
    group: NodeId,
    frag: FragId,
    expected: i64,
    before: NodeId,
    last_group: NodeId,
}

struct MovedLocants {
    stereo: Vec<NodeId>,
    locant_related: Vec<NodeId>,
    move_locants: bool,
    new_locant_value: Option<String>,
}

impl BuildState {
    pub(crate) fn bracket_amino_acids(&mut self, groups: &[NodeId], brackets: &mut Vec<NodeId>) {
        for &group in groups.iter().rev() {
            let tree = &mut self.mol.tree;
            if tree.attr(group, "type") != Some("aminoAcid") || next_group(tree, group).is_none() {
                continue;
            }
            if tree
                .previous_sibling_ignoring(group, &["multiplier"])
                .is_some_and(|l| tree.name(l) == "locant")
            {
                continue;
            }
            let Some(sub) = tree.parent(group) else {
                continue;
            };
            let mut elements = preceding_substituents(tree, sub);
            let (Some(&first), Some(parent)) = (elements.first(), tree.parent(sub)) else {
                continue;
            };
            let index = tree.children(parent).iter().position(|&c| c == first);
            elements.push(sub);
            let bracket = bracket_of(tree, &elements);
            tree.insert_child(parent, index.unwrap_or(0), bracket);
            brackets.push(bracket);
        }
    }

    /// Whether `locant` exists on something the substituent could be on.
    pub(crate) fn locant_on_potential_root(&self, start: NodeId, locant: &str) -> Result<bool> {
        let mut found_sibling = false;
        for recurse_into_explicit in [false, true] {
            // Explicit brackets are only entered when nothing else was there.
            if recurse_into_explicit && found_sibling {
                break;
            }
            let tree = &self.mol.tree;
            let mut stack = vec![start];
            let mut first_pass = true;
            while let Some(current) = stack.pop() {
                let parent = tree.parent(current).ok_or_else(missing)?;
                let children = tree.children(parent);
                let index = children.iter().position(|&c| c == current);
                for (i, &sibling) in children.iter().enumerate() {
                    if !matches!(tree.name(sibling), "bracket" | "substituent" | "root")
                        || (first_pass && Some(i) <= index)
                    {
                        continue;
                    }
                    if tree.name(sibling) == "bracket" {
                        if !recurse_into_explicit && tree.attr(sibling, "type").is_none() {
                            continue;
                        }
                        stack.push(*tree.children(sibling).first().ok_or_else(missing)?);
                    } else if self.group_has_locant(sibling, locant)? {
                        return Ok(true);
                    }
                    found_sibling = true;
                }
                first_pass = false;
            }
        }
        Ok(false)
    }

    fn group_has_locant(&self, sub: NodeId, locant: &str) -> Result<bool> {
        let tree = &self.mol.tree;
        let group = tree.first_child_named(sub, "group").ok_or_else(missing)?;
        let has = |f: FragId| self.mol.atom_by_locant(f, locant).is_some();
        if has(self.mol.group_frag(group)?) {
            return Ok(true);
        }
        if let Some(suffixes) = self.mol.suffix_frags.get(&group)
            && suffixes.iter().any(|&f| has(f))
        {
            return Ok(true);
        }
        let mut next = tree.next_sibling(group);
        while let Some(n) = next {
            if tree.name(n) == "conjunctiveSuffixGroup" && has(self.mol.group_frag(n)?) {
                return Ok(true);
            }
            next = tree.next_sibling(n);
        }
        Ok(false)
    }

    fn is_alkane_stem(&self, group: NodeId) -> bool {
        let tree = &self.mol.tree;
        tree.attr(group, "type") == Some("chain")
            && tree.attr(group, "subType") == Some("alkaneStem")
    }

    fn is_potential_alkyl(&self, group: NodeId) -> bool {
        self.is_alkane_stem(group) || self.mol.tree.attr(group, "type") == Some("acidStem")
    }

    fn is_simple_alkyl(&self, group: NodeId) -> bool {
        let tree = &self.mol.tree;
        self.is_alkane_stem(group)
            && tree
                .next_sibling_named(group, "suffix")
                .is_some_and(|s| tree.value(s) == "yl")
    }

    fn is_simple_alkane(&self, root: NodeId) -> bool {
        let tree = &self.mol.tree;
        let &[group, suffix] = tree.children(root) else {
            return false;
        };
        tree.name(root) == "root"
            && tree.name(group) == "group"
            && self.is_alkane_stem(group)
            && tree.name(suffix) == "unsaturator"
            && tree.attr(suffix, "value") == Some("1")
    }

    fn frag_has_locants(&self, frag: FragId, locants: &str) -> bool {
        locants
            .split(',')
            .all(|l| self.mol.atom_by_locant(frag, l).is_some())
    }

    /// Whether two alkyls are written one after the other to be joined.
    fn end_to_end_alkyls(
        &self,
        group: NodeId,
        preceding: NodeId,
        preceding_sub: NodeId,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        if !self.is_potential_alkyl(group) || !self.is_potential_alkyl(preceding) {
            return Ok(false);
        }
        if tree
            .next_sibling_named(preceding, "suffix")
            .and_then(|s| self.mol.group_frags.get(&s))
            .is_some_and(|&f| !self.mol.frag(f).out_atoms.is_empty())
        {
            return Ok(false);
        }
        let mut found = None;
        for &child in tree.children(preceding_sub) {
            match tree.name(child) {
                "locant" => {
                    let multiplier = tree
                        .next_sibling(child)
                        .filter(|&n| tree.name(n) == "multiplier");
                    found = Some((child, multiplier));
                    break;
                }
                "stereoChemistry" => {}
                _ => break,
            }
        }
        let Some((locant, multiplier)) = found else {
            return Ok(true);
        };
        let values = tree.value(locant);
        let count = multiplier.map(|m| self.multiplier_value(m)).transpose()?;
        if !self.frag_has_locants(self.mol.group_frag(group)?, &values)
            && count.is_none_or(|c| c == values.split(',').count())
            && self.is_simple_alkyl(group)
            && self.is_simple_alkyl(preceding)
        {
            return Ok(true);
        }
        if count == Some(2)
            && let Some(next) = next_group(tree, group)
        {
            let frag = self.mol.group_frag(next)?;
            if let &[only] = &self.mol.frag(frag).atoms[..]
                && self.mol.atom(only).element == SILICON
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether `dimethyl` before `silane` goes to the silicon.
    fn prefix_belongs_to_mononuclear_parent(
        &self,
        before: NodeId,
        group: NodeId,
        after: Option<NodeId>,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let Some(after) = after else { return Ok(false) };
        if !matches!(tree.name(after), "root" | "substituent") {
            return Ok(false);
        }
        let first_of = |n: NodeId| tree.children(n).first().copied();
        if first_of(after)
            .and_then(|c| tree.previous_token(c))
            .is_some_and(|p| tree.name(p) == "hyphen")
        {
            return Ok(false);
        }
        let Some(multiplier) = first_of(before).filter(|&c| tree.name(c) == "multiplier") else {
            return Ok(false);
        };
        let frag = self.mol.group_frag(group)?;
        if self
            .mol
            .frag(frag)
            .atoms
            .iter()
            .any(|&a| self.mol.atom(a).element != CARBON)
        {
            return Ok(false);
        }
        if self.multiplier_value(multiplier)? < 2 {
            return Ok(false);
        }
        let Some(group_after) = tree.first_child_named(after, "group") else {
            return Ok(false);
        };
        let Some(&frag_after) = self.mol.group_frags.get(&group_after) else {
            return Ok(false);
        };
        let &[parent_atom] = &self.mol.frag(frag_after).atoms[..] else {
            return Ok(false);
        };
        let value = tree.value(group_after).to_lowercase();
        if !["sil", "germ", "stann", "plumb", "bor"]
            .iter()
            .any(|p| value.starts_with(p))
        {
            return Ok(false);
        }
        // B, Si, Ge, Sn, Pb
        if !matches!(self.mol.atom(parent_atom).element, 5 | 14 | 32 | 50 | 82) {
            return Ok(false);
        }
        let mut prefixes = 0;
        let mut sibling = tree.previous_sibling(after);
        while let Some(s) = sibling {
            if matches!(tree.name(s), "substituent" | "bracket") {
                prefixes += match first_of(s).filter(|&c| tree.name(c) == "multiplier") {
                    Some(m) => self.multiplier_value(m)?,
                    None => 1,
                };
            }
            sibling = tree.previous_sibling(s);
        }
        let suffixes = tree.children_named(after, "suffix");
        Ok(self
            .mononuclear_capacity_after_suffixes(group_after, &suffixes)?
            .is_some_and(|c| prefixes as i64 <= i64::from(c)))
    }

    fn bracket_prevents_additive_bonding(&self, before: NodeId, after: Option<NodeId>) -> bool {
        let tree = &self.mol.tree;
        let Some(after) = after.filter(|&a| tree.name(a) == "substituent") else {
            return false;
        };
        let Some(group) = tree.first_child_named(after, "group") else {
            return false;
        };
        let first_is_locant = |n: NodeId| {
            tree.children(n)
                .first()
                .copied()
                .filter(|&c| tree.name(c) == "locant")
        };
        if tree.attr(group, "acceptsAdditiveBonds").is_none()
            || tree
                .next_sibling(after)
                .is_some_and(|n| super::nav::is_sub_bracket_or_root(tree, n))
            || first_is_locant(before).is_none()
        {
            return false;
        }
        let Ok(frag) = self.mol.group_frag(group) else {
            return false;
        };
        let first = self.mol.first_atom(frag).ok();
        let mut viable = Some(before);
        while let Some(sub) = viable {
            if matches!(tree.name(sub), "substituent" | "bracket")
                && let Some(locant) = first_is_locant(sub)
                && first == self.mol.atom_by_locant(frag, &tree.value(locant))
            {
                return false;
            }
            viable = tree.previous_sibling(sub);
        }
        true
    }

    fn bracket_prevents_amine_suffix(&self, before: NodeId, after: Option<NodeId>) -> bool {
        let tree = &self.mol.tree;
        after.is_some_and(|a| {
            tree.name(a) == "root"
                && tree.children(a).len() == 1
                && matches!(tree.value(a).as_str(), "amine" | "amin")
                && tree
                    .children(before)
                    .first()
                    .is_some_and(|&c| tree.name(c) == "locant")
        })
    }

    /// Reach back over earlier substituents for a parent such as phosphoryl
    /// that expects several.
    fn substituent_for_multiple(&self, element: NodeId, mut expected: i64) -> Result<NodeId> {
        let tree = &self.mol.tree;
        let mut current = Some(element);
        while let Some(sub) = current
            && matches!(tree.name(sub), "substituent" | "bracket")
        {
            let mut children = tree.children(sub).iter().copied();
            let mut child = children.next();
            let mut locanted = false;
            let mut multiplier = 1;
            if child.is_some_and(|c| tree.name(c) == "locant") {
                locanted = true;
                child = children.next();
            }
            if let Some(c) = child
                && tree.name(c) == "multiplier"
            {
                multiplier = self.multiplier_value(c)? as i64;
                child = children.next();
            }
            if !child.is_some_and(|c| matches!(tree.name(c), "group" | "substituent" | "bracket")) {
                break;
            }
            expected -= multiplier;
            if expected <= 0 {
                return Ok(if expected < 0 { element } else { sub });
            }
            if locanted {
                break;
            }
            current = tree.previous_sibling(sub);
        }
        Ok(element)
    }

    pub(crate) fn bracket_to_previous_substituent(
        &mut self,
        substituent: NodeId,
        brackets: &mut Vec<NodeId>,
    ) -> Result<()> {
        let Some((joined, before)) = self.joiner_and_predecessor(substituent)? else {
            return Ok(());
        };
        self.wrap_in_bracket(&joined, before, brackets)
    }
    /// The joiner in `substituent` and the substituent or bracket it is to be
    /// bracketed with; `None` if no implicit bracket applies.
    fn joiner_and_predecessor(
        &mut self,
        substituent: NodeId,
    ) -> Result<Option<(JoinedPrefix, NodeId)>> {
        let Some(found) = self.joiner_candidate(substituent)? else {
            return Ok(None);
        };
        let JoinerCandidate {
            group,
            frag,
            expected,
            mut before,
            last_group,
        } = found;
        let tree = &self.mol.tree;
        let after = tree.next_sibling(substituent);
        let per_halo = tree.attr(last_group, "subType") == Some("perhalogeno");
        if per_halo {
            let unlocanted = tree
                .previous_sibling(last_group)
                .is_none_or(|l| tree.name(l) != "locant");
            let alkyl_alkane =
                self.is_simple_alkyl(group) && after.is_some_and(|a| self.is_simple_alkane(a));
            if unlocanted && !alkyl_alkane {
                return Ok(None);
            }
        }
        let silicon = matches!(&self.mol.frag(frag).atoms[..],
            &[only] if self.mol.atom(only).element == SILICON);
        if silicon {
            let suffixes = tree.children_named(substituent, "suffix");
            if let Some(capacity) = self.mononuclear_capacity_after_suffixes(group, &suffixes)?
                && capacity > 0
            {
                before = self.substituent_for_multiple(before, i64::from(capacity))?;
            }
        } else if expected > 1 {
            before = self.substituent_for_multiple(before, expected)?;
        }

        let joined = JoinedPrefix {
            substituent,
            frag,
            expected,
            per_halo,
        };
        Ok(Some((joined, before)))
    }
    /// The tests that depend only on the neighbourhood of the joiner.
    fn joiner_candidate(&mut self, substituent: NodeId) -> Result<Option<JoinerCandidate>> {
        let tree = &self.mol.tree;
        let first_child = |n: NodeId| tree.children(n).first().copied().ok_or_else(missing);
        let first = first_child(substituent)?;
        if matches!(
            tree.name(first),
            "locant" | "multiplier" | "stereoChemistry"
        ) {
            return Ok(None);
        }
        let group = tree
            .first_child_named(substituent, "group")
            .ok_or_else(missing)?;
        if tree.attr(group, "usableAsAJoiner").is_none() {
            return Ok(None);
        }
        let Some(before) = tree
            .previous_sibling(substituent)
            .filter(|&p| matches!(tree.name(p), "substituent" | "bracket"))
        else {
            return Ok(None);
        };
        let frag = self.mol.group_frag(group)?;
        // sulfonyl expects 1, phosphoryl 2.
        let expected = if tree.attr(group, "acceptsAdditiveBonds").is_some() {
            self.mol.frag(frag).out_atoms.len() as i64 - 1
        } else {
            0
        };
        let after = tree.next_sibling(substituent);
        if self.joiner_position_excluded(substituent, before, after, expected)? {
            return Ok(None);
        }
        if self.prefix_belongs_to_mononuclear_parent(before, group, after)? {
            return Ok(None);
        }
        let last_group = *tree
            .descendants_named(before, "group")
            .last()
            .ok_or_else(|| Error::new("No group where group was expected"))?;
        if self.end_to_end_alkyls(group, last_group, before)? {
            return Ok(None);
        }
        if self.joins_without_bracket(group, last_group, frag, before, after)? {
            return Ok(None);
        }
        if tree.value(group) == "sulf" && self.mol.frag(frag).atoms.len() == 1 {
            let suffix = tree.next_sibling_ignoring(group, &["unsaturator"]);
            if suffix.is_some_and(|s| tree.attr(s, "value") == Some("ylidene")) {
                self.mol.tree.remove_attr(group, "usableAsAJoiner");
                return Ok(None);
            }
        }
        Ok(Some(JoinerCandidate {
            group,
            frag,
            expected,
            before,
            last_group,
        }))
    }
    /// Whether what surrounds the joiner rules out an implicit bracket.
    fn joiner_position_excluded(
        &self,
        substituent: NodeId,
        before: NodeId,
        after: Option<NodeId>,
        expected: i64,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let first_child = |n: NodeId| tree.children(n).first().copied().ok_or_else(missing);
        let first = first_child(substituent)?;
        if let Some(after) = after
            && expected == 0
            && tree.name(before) == "bracket"
            && tree.attr(before, "type") != Some("implicit")
            && tree.name(after) == "bracket"
        {
            let inner = first_child(after)?;
            if matches!(tree.name(inner), "substituent" | "bracket")
                && tree
                    .previous_token(inner)
                    .is_none_or(|p| tree.name(p) != "hyphen")
            {
                return Ok(true);
            }
        }
        if !after.is_some_and(|a| super::nav::is_sub_bracket_or_root(tree, a))
            && !(after.is_none() && self.locanted_ester_case(substituent, before))
        {
            return Ok(true);
        }
        if expected == 0
            && tree
                .previous_token(first)
                .is_some_and(|p| tree.name(p) == "hyphen")
        {
            return Ok(true);
        }
        Ok(false)
    }
    fn wrap_in_bracket(
        &mut self,
        joined: &JoinedPrefix,
        before: NodeId,
        brackets: &mut Vec<NodeId>,
    ) -> Result<()> {
        let &JoinedPrefix {
            substituent,
            expected,
            ..
        } = joined;
        let Some(moved) = self.locants_to_move(joined, before)? else {
            return Ok(());
        };
        let MovedLocants {
            stereo,
            locant_related,
            move_locants,
            new_locant_value,
        } = moved;
        let tree = &self.mol.tree;
        let children = tree.children(before).to_vec();
        let multiplier = match children.first() {
            Some(&m)
                if locant_related.is_empty()
                    && tree.name(m) == "multiplier"
                    && (expected == 1 || tree.attr(m, "type") == Some("group"))
                    && tree
                        .next_sibling_ignoring(m, &["multiplier"])
                        .is_some_and(|g| tree.name(g) == "group") =>
            {
                Some(m)
            }
            _ => None,
        };
        if let Some(value) = new_locant_value {
            self.mol.tree.set_value(locant_related[0], value);
        }
        let tree = &mut self.mol.tree;
        let mut head = stereo;
        if move_locants {
            head.extend(&locant_related);
        }
        head.extend(multiplier);
        let bracket = bracket_of(tree, &head);
        let parent = tree.parent(substituent).ok_or_else(missing)?;
        let position = |n| tree.children(parent).iter().position(|&c| c == n);
        let (Some(start), Some(end)) = (position(before), position(substituent)) else {
            return Err(missing());
        };
        let enclosed = tree.children(parent)[start..=end].to_vec();
        for element in enclosed {
            tree.detach(element);
            tree.add_child(bracket, element);
        }
        tree.insert_child(parent, start, bracket);
        brackets.push(bracket);
        Ok(())
    }

    /// Whether multiradicals or brackets rule an implicit bracket out.
    fn joins_without_bracket(
        &self,
        group: NodeId,
        last_group: NodeId,
        frag: FragId,
        before: NodeId,
        after: Option<NodeId>,
    ) -> Result<bool> {
        let tree = &self.mol.tree;
        let first_child = |n: NodeId| tree.children(n).first().copied().ok_or_else(missing);
        let has = |g: NodeId, a: &str| tree.attr(g, a).is_some();
        if has(last_group, "isAMultiRadical")
            && !has(last_group, "acceptsAdditiveBonds")
            && !has(last_group, "iminoLike")
        {
            return Ok(true);
        }
        if has(group, "isAMultiRadical") {
            if !has(group, "acceptsAdditiveBonds") && !has(group, "iminoLike") {
                return Ok(true);
            }
            let substitutable = self
                .mol
                .frag(frag)
                .atoms
                .iter()
                .any(|&a| self.mol.substitutable_hydrogens(a) > 0);
            if !substitutable && let Some(after) = after {
                let head = first_child(after)?;
                if tree.name(head) == "multiplier"
                    && self.mol.frag(frag).out_atoms.len() == self.multiplier_value(head)?
                {
                    let additive = match tree.name(after) {
                        "root" => true,
                        "substituent" => tree
                            .descendants_named(after, "group")
                            .iter()
                            .any(|&g| has(g, "isAMultiRadical")),
                        "bracket" => !tree.descendants_named(after, "root").is_empty(),
                        _ => false,
                    };
                    if additive {
                        return Ok(true);
                    }
                }
            }
        }
        if has(last_group, "iminoLike") && has(group, "iminoLike") {
            return Ok(true);
        }
        if self.bracket_prevents_additive_bonding(before, after)
            || self.bracket_prevents_amine_suffix(before, after)
        {
            return Ok(true);
        }
        Ok(false)
    }

    /// What of the leading stereochemistry and locants of `before` belongs
    /// inside the implicit bracket; `None` if there is to be no bracket.
    fn locants_to_move(
        &self,
        joined: &JoinedPrefix,
        before: NodeId,
    ) -> Result<Option<MovedLocants>> {
        let &JoinedPrefix {
            substituent,
            frag,
            expected,
            per_halo,
        } = joined;
        let tree = &self.mol.tree;
        // Stereochemistry always moves in; locants sometimes.
        let mut locant_related = Vec::new();
        let mut locant_values: Option<Vec<String>> = None;
        let mut stereo = Vec::new();
        let children = tree.children(before).to_vec();
        for &child in &children {
            match tree.name(child) {
                "stereoChemistry" => stereo.push(child),
                "locant" if locant_values.is_none() => {
                    locant_related.push(child);
                    locant_values =
                        Some(tree.value(child).split(',').map(str::to_string).collect());
                }
                _ => break,
            }
        }
        let mut move_locants = false;
        let mut new_locant_value = None;
        if let Some(values) = &locant_values {
            let atoms = self.mol.frag(frag).atoms.len();
            let after_locant = tree.next_sibling(locant_related[0]);
            let multiplier_after = after_locant.filter(|&n| tree.name(n) == "multiplier");
            for text in values {
                let has_it = self.mol.atom_by_locant(frag, text).is_some();
                if atoms == 1
                    || !has_it
                    || is_element_or_amino_acid_locant(text)
                    || (values.len() == 1 && multiplier_after.is_some())
                {
                    if self.locant_on_potential_root(substituent, text)? {
                        move_locants = true;
                        break;
                    }
                    if !(atoms == 1 && has_it) {
                        // Assume it will turn up elsewhere later.
                        move_locants = true;
                        break;
                    }
                }
            }
            // Per halo terms cannot be locanted.
            move_locants |= per_halo;
            if move_locants && values.len() > 1 {
                let following =
                    multiplier_after.and_then(|m| tree.next_sibling_ignoring(m, &["multiplier"]));
                match (multiplier_after, following) {
                    (Some(multiplier), Some(following)) => {
                        if (tree.name(following) == "group"
                            && tree.attr(multiplier, "type") == Some("group"))
                            || expected == 1
                        {
                            // 2,5-bisaminothio -> 2,5-bis(aminothio)
                            locant_related.push(multiplier);
                        } else if tree.attr(locant_related[0], "type") == Some("orthoMetaPara") {
                            new_locant_value = Some(values[1].clone());
                        } else if atoms == 1 {
                            // 1,3,4-trimethylthio -> 1,3,4-tri(methylthio)
                            locant_related.push(multiplier);
                        } else {
                            return Ok(None);
                        }
                    }
                    _ => move_locants = false,
                }
            }
        }
        Ok(Some(MovedLocants {
            stereo,
            locant_related,
            move_locants,
            new_locant_value,
        }))
    }

    /// An ester word made of a locanted substituent and a second one.
    fn locanted_ester_case(&self, substituent: NodeId, before: NodeId) -> bool {
        let tree = &self.mol.tree;
        tree.parent(substituent)
            .is_some_and(|p| tree.name(p) == "word")
            && tree.previous_sibling(before).is_none()
            && matches!(
                self.word_rule.as_str(),
                "ester" | "functionalClassEster" | "multiEster" | "acetal"
            )
    }

    /// `ditrifluoroacetic acid` is `di(trifluoroacetic acid)`.
    pub(crate) fn bracket_for_two_multipliers(
        &mut self,
        substituent: NodeId,
        brackets: &mut Vec<NodeId>,
    ) -> Result<()> {
        let tree = &mut self.mol.tree;
        if tree.name(substituent) != "substituent" {
            return Ok(());
        }
        let multipliers: Vec<NodeId> = tree
            .children(substituent)
            .iter()
            .copied()
            .take_while(|&c| tree.name(c) == "multiplier")
            .collect();
        let &[word_multiplier, _] = &multipliers[..] else {
            return Ok(());
        };
        let parent = tree.parent(substituent).ok_or_else(missing)?;
        let mut members = tree.children(parent).to_vec();
        members.insert(0, word_multiplier);
        let bracket = bracket_of(tree, &members);
        tree.add_child(parent, bracket);
        brackets.push(bracket);
        Ok(())
    }

    pub(crate) fn bracket_for_two_locants(
        &mut self,
        substituent: NodeId,
        brackets: &mut Vec<NodeId>,
    ) -> Result<()> {
        let tree = &mut self.mol.tree;
        let Some(sibling) = tree
            .next_sibling(substituent)
            .filter(|&s| tree.name(s) == "substituent")
        else {
            return Ok(());
        };
        let leading_locants = |sub: NodeId| -> Vec<NodeId> {
            tree.children(sub)
                .iter()
                .copied()
                .take_while(|&c| matches!(tree.name(c), "locant" | "stereoChemistry"))
                .filter(|&c| tree.name(c) == "locant")
                .collect()
        };
        let locants = leading_locants(substituent);
        if locants.len() != 2
            || locants.iter().any(|&l| tree.value(l).contains(','))
            || !leading_locants(sibling).is_empty()
        {
            return Ok(());
        }
        let parent = tree.parent(substituent).ok_or_else(missing)?;
        let index = tree
            .children(parent)
            .iter()
            .position(|&c| c == substituent)
            .ok_or_else(missing)?;
        let first = tree
            .children(substituent)
            .iter()
            .position(|&c| c == locants[0])
            .ok_or_else(missing)?;
        let mut members = tree.children(substituent)[..=first].to_vec();
        members.push(substituent);
        members.push(sibling);
        let bracket = bracket_of(tree, &members);
        tree.insert_child(parent, index, bracket);
        brackets.push(bracket);
        Ok(())
    }
}
