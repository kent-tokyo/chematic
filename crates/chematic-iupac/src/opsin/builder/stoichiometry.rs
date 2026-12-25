//! How many of each component, and balancing their charges.

use std::collections::HashMap;

use super::super::Error;
use super::super::build_state::BuildState;
use super::super::tree::NodeId;
use super::{BuildResults, Result, missing};

const OXYGEN: u8 = 8;
const PHOSPHORUS: u8 = 15;

/// The positive and the negative word rules, every rule's charge, and what
/// each is built of.
type RuleCharges = (
    Vec<NodeId>,
    Vec<NodeId>,
    HashMap<NodeId, i32>,
    HashMap<NodeId, BuildResults>,
);

impl BuildState {
    fn top_rules(&self) -> Vec<NodeId> {
        self.mol.tree.children_named(NodeId::ROOT, "wordRule")
    }

    fn duplicate(&mut self, element: NodeId) -> Result<NodeId> {
        let clone = self.mol.clone_element(element, 0)?;
        self.mol.tree.insert_after(element, clone);
        Ok(clone)
    }

    fn overall_charge(&self) -> i32 {
        self.mol.managed.iter().map(|&f| self.mol.charge(f)).sum()
    }

    fn explicit_stoichiometry(&mut self, rules: &[NodeId]) -> Result<bool> {
        let mut present = false;
        for &rule in rules {
            let Some(text) = self.mol.tree.attr(rule, "stoichiometry") else {
                continue;
            };
            let count: usize = text
                .parse()
                .ok()
                .filter(|&n| n <= 1000)
                .ok_or_else(|| Error::new("Invalid stoichiometry"))?;
            self.mol.tree.remove_attr(rule, "stoichiometry");
            for _ in 1..count {
                self.duplicate(rule)?;
            }
            present = true;
        }
        Ok(present)
    }

    pub(super) fn manipulate_stoichiometry(&mut self) -> Result<()> {
        let rules = self.top_rules();
        let explicit = self.explicit_stoichiometry(&rules)?;
        let (fractional, charged_fraction) = self.fractional_multipliers(&rules, explicit)?;
        if !fractional.is_empty() {
            if rules.len() == 1 {
                return Err(Error::new("Unexpected fractional multiplier"));
            }
            if charged_fraction {
                for &rule in &rules {
                    if !fractional.contains(&rule) {
                        self.duplicate(rule)?;
                    }
                }
            }
        }
        if self.mol.tree.attr(NodeId::ROOT, "isSalt").is_some() {
            self.deprotonate_for_metal()?;
        }
        let charge = self.overall_charge();
        if charge != 0 {
            self.balance_charge(charge, explicit)?;
        }
        if !fractional.is_empty() && !charged_fraction {
            for rule in self.top_rules() {
                if !fractional.contains(&rule) {
                    self.duplicate(rule)?;
                }
            }
        }
        Ok(())
    }

    fn fractional_multipliers(
        &mut self,
        rules: &[NodeId],
        explicit: bool,
    ) -> Result<(Vec<NodeId>, bool)> {
        let mut charged_fraction = false;
        let mut fractional = Vec::new();
        for &rule in rules {
            let tree = &self.mol.tree;
            let mut head = *tree.children(rule).first().ok_or_else(missing)?;
            while let Some(&child) = tree.children(head).first() {
                head = child;
            }
            if tree.name(head) != "fractionalMultiplier" {
                continue;
            }
            if explicit {
                return Err(Error::new(
                    "Fractional multipliers should not be used with explicit stoichiometry",
                ));
            }
            let (numerator, denominator) = tree
                .attr(head, "value")
                .and_then(|v| v.split_once('/'))
                .ok_or_else(|| Error::new("Malformed fractional multiplier"))?;
            let numerator: usize = numerator
                .parse()
                .ok()
                .filter(|&n| n <= 1000)
                .ok_or_else(|| Error::new("Malformed fractional multiplier"))?;
            if denominator != "2" {
                return Err(Error::new("Only halves are supported"));
            }
            for _ in 1..numerator {
                let clone = self.duplicate(rule)?;
                fractional.push(clone);
            }
            fractional.push(rule);
            if BuildResults::new(&self.mol, rule)?.charge(&self.mol) != 0 {
                charged_fraction = true;
            }
        }
        Ok((fractional, charged_fraction))
    }

    /// An acid beside a metal is its salt.
    fn deprotonate_for_metal(&mut self) -> Result<()> {
        let (mut positive, mut negative) = (false, false);
        let mut neutral = Vec::new();
        for rule in self.top_rules() {
            let built = BuildResults::new(&self.mol, rule)?;
            match built.charge(&self.mol) {
                c if c > 0 => positive = true,
                c if c < 0 => negative = true,
                _ => neutral.push(built),
            }
        }
        if negative || !(positive || !self.implicit_cations()?.is_empty()) {
            return Ok(());
        }
        for built in neutral.iter().rev() {
            let atoms: Vec<_> = built
                .fragments()
                .iter()
                .flat_map(|&f| self.mol.frag(f).functional_atoms.clone())
                .collect();
            for atom in atoms {
                if self.mol.atom(atom).charge == 0 && self.mol.incoming_valency(atom) == 1 {
                    let a = self.mol.atom_mut(atom);
                    a.charge -= 1;
                    a.protons -= 1;
                }
            }
        }
        Ok(())
    }

    /// The `typical states : maximum` of a metal.
    fn oxidation_states(&self, group: NodeId) -> Result<(Vec<i32>, i32)> {
        let text = self
            .mol
            .tree
            .attr(group, "commonOxidationStatesAndMax")
            .ok_or_else(missing)?;
        let (typical, maximum) = text.split_once(':').ok_or_else(missing)?;
        let typical = typical.split(',').filter_map(|s| s.parse().ok()).collect();
        Ok((typical, maximum.parse().map_err(|_| missing())?))
    }

    fn implicit_cations(&self) -> Result<Vec<NodeId>> {
        let tree = &self.mol.tree;
        let mut found = Vec::new();
        for group in tree.descendants_named(NodeId::ROOT, "group") {
            if tree.attr(group, "type") != Some("elementaryAtom")
                || tree.attr(group, "commonOxidationStatesAndMax").is_none()
            {
                continue;
            }
            let atom = self.mol.first_atom(self.mol.group_frag(group)?)?;
            let a = self.mol.atom(atom);
            if a.charge == 0 && a.oxidation_number.is_none() {
                let typical = self.oxidation_states(group)?.0;
                if typical
                    .last()
                    .is_some_and(|&c| usize::try_from(c).is_ok_and(|c| c > a.bonds.len()))
                {
                    found.push(group);
                }
            }
        }
        Ok(found)
    }

    fn balance_charge(&mut self, mut charge: i32, explicit: bool) -> Result<()> {
        let rules = self.top_rules();
        if let &[only] = &rules[..] {
            if charge == 1 {
                self.phospho_zwitterion(only)?;
            }
            return Ok(());
        }
        let cations = self.implicit_cations()?;
        charge += self.charge_implicit_cations(&cations)?;
        if charge == 0 || (charge == -2 && self.trihalide(&rules)?) {
            return Ok(());
        }
        let (positive, negative, charges, mut built) = self.rule_charges(&rules)?;
        if self.balance_by_counts(&cations, &positive, &negative, &charges, charge, explicit)? {
            return Ok(());
        }
        if charge >= 0 || charge == -1 && self.acetylide(&rules)? {
            return Ok(());
        }
        let on_functional = self.charge_on_functional_atoms(built.values())?;
        if on_functional > charge {
            return Ok(());
        }
        self.strip_functional_charges(&rules, &mut built, charge)
    }

    fn balance_by_counts(
        &mut self,
        cations: &[NodeId],
        positive: &[NodeId],
        negative: &[NodeId],
        charges: &HashMap<NodeId, i32>,
        charge: i32,
        explicit: bool,
    ) -> Result<bool> {
        // e.g. manganese tetrachloride
        if let &[cation] = cations
            && charge < 0
        {
            let common = matches!(negative,
                &[n] if self.mol.tree.children_named(n, "word").len() == 1);
            if self.set_cation_charge(charge, cation, common)? {
                return Ok(true);
            }
        }
        if !explicit
            && (positive.len() == 1 && cations.is_empty() && !negative.is_empty()
                || !positive.is_empty() && negative.len() == 1)
            && self.multiply_components(negative, positive, charges, charge)?
        {
            return Ok(true);
        }
        // e.g. magnesium monochloride
        if let &[cation] = cations
            && self.set_cation_charge(charge, cation, false)?
        {
            return Ok(true);
        }
        Ok(false)
    }

    fn rule_charges(&self, rules: &[NodeId]) -> Result<RuleCharges> {
        let mut positive = Vec::new();
        let mut negative = Vec::new();
        let mut charges = HashMap::new();
        let mut built = HashMap::new();
        for &rule in rules {
            let results = BuildResults::new(&self.mol, rule)?;
            let c = results.charge(&self.mol);
            built.insert(rule, results);
            if c > 0 {
                positive.push(rule);
            } else if c < 0 {
                negative.push(rule);
            }
            charges.insert(rule, c);
        }
        Ok((positive, negative, charges, built))
    }

    fn strip_functional_charges(
        &mut self,
        rules: &[NodeId],
        built: &mut HashMap<NodeId, BuildResults>,
        mut charge: i32,
    ) -> Result<()> {
        for rule in rules {
            let results = built.get_mut(rule).ok_or_else(missing)?;
            for i in (0..results.functional_atom_count()).rev() {
                if charge == 0 {
                    return Ok(());
                }
                let atom = results.functional_atom(i)?;
                charge -= self.mol.atom(atom).charge;
                let a = self.mol.atom_mut(atom);
                a.charge = 0;
                a.protons = 0;
                results.remove_functional_atom(&mut self.mol, i)?;
            }
        }
        Ok(())
    }

    fn charge_on_functional_atoms<'a>(
        &self,
        built: impl Iterator<Item = &'a BuildResults>,
    ) -> Result<i32> {
        let mut on_functional = 0;
        for results in built {
            for i in 0..results.functional_atom_count() {
                on_functional += self.mol.atom(results.functional_atom(i)?).charge;
            }
        }
        Ok(on_functional)
    }

    fn charge_implicit_cations(&mut self, cations: &[NodeId]) -> Result<i32> {
        let mut charge = 0;
        for &cation in cations {
            let atom = self.mol.first_atom(self.mol.group_frag(cation)?)?;
            let incoming = self.mol.incoming_valency(atom);
            if let Some(state) = self
                .oxidation_states(cation)?
                .0
                .into_iter()
                .find(|&s| s >= incoming)
            {
                charge += state - incoming;
                self.mol.atom_mut(atom).charge = state - incoming;
            }
        }
        Ok(charge)
    }

    fn trihalide(&mut self, rules: &[NodeId]) -> Result<bool> {
        for &rule in rules {
            let tree = &self.mol.tree;
            let children = tree.children(rule);
            if children.len() != 3
                || !matches!(
                    tree.attr(rule, "value"),
                    Some("tribromide" | "tribromid" | "triiodide" | "triiodid")
                )
            {
                continue;
            }
            let mut atoms = Vec::new();
            for &child in children {
                let &[group] = &tree.descendants_named(child, "group")[..] else {
                    return Err(Error::new("Unexpected trihalide representation"));
                };
                atoms.push(self.mol.first_atom(self.mol.group_frag(group)?)?);
            }
            for &other in &atoms[1..] {
                self.mol.atom_mut(other).charge = 0;
                self.mol.create_bond(atoms[0], other, 1)?;
            }
            return Ok(true);
        }
        Ok(false)
    }

    fn phospho_zwitterion(&mut self, rule: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let phosphos: Vec<NodeId> = tree
            .descendants_named(rule, "group")
            .into_iter()
            .filter(|&g| {
                tree.attr(g, "subType") == Some("phospho") && tree.value(g).ends_with("phospho")
            })
            .collect();
        let &[group] = &phosphos[..] else {
            return Ok(());
        };
        let atoms = self.mol.frag(self.mol.group_frag(group)?).atoms.clone();
        for atom in self.mol.hydroxy_like_atoms(&atoms, OXYGEN) {
            let beside_phosphorus = self
                .mol
                .neighbours(atom)
                .first()
                .is_some_and(|&n| self.mol.atom(n).element == PHOSPHORUS);
            if beside_phosphorus {
                let a = self.mol.atom_mut(atom);
                a.charge -= 1;
                a.protons -= 1;
                break;
            }
        }
        Ok(())
    }

    fn acetylide(&mut self, rules: &[NodeId]) -> Result<bool> {
        for &rule in rules {
            let tree = &self.mol.tree;
            if !matches!(tree.attr(rule, "value"), Some("acetylide" | "acetylid")) {
                continue;
            }
            let &[group] = &tree.descendants_named(rule, "group")[..] else {
                return Err(Error::new("Unexpected acetylide representation"));
            };
            let frag = self.mol.group_frag(group)?;
            let first = self.mol.first_atom(frag)?;
            if self.mol.charge(frag) == -2 && self.mol.atom(first).charge == -1 {
                let a = self.mol.atom_mut(first);
                a.charge += 1;
                a.protons += 1;
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn can_multiply(&self, rule: NodeId) -> bool {
        let tree = &self.mol.tree;
        // Already multiplied, e.g. dichloride.
        if tree.attr(rule, "wordRule") == Some("simple")
            && tree
                .children_named(rule, "word")
                .iter()
                .filter(|&&w| tree.attr(w, "type") == Some("full"))
                .count()
                > 1
        {
            return false;
        }
        let mut head = rule;
        while let Some(&child) = tree.children(head).first() {
            head = child;
        }
        // e.g. monochloride states the stoichiometry
        !matches!(tree.name(head), "multiplier" | "fractionalMultiplier")
    }

    fn multiply_components(
        &mut self,
        negative: &[NodeId],
        positive: &[NodeId],
        charges: &HashMap<NodeId, i32>,
        total: i32,
    ) -> Result<bool> {
        let candidates = if total > 0 { negative } else { positive };
        let &[component] = candidates else {
            return Ok(false);
        };
        let charge = *charges.get(&component).ok_or_else(missing)?;
        if charge == 0 {
            return Ok(false);
        }
        if total % charge == 0 {
            if !self.can_multiply(component) {
                return Ok(false);
            }
            let times = (total / charge).unsigned_abs();
            if times > 1000 {
                return Err(Error::new("Charges cannot be balanced"));
            }
            for _ in 0..times {
                self.duplicate(component)?;
            }
            return Ok(true);
        }
        // e.g. iron(3+) sulfate is 2:3
        let (&[cation], &[anion]) = (positive, negative) else {
            return Ok(false);
        };
        if !self.can_multiply(cation) || !self.can_multiply(anion) {
            return Ok(false);
        }
        let up = *charges.get(&cation).ok_or_else(missing)?;
        let down = charges.get(&anion).ok_or_else(missing)?.abs();
        if up > 100 || down > 100 {
            return Err(Error::new("Charges cannot be balanced"));
        }
        for _ in 1..up {
            self.duplicate(anion)?;
        }
        for _ in 1..down {
            self.duplicate(cation)?;
        }
        Ok(true)
    }

    fn set_cation_charge(&mut self, total: i32, group: NodeId, common: bool) -> Result<bool> {
        let atom = self.mol.first_atom(self.mol.group_frag(group)?)?;
        let needed = -(total - self.mol.atom(atom).charge);
        let (typical, maximum) = self.oxidation_states(group)?;
        let fits = if common {
            typical.contains(&needed)
        } else {
            (0..=maximum).contains(&needed)
        };
        if fits {
            self.mol.atom_mut(atom).charge = needed;
        }
        Ok(fits)
    }
}
