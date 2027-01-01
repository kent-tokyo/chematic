//! Replace phane skeleton nodes by rings (P-26.3).
//! Port of OPSIN PhaneAmplifier (MIT, see OPSIN-LICENSE).

use crate::opsin::Error;
use crate::opsin::build_state::BuildState;
use crate::opsin::builder::Result;
use crate::opsin::chem::{AtomId, FragId};
use crate::opsin::tree::NodeId;
use std::collections::{BTreeSet, HashMap};

struct Replacement {
    number: usize,
    fragment: FragId,
    labels: Vec<String>,
}

// 1,7(1),3(1,4) uses the first attachment list twice.
fn sites(text: &str, count: usize) -> Result<Vec<(usize, Vec<String>)>> {
    let mut result = Vec::new();
    for item in text.trim_end_matches('-').split("),") {
        let (positions, labels) = item
            .trim_end_matches(')')
            .split_once('(')
            .ok_or_else(|| Error::new("Missing phane attachment locants"))?;
        for position in positions.split(',') {
            let number = position
                .parse::<usize>()
                .ok()
                .filter(|n| (1..=count).contains(n))
                .ok_or_else(|| Error::new("Phane locant outside the simplified skeleton"))?;
            result.push((number, labels.split(',').map(str::to_owned).collect()));
        }
    }
    Ok(result)
}

impl BuildState {
    pub(crate) fn amplify_phane(&mut self, part: NodeId) -> Result<()> {
        let tree = &self.mol.tree;
        let Some(group) = tree
            .children(part)
            .iter()
            .rev()
            .copied()
            .find(|&g| tree.name(g) == "group" && tree.attr(g, "subType") == Some("phane"))
        else {
            return Ok(());
        };
        let skeleton = self.mol.group_frag(group)?;
        let count = self.mol.frag(skeleton).atoms.len();
        let mut replacements = Vec::new();
        let mut replaced = BTreeSet::new();
        let mut consumed = Vec::new();
        let mut pending = Vec::new();
        let mut multiplier = 1;
        for el in tree.children(part).to_vec() {
            if el == group {
                break;
            }
            let tree = &self.mol.tree;
            match tree.name(el) {
                "phaneLocants" => {
                    if !pending.is_empty() {
                        return Err(Error::new("Phane locants without a group"));
                    }
                    pending = sites(&tree.value(el), count)?;
                }
                "multiplier" => {
                    multiplier = tree
                        .attr(el, "value")
                        .and_then(|s| s.parse::<usize>().ok())
                        .ok_or_else(|| Error::new("Invalid phane multiplier"))?
                }
                "group" => {
                    if pending.is_empty() || multiplier != pending.len() {
                        return Err(Error::new("Phane multiplier and number of sites disagree"));
                    }
                    let template = self.mol.group_frag(el)?;
                    for (i, (number, labels)) in pending.drain(..).enumerate() {
                        if !replaced.insert(number) {
                            return Err(Error::new("Phane node amplified twice"));
                        }
                        let fragment = if i == 0 {
                            template
                        } else {
                            self.mol.copy_fragment(template, 0)?
                        };
                        replacements.push(Replacement {
                            number,
                            fragment,
                            labels,
                        });
                    }
                    multiplier = 1;
                }
                "structuralOpenBracket" | "structuralCloseBracket" => {}
                _ => continue,
            }
            consumed.push(el);
        }
        if !pending.is_empty() {
            return Err(Error::new("Phane locants without a group"));
        }
        if replacements.is_empty() {
            return Ok(());
        }
        self.expand_skeleton(part, skeleton, &replacements)?;
        for el in consumed {
            self.mol.tree.detach(el);
        }
        Ok(())
    }

    fn expand_skeleton(
        &mut self,
        part: NodeId,
        skeleton: FragId,
        replacements: &[Replacement],
    ) -> Result<()> {
        // Keep the original adjacency until both ends of every bond are known.
        let nodes = (1..=self.mol.frag(skeleton).atoms.len())
            .map(|i| self.mol.require_locant(skeleton, &i.to_string()))
            .collect::<Result<Vec<_>>>()?;
        let index: HashMap<_, _> = nodes.iter().enumerate().map(|(i, &a)| (a, i)).collect();
        let mut edges = Vec::new();
        let mut endpoints = HashMap::new();
        for r in replacements {
            let i = r.number - 1;
            let mut neighbours = self
                .mol
                .neighbours(nodes[i])
                .into_iter()
                .map(|a| {
                    index
                        .get(&a)
                        .copied()
                        .ok_or_else(|| Error::new("Invalid phane skeleton neighbour"))
                })
                .collect::<Result<Vec<_>>>()?;
            if neighbours.len() != r.labels.len() {
                return Err(Error::new("Wrong number of phane attachment locants"));
            }
            // Attachment order follows increasing neighbour locants, not bond order.
            neighbours.sort_unstable();
            let mut counts = HashMap::new();
            for (j, label) in neighbours.into_iter().zip(&r.labels) {
                let a = self.mol.require_locant(r.fragment, label)?;
                let bonds = counts.entry(a).or_insert(0);
                *bonds += 1;
                let atom = self.mol.atom(a);
                if atom.element == 6
                    && atom.spare_valency
                    && self.mol.incoming_valency(a) + *bonds > 3
                {
                    return Err(Error::new(
                        "Too many attachments at an unsaturated phane carbon",
                    ));
                }
                endpoints.insert((i, j), a);
                if !endpoints.contains_key(&(j, i)) {
                    edges.push((i, j));
                }
            }
        }
        self.label_amplificants(part, skeleton, &nodes, replacements);
        for r in replacements {
            self.mol.incorporate(r.fragment, skeleton)?;
        }
        for (i, j) in edges {
            let from = endpoints.get(&(i, j)).copied().unwrap_or(nodes[i]);
            let to = endpoints.get(&(j, i)).copied().unwrap_or(nodes[j]);
            self.mol.create_bond(from, to, 1)?;
        }
        for r in replacements {
            self.mol.remove_atom_and_bonds(nodes[r.number - 1]);
        }
        Ok(())
    }

    fn label_amplificants(
        &mut self,
        part: NodeId,
        skeleton: FragId,
        nodes: &[AtomId],
        replacements: &[Replacement],
    ) {
        for r in replacements {
            self.mol.clear_locants(nodes[r.number - 1]);
        }
        // Add an inline alias (14 for 1^4) only if it has a single owner.
        let mut aliases = HashMap::new();
        for r in replacements {
            for atom in self.mol.frag(r.fragment).atoms.clone() {
                let labels = self.mol.atom(atom).locants().to_vec();
                self.mol.clear_locants(atom);
                for label in labels {
                    self.mol.add_locant(atom, format!("{}^{label}", r.number));
                    if label.starts_with(|c: char| c.is_ascii_digit()) {
                        aliases
                            .entry(format!("{}{label}", r.number))
                            .and_modify(|a| *a = None)
                            .or_insert(Some(atom));
                    }
                }
            }
        }
        let mut ambiguous = BTreeSet::new();
        for (label, owner) in aliases {
            if let Some(atom) = owner
                && self.mol.mapped_locant(skeleton, &label).is_none()
            {
                self.mol.add_locant(atom, label);
            } else {
                ambiguous.insert(label);
            }
        }
        if !ambiguous.is_empty() {
            self.warn_phane_locants(part, &ambiguous);
        }
    }

    fn warn_phane_locants(&mut self, part: NodeId, ambiguous: &BTreeSet<String>) {
        let tree = &self.mol.tree;
        let scope = std::iter::successors(Some(part), |&n| tree.parent(n))
            .find(|&n| tree.name(n) == "wordRule")
            .unwrap_or(part);
        let mut used = BTreeSet::new();
        for el in tree.descendants_among(
            scope,
            &[
                "locant",
                "indicatedHydrogen",
                "addedHydrogen",
                "hydro",
                "heteroatom",
                "unsaturator",
                "suffix",
                "stereochemistry",
            ],
        ) {
            let text = if tree.name(el) == "locant" {
                tree.value(el)
            } else if let Some(s) = tree.attr(el, "locant") {
                s.to_owned()
            } else {
                continue;
            };
            // With explicit superscripts, plain numbers denote skeleton atoms.
            if text.contains('^') {
                return;
            }
            for n in text.split(|c: char| !c.is_ascii_digit()) {
                if ambiguous.contains(n) {
                    used.insert(n.to_owned());
                }
            }
        }
        for label in used {
            self.ambiguous(format!("The locant {label} could refer to a skeleton atom or an amplificant; use a superscript such as 1^4"));
        }
    }
}
