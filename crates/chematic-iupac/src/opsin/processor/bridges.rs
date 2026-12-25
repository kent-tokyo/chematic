//! Fused ring bridges such as "1,4-methano" (`processFusedRingBridges`).

use crate::opsin::Error;
use crate::opsin::build_state::BuildState;
use crate::opsin::builder::{Result, missing};
use crate::opsin::chem::AtomId;
use crate::opsin::tree::NodeId;

/// Most copies of a multiplied bridge.
const MAX_BRIDGES: usize = 100;

impl BuildState {
    pub(crate) fn process_ring_bridges(&mut self, sub: NodeId) -> Result<()> {
        let mut of_group: Vec<(NodeId, Vec<NodeId>)> = Vec::new();
        for bridge in self.mol.tree.children_named(sub, "fusedRingBridge") {
            let group = self
                .mol
                .tree
                .next_sibling_named(bridge, "group")
                .ok_or_else(missing)?;
            match of_group.iter_mut().find(|(g, _)| *g == group) {
                Some((_, bridges)) => bridges.push(bridge),
                None => of_group.push((group, vec![bridge])),
            }
        }
        for (group, bridges) in of_group {
            self.bridge_ring(group, &bridges)?;
        }
        Ok(())
    }

    fn bridge_locant_number(&self, atom: AtomId) -> u64 {
        self.mol
            .atom(atom)
            .locants()
            .first()
            .and_then(|l| {
                let digits = l.len() - l.trim_start_matches(|c: char| c.is_ascii_digit()).len();
                // As Java's `^(\d+)[a-z]?'*$`.
                let rest = l[digits..].trim_start_matches(|c: char| c.is_ascii_lowercase());
                rest.bytes()
                    .all(|c| c == b'\'')
                    .then(|| l[..digits].parse().ok())
                    .flatten()
            })
            .unwrap_or(0)
    }

    /// The multiplier and pairs of locants in front of a bridge.
    fn bridge_locants(&mut self, bridge: NodeId) -> Result<(usize, Vec<[String; 2]>)> {
        let tree = &self.mol.tree;
        let pair = |text: &str| -> Option<[String; 2]> {
            let (a, b) = text.split_once(',')?;
            (!b.contains(',')).then(|| [a.to_string(), b.to_string()])
        };
        let Some(before) = tree.previous_sibling(bridge) else {
            return Ok((1, Vec::new()));
        };
        if tree.name(before) != "multiplier" {
            if tree.name(before) == "locant"
                && let Some(locants) = pair(&tree.value(before))
            {
                self.mol.tree.detach(before);
                return Ok((1, vec![locants]));
            }
            return Ok((1, Vec::new()));
        }
        let multiplier: usize = tree
            .attr(before, "value")
            .and_then(|v| v.parse().ok())
            .filter(|&v| v <= MAX_BRIDGES)
            .ok_or_else(|| Error::new("Unreadable multiplier value"))?;
        let list = tree
            .previous_sibling(before)
            .filter(|&l| tree.name(l) == "colonOrSemiColonDelimitedLocant");
        let mut locants = Vec::new();
        if let Some(list) = list {
            let text = tree.value(list);
            let text = text.strip_suffix('-').unwrap_or(&text);
            for part in text.split(':') {
                locants
                    .push(pair(part).ok_or_else(|| Error::new("Expected two locants per bridge"))?);
            }
            if locants.len() != multiplier {
                return Err(Error::new("Mismatch between locant and multiplier counts"));
            }
            self.mol.tree.detach(list);
        }
        self.mol.tree.detach(before);
        Ok((multiplier, locants))
    }

    fn bridge_ring(&mut self, group: NodeId, bridges: &[NodeId]) -> Result<()> {
        let ring = self.mol.group_frag(group)?;
        let name = self.mol.tree.value(group);
        if matches!(name.as_str(), "pyrrolizin" | "pyrrolizidin" | "pyrroliz") {
            let atom = self.mol.require_locant(ring, "7a")?;
            self.mol.remove_locant(atom, "8");
        }
        let mut added: Vec<(Vec<AtomId>, [AtomId; 2])> = Vec::new();
        for &bridge in bridges {
            let (multiplier, locants) = self.bridge_locants(bridge)?;
            let smiles = self
                .mol
                .tree
                .attr(bridge, "value")
                .ok_or_else(missing)?
                .to_string();
            for i in 0..multiplier {
                let new = self.mol.build_smiles(&smiles, group, "none")?;
                let to = if let Some([a, b]) = locants.get(i) {
                    let out = &mut self.mol.frag_mut(new).out_atoms;
                    if out.len() < 2 {
                        return Err(Error::new("A bridge needs two OutAtoms"));
                    }
                    out[0].locant = Some(a.clone());
                    out[1].locant = Some(b.clone());
                    match self.mol.frag(ring).default_in_atom {
                        Some(atom) => atom,
                        None => self.mol.first_atom(ring)?,
                    }
                } else {
                    let possible = self.mol.substitutable_atoms(ring, 1);
                    let &first = possible
                        .first()
                        .ok_or_else(|| Error::new("Unable to find suitable atom to form bridge"))?;
                    if self.mol.is_substitution_ambiguous(&possible, 1) {
                        self.ambiguous(format!("Addition of bridge to: {name}"));
                    }
                    first
                };
                let ends = self.form_epoxide(new, to)?;
                added.push((self.mol.frag(new).atoms.clone(), ends));
                self.mol.incorporate(new, ring)?;
            }
            self.mol.tree.detach(bridge);
        }
        let mut highest = 0;
        while self
            .mol
            .atom_by_locant(ring, &(highest + 1).to_string())
            .is_some()
        {
            highest += 1;
        }
        // The bridge at the highest bridgehead is numbered first.
        added.sort_by_key(|(_, ends)| {
            std::cmp::Reverse(
                self.bridge_locant_number(ends[0])
                    .max(self.bridge_locant_number(ends[1])),
            )
        });
        for (bridge, ends) in added {
            // Incorporated into the ring, a bridge keeps its own atom list.
            let mut atoms = bridge;
            if self.bridge_locant_number(ends[0]) <= self.bridge_locant_number(ends[1]) {
                atoms.reverse();
            }
            for atom in atoms {
                highest += 1;
                self.mol.add_locant(atom, highest.to_string());
            }
        }
        Ok(())
    }
}
