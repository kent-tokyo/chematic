//! Auxiliary descriptors of atropisomer axes met inside another centre's digraph.
//!
//! RDKit's `CIPLabeler::labelAux` gives every configured axis in the digraph an
//! auxiliary P/M (or p/m) on the occurrence of its end atom nearer the root,
//! labelled within that digraph. Rules 4 and 5 then treat `M` like `R` and `P`
//! like `S` (`PairList::ref`, `Rule5::ord`); `m`/`p` order like `r`/`s` in Rule
//! 4c. This module returns the descriptor already mapped onto [`CipCode`].

use std::cmp::Ordering;
use std::collections::HashMap;

use chematic_core::{AtomIdx, CipCode, Element, Molecule};

use crate::compare::{CipCompareError, CompareContext, rank_children};
use crate::digraph::CipDigraph;
use crate::node::{CipNodeKind, NodeId};

/// The auxiliary axis descriptor carried by `node` (an occurrence of
/// `atom_idx`), or `None` when the node is not the near end of a configured
/// axis or an end's ligands stay tied.
pub(crate) fn resolve_axis(
    graph: &mut CipDigraph,
    mol: &Molecule,
    node: NodeId,
    atom_idx: AtomIdx,
    cache: &mut HashMap<NodeId, Option<CipCode>>,
) -> Result<Option<CipCode>, CipCompareError> {
    let Some(parent) = graph.node(node).parent else {
        return Ok(None);
    };
    let parent_atom = atom_of(graph, parent);
    let children = graph
        .expand_child_ids(node)
        .map_err(CipCompareError::Digraph)?;
    // As in `labelAux`, a later axis on the same node wins.
    let mut label = None;
    for (bond, atrop) in mol.atropisomers() {
        let entry = mol.bond(bond);
        let far_atom = match (entry.atom1, entry.atom2) {
            (a, b) if a == atom_idx => b,
            (a, b) if b == atom_idx => a,
            _ => continue,
        };
        // The far end's own occurrence carries the label when it is the parent.
        if parent_atom == Some(far_atom) {
            continue;
        }
        let Some(far) = children
            .iter()
            .copied()
            .find(|&c| atom_of(graph, c) == Some(far_atom))
        else {
            continue;
        };
        if let Some(code) = label_axis(graph, mol, [node, far], parent, atrop, cache)? {
            label = Some(code);
        }
    }
    Ok(label)
}

fn atom_of(graph: &CipDigraph, node: NodeId) -> Option<AtomIdx> {
    match graph.node(node).kind {
        CipNodeKind::Atom { atom_idx } => Some(atom_idx),
        _ => None,
    }
}

/// Label one axis from its near-end occurrence `ends[0]` and far-end child
/// `ends[1]`.
fn label_axis(
    graph: &mut CipDigraph,
    mol: &Molecule,
    ends: [NodeId; 2],
    parent: NodeId,
    atrop: chematic_core::bond::Atropisomer,
    cache: &mut HashMap<NodeId, Option<CipCode>>,
) -> Result<Option<CipCode>, CipCompareError> {
    let mut clockwise = atrop.clockwise;
    let mut pseudo = false;
    for (slot, &end) in ends.iter().enumerate() {
        let other = ends[1 - slot];
        let heavy_child = |graph: &CipDigraph, id: NodeId| {
            id != other && atom_of(graph, id).is_some_and(|a| mol.atom(a).element != Element::H)
        };
        let forward: Vec<NodeId> = graph
            .expand_child_ids(end)
            .map_err(CipCompareError::Digraph)?
            .iter()
            .copied()
            .filter(|&id| heavy_child(graph, id))
            .collect();
        let back = (slot == 0 && heavy_child(graph, parent)).then_some(parent);
        let Some((top, end_pseudo)) = top_ligand(graph, mol, end, &forward, back, cache)? else {
            return Ok(None);
        };
        pseudo ^= end_pseudo;
        let end_atom = atom_of(graph, end).expect("axis ends are atoms");
        let Some(&reference) = atrop
            .references
            .iter()
            .find(|&&r| mol.neighbors(end_atom).any(|(n, _)| n == r))
        else {
            return Ok(None);
        };
        if atom_of(graph, top) != Some(reference) {
            clockwise = !clockwise;
        }
    }
    // M ~ R and P ~ S; m/p order like r/s.
    Ok(Some(match (clockwise, pseudo) {
        (true, false) => CipCode::S,
        (false, false) => CipCode::R,
        (true, true) => CipCode::LowerS,
        (false, true) => CipCode::LowerR,
    }))
}

/// The highest-ranked ligand of an axis end and whether its ranking was
/// pseudoasymmetric. `back` is the ligand towards the digraph root, ranked
/// by Rule 1a as for embedded tetrahedral centres.
fn top_ligand(
    graph: &mut CipDigraph,
    mol: &Molecule,
    end: NodeId,
    forward: &[NodeId],
    back: Option<NodeId>,
    cache: &mut HashMap<NodeId, Option<CipCode>>,
) -> Result<Option<(NodeId, bool)>, CipCompareError> {
    let mut ctx = CompareContext::new();
    let groups = rank_children(graph, forward, &mut ctx)?;
    let groups = crate::rule3::refine(graph, groups, &mut ctx)?;
    let (groups, flips) = crate::rule4b::refine_stereo_groups(graph, mol, groups, forward, cache)?;
    let Some(best) = groups.first() else {
        return Ok(back.map(|b| (b, false)));
    };
    let [best] = best.as_slice() else {
        return Ok(None);
    };
    let pseudo = flips % 2 == 1;
    let Some(back) = back else {
        return Ok(Some((*best, pseudo)));
    };
    if forward.len() != 1 {
        // A two-ligand end has one forward ligand besides the back one.
        return Ok(None);
    }
    let item = crate::auxiliary::BackItem::Ascending {
        ancestor: back,
        came_from: end,
    };
    Ok(
        match crate::auxiliary::compare_rule1a_only(graph, item, *best, &mut ctx)? {
            Ordering::Greater => Some((back, false)),
            Ordering::Less => Some((*best, false)),
            Ordering::Equal => None,
        },
    )
}
