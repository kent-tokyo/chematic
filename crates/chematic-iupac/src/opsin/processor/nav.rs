//! Tree navigation the processor uses.

use super::super::tree::{NodeId, Tree};

pub(in super::super) fn is_sub_bracket_or_root(tree: &Tree, element: NodeId) -> bool {
    matches!(tree.name(element), "substituent" | "bracket" | "root")
}

/// The group before `current`, which need not be a sibling.
pub(in super::super) fn previous_group(tree: &Tree, mut current: NodeId) -> Option<NodeId> {
    if tree.name(current) == "group" {
        current = tree.parent(current)?;
    }
    loop {
        let parent = tree.parent(current)?;
        if tree.name(parent) == "wordRule" {
            return None;
        }
        let Some(mut previous) = tree.previous_sibling(current) else {
            current = parent;
            continue;
        };
        while let Some(&last) = tree.children(previous).last() {
            previous = last;
        }
        let holder = tree.parent(previous)?;
        if let Some(&group) = tree.children_named(holder, "group").last() {
            return Some(group);
        }
        current = if tree.name(previous) == "group" {
            holder
        } else {
            previous
        };
    }
}

pub(in super::super) fn next_group(tree: &Tree, mut current: NodeId) -> Option<NodeId> {
    if tree.name(current) == "group" {
        current = tree.parent(current)?;
    }
    loop {
        let parent = tree.parent(current)?;
        if tree.name(parent) == "molecule" {
            return None;
        }
        let Some(mut next) = tree.next_sibling(current) else {
            current = parent;
            continue;
        };
        while let Some(&first) = tree.children(next).first() {
            next = first;
        }
        let holder = tree.parent(next)?;
        if let Some(&group) = tree.children_named(holder, "group").last() {
            return Some(group);
        }
        current = if tree.name(next) == "group" {
            holder
        } else {
            next
        };
    }
}

/// A new bracket holding `children`, which leave their present places.
pub(in super::super) fn bracket_of(tree: &mut Tree, children: &[NodeId]) -> NodeId {
    let bracket = tree.create("bracket", "");
    tree.set_attr(bracket, "type", "implicit");
    for &child in children {
        tree.detach(child);
        tree.add_child(bracket, child);
    }
    bracket
}

/// The substituents and brackets before `element`, earliest first.
pub(in super::super) fn preceding_substituents(tree: &Tree, element: NodeId) -> Vec<NodeId> {
    let mut found = Vec::new();
    let mut previous = tree.previous_sibling(element);
    while let Some(p) = previous
        && matches!(tree.name(p), "substituent" | "bracket")
    {
        found.push(p);
        previous = tree.previous_sibling(p);
    }
    found.reverse();
    found
}
