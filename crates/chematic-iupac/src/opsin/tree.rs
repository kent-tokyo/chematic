//! OPSIN's parse tree: elements with a name, attributes and children.
//! Token elements also hold the text of their token.

/// Index of an element in its [`Tree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct NodeId(u32);

impl NodeId {
    /// The root of every tree.
    pub const ROOT: NodeId = NodeId(0);

    fn index(self) -> usize {
        self.0 as usize
    }
}

#[derive(Debug, Clone)]
struct Node {
    name: &'static str,
    /// Token text; unused while the element has children.
    text: String,
    attributes: Vec<(&'static str, String)>,
    children: Vec<NodeId>,
    parent: Option<NodeId>,
}

/// An arena of elements. Detached elements stay in the arena.
#[derive(Debug, Clone)]
pub struct Tree {
    nodes: Vec<Node>,
}

impl Tree {
    /// A tree with one empty element called `root`.
    pub fn new(root: &'static str) -> Self {
        let mut tree = Tree { nodes: Vec::new() };
        tree.create(root, String::new());
        tree
    }

    /// A new element that is not yet in the tree.
    pub fn create(&mut self, name: &'static str, text: impl Into<String>) -> NodeId {
        let id = NodeId(self.nodes.len() as u32);
        self.nodes.push(Node {
            name,
            text: text.into(),
            attributes: Vec::new(),
            children: Vec::new(),
            parent: None,
        });
        id
    }

    pub fn name(&self, id: NodeId) -> &'static str {
        self.nodes[id.index()].name
    }

    pub fn set_name(&mut self, id: NodeId, name: &'static str) {
        self.nodes[id.index()].name = name;
    }

    /// The token text, or the concatenated text of the children.
    pub fn value(&self, id: NodeId) -> String {
        let node = &self.nodes[id.index()];
        if node.children.is_empty() {
            return node.text.clone();
        }
        node.children.iter().map(|&c| self.value(c)).collect()
    }

    pub fn set_value(&mut self, id: NodeId, text: impl Into<String>) {
        self.nodes[id.index()].text = text.into();
    }

    pub fn attr(&self, id: NodeId, name: &str) -> Option<&str> {
        self.nodes[id.index()]
            .attributes
            .iter()
            .find(|a| a.0 == name)
            .map(|a| a.1.as_str())
    }

    pub fn attributes(&self, id: NodeId) -> &[(&'static str, String)] {
        &self.nodes[id.index()].attributes
    }

    /// Set an attribute, replacing one of the same name.
    pub fn set_attr(&mut self, id: NodeId, name: &'static str, value: impl Into<String>) {
        let attributes = &mut self.nodes[id.index()].attributes;
        match attributes.iter_mut().find(|a| a.0 == name) {
            Some(a) => a.1 = value.into(),
            None => attributes.push((name, value.into())),
        }
    }

    pub fn remove_attr(&mut self, id: NodeId, name: &str) {
        self.nodes[id.index()].attributes.retain(|a| a.0 != name);
    }

    pub fn children(&self, id: NodeId) -> &[NodeId] {
        &self.nodes[id.index()].children
    }

    pub fn parent(&self, id: NodeId) -> Option<NodeId> {
        self.nodes[id.index()].parent
    }

    /// The children called `name`, in order.
    pub fn children_named(&self, id: NodeId, name: &str) -> Vec<NodeId> {
        let mut found = self.children(id).to_vec();
        found.retain(|&c| self.name(c) == name);
        found
    }

    pub fn first_child_named(&self, id: NodeId, name: &str) -> Option<NodeId> {
        self.children(id)
            .iter()
            .copied()
            .find(|&c| self.name(c) == name)
    }

    /// Append `child`, which must be detached.
    pub fn add_child(&mut self, id: NodeId, child: NodeId) {
        self.insert_child(id, self.children(id).len(), child);
    }

    pub fn insert_child(&mut self, id: NodeId, index: usize, child: NodeId) {
        debug_assert!(self.parent(child).is_none());
        self.nodes[id.index()].children.insert(index, child);
        self.nodes[child.index()].parent = Some(id);
    }

    /// Position of `id` among its siblings.
    pub fn position(&self, id: NodeId) -> Option<usize> {
        let parent = self.parent(id)?;
        self.children(parent).iter().position(|&c| c == id)
    }

    pub fn detach(&mut self, id: NodeId) {
        if let Some(parent) = self.parent(id) {
            self.nodes[parent.index()].children.retain(|&c| c != id);
            self.nodes[id.index()].parent = None;
        }
    }

    pub fn insert_after(&mut self, sibling: NodeId, new: NodeId) {
        if let (Some(parent), Some(at)) = (self.parent(sibling), self.position(sibling)) {
            self.insert_child(parent, at + 1, new);
        }
    }

    pub fn previous_sibling(&self, id: NodeId) -> Option<NodeId> {
        let at = self.position(id)?;
        let parent = self.parent(id)?;
        at.checked_sub(1).map(|i| self.children(parent)[i])
    }

    pub fn next_sibling(&self, id: NodeId) -> Option<NodeId> {
        let at = self.position(id)?;
        let parent = self.parent(id)?;
        self.children(parent).get(at + 1).copied()
    }

    /// A detached copy of `id` and everything below it.
    pub fn deep_copy(&mut self, id: NodeId) -> NodeId {
        let mut node = self.nodes[id.index()].clone();
        node.parent = None;
        node.children = Vec::new();
        let copy = NodeId(self.nodes.len() as u32);
        self.nodes.push(node);
        for child in self.children(id).to_vec() {
            let child = self.deep_copy(child);
            self.add_child(copy, child);
        }
        copy
    }

    pub fn insert_before(&mut self, sibling: NodeId, new: NodeId) {
        if let (Some(parent), Some(at)) = (self.parent(sibling), self.position(sibling)) {
            self.insert_child(parent, at, new);
        }
    }

    /// The deepest first or last element of `id`.
    fn childless_edge(&self, mut id: NodeId, last: bool) -> NodeId {
        loop {
            let children = self.children(id);
            let next = if last {
                children.last()
            } else {
                children.first()
            };
            match next {
                Some(&c) => id = c,
                None => return id,
            }
        }
    }

    /// The next token in document order (`OpsinTools.getNext`). With
    /// `connected`, the search stops at the top of the molecule.
    pub fn next_token(&self, mut id: NodeId, connected: bool) -> Option<NodeId> {
        loop {
            let parent = self.parent(id)?;
            if connected && self.name(parent) == "molecule" {
                return None;
            }
            match self.next_sibling(id) {
                Some(next) => return Some(self.childless_edge(next, false)),
                None => id = parent,
            }
        }
    }

    /// The previous token in document order (`OpsinTools.getPrevious`).
    pub fn previous_token(&self, mut id: NodeId) -> Option<NodeId> {
        loop {
            let parent = self.parent(id)?;
            if self.name(parent) == "molecule" {
                return None;
            }
            match self.previous_sibling(id) {
                Some(previous) => return Some(self.childless_edge(previous, true)),
                None => id = parent,
            }
        }
    }

    /// The first later sibling called `name`.
    pub fn next_sibling_named(&self, mut id: NodeId, name: &str) -> Option<NodeId> {
        while let Some(next) = self.next_sibling(id) {
            if self.name(next) == name {
                return Some(next);
            }
            id = next;
        }
        None
    }

    /// The nearest earlier sibling called `name`.
    pub fn previous_sibling_named(&self, mut id: NodeId, name: &str) -> Option<NodeId> {
        while let Some(previous) = self.previous_sibling(id) {
            if self.name(previous) == name {
                return Some(previous);
            }
            id = previous;
        }
        None
    }

    pub fn next_sibling_ignoring(&self, mut id: NodeId, ignored: &[&str]) -> Option<NodeId> {
        while let Some(next) = self.next_sibling(id) {
            if !ignored.contains(&self.name(next)) {
                return Some(next);
            }
            id = next;
        }
        None
    }

    pub fn previous_sibling_ignoring(&self, mut id: NodeId, ignored: &[&str]) -> Option<NodeId> {
        while let Some(previous) = self.previous_sibling(id) {
            if !ignored.contains(&self.name(previous)) {
                return Some(previous);
            }
            id = previous;
        }
        None
    }

    /// Every element below `id` with one of `names`, in document order.
    pub fn descendants_among(&self, id: NodeId, names: &[&str]) -> Vec<NodeId> {
        let mut found = Vec::new();
        let mut stack: Vec<NodeId> = self.children(id).iter().rev().copied().collect();
        while let Some(next) = stack.pop() {
            if names.contains(&self.name(next)) {
                found.push(next);
            }
            stack.extend(self.children(next).iter().rev());
        }
        found
    }

    /// Add an attribute. OPSIN reads the first of two with one name, so an
    /// existing one wins.
    pub fn add_attr(&mut self, id: NodeId, name: &'static str, value: impl Into<String>) {
        if self.attr(id, name).is_none() {
            self.set_attr(id, name, value);
        }
    }

    /// Every element below `id` called `name`, in document order.
    pub fn descendants_named(&self, id: NodeId, name: &str) -> Vec<NodeId> {
        let mut found = Vec::new();
        let mut stack: Vec<NodeId> = self.children(id).iter().rev().copied().collect();
        while let Some(next) = stack.pop() {
            if self.name(next) == name {
                found.push(next);
            }
            stack.extend(self.children(next).iter().rev());
        }
        found
    }

    /// Number of elements below `id`, and of those without children
    /// (`id` itself included when it has none).
    pub fn counts(&self, id: NodeId) -> (usize, usize) {
        let (mut elements, mut childless) = (0, 0);
        let mut stack = vec![id];
        while let Some(next) = stack.pop() {
            let children = self.children(next);
            if children.is_empty() {
                childless += 1;
            } else {
                elements += children.len();
                stack.extend_from_slice(children);
            }
        }
        (elements, childless)
    }

    /// One line per tree, for comparison with OPSIN.
    pub fn dump(&self, id: NodeId, out: &mut String) {
        out.push_str(self.name(id));
        let mut attributes: Vec<_> = self.attributes(id).iter().collect();
        attributes.sort();
        out.push('[');
        for (name, value) in attributes {
            out.push_str(name);
            out.push('=');
            out.push_str(value);
            out.push(';');
        }
        out.push(']');
        out.push('{');
        if self.children(id).is_empty() {
            out.push_str(&self.value(id));
        }
        for &child in self.children(id) {
            self.dump(child, out);
        }
        out.push('}');
    }
}
