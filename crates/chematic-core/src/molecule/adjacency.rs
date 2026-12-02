use std::ops::Deref;

type Neighbor = (AtomIdx, BondIdx);

/// Ordered neighbors, stored inline for the common degree of four or less.
#[derive(Clone, Debug)]
enum AdjacencyList {
    Inline { len: u8, entries: [Neighbor; 4] },
    Heap(Vec<Neighbor>),
}

impl Default for AdjacencyList {
    fn default() -> Self {
        Self::Inline {
            len: 0,
            entries: [(AtomIdx(0), BondIdx(0)); 4],
        }
    }
}

impl AdjacencyList {
    fn push(&mut self, value: Neighbor) {
        match self {
            Self::Inline { len, entries } if (*len as usize) < entries.len() => {
                entries[*len as usize] = value;
                *len += 1;
            }
            Self::Inline { entries, .. } => {
                let mut values = Vec::with_capacity(8);
                values.extend_from_slice(entries);
                values.push(value);
                *self = Self::Heap(values);
            }
            Self::Heap(values) => values.push(value),
        }
    }
}

impl Deref for AdjacencyList {
    type Target = [Neighbor];
    fn deref(&self) -> &Self::Target {
        match self {
            Self::Inline { len, entries } => &entries[..*len as usize],
            Self::Heap(values) => values,
        }
    }
}

impl<'a> IntoIterator for &'a AdjacencyList {
    type Item = &'a Neighbor;
    type IntoIter = std::slice::Iter<'a, Neighbor>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl FromIterator<Neighbor> for AdjacencyList {
    fn from_iter<T: IntoIterator<Item = Neighbor>>(iter: T) -> Self {
        let mut out = Self::default();
        for value in iter {
            out.push(value);
        }
        out
    }
}

#[cfg(test)]
mod adjacency_tests {
    use super::*;

    #[test]
    fn preserves_order_through_inline_and_heap_storage() {
        let values: Vec<_> = (0..12).map(|i| (AtomIdx(i), BondIdx(20 - i))).collect();
        let mut list = AdjacencyList::default();
        assert!(list.is_empty());
        for (i, value) in values.iter().copied().enumerate() {
            list.push(value);
            assert_eq!(&*list, &values[..=i]);
            assert_eq!(&*list.clone(), &values[..=i]);
        }
        let collected: AdjacencyList = values.iter().copied().collect();
        assert_eq!(&*collected, values.as_slice());
    }

    #[test]
    fn high_degree_clone_and_edits_preserve_original_graph_and_order() {
        let mut builder = MoleculeBuilder::new();
        let center = builder.add_atom(Atom::organic(Element::C));
        let leaves: Vec<_> = (0..7)
            .map(|_| builder.add_atom(Atom::organic(Element::N)))
            .collect();
        for &leaf in &leaves {
            builder.add_bond(center, leaf, BondOrder::Single).unwrap();
        }
        let source = builder.build();
        let original: Vec<_> = source.neighbors(center).collect();
        let mut edited = source.clone();
        edited.remove_atom(leaves[2]);
        assert_eq!(source.neighbors(center).collect::<Vec<_>>(), original);
        assert_eq!(edited.degree(center), 6);
        assert!(source.adjacency_in_bond_order());
        assert!(edited.adjacency_in_bond_order());
        assert_eq!(edited.neighbor_slice(center).len(), 6);
    }
}
