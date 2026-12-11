//! Currently open ring-closure labels while parsing one SMILES string.

use std::collections::HashMap;

/// Labels below this use a direct table (every digit and `%nn` label);
/// larger SMILES+ `%(n)` labels fall back to a map.
const DIRECT: usize = 100;

/// Open ring labels: label -> (atom, bond, ring slot, bond count before).
///
/// A direct table for the common labels avoids hashing and heap
/// allocation on every SMILES string; the map stays empty (and
/// unallocated) unless a `%(n)` label of 100 or more is used. Only
/// currently-open labels are kept, so memory is bounded by the parsed
/// graph rather than by a label value supplied by untrusted input.
pub(super) struct OpenRings<V: Copy> {
    direct: [Option<V>; DIRECT],
    direct_len: usize,
    large: HashMap<u32, V>,
}

impl<V: Copy> OpenRings<V> {
    pub(super) fn new() -> Self {
        Self {
            direct: [None; DIRECT],
            direct_len: 0,
            large: HashMap::new(),
        }
    }

    pub(super) fn len(&self) -> usize {
        self.direct_len + self.large.len()
    }

    pub(super) fn remove(&mut self, label: u32) -> Option<V> {
        match self.direct.get_mut(label as usize) {
            Some(slot) => {
                let value = slot.take();
                self.direct_len -= usize::from(value.is_some());
                value
            }
            None => self.large.remove(&label),
        }
    }

    /// Opens `label`; the caller has checked it is not open.
    pub(super) fn insert(&mut self, label: u32, value: V) {
        match self.direct.get_mut(label as usize) {
            Some(slot) => {
                self.direct_len += usize::from(slot.is_none());
                *slot = Some(value);
            }
            None => {
                self.large.insert(label, value);
            }
        }
    }

    /// The lowest open label.
    pub(super) fn min_label(&self) -> Option<u32> {
        if self.direct_len > 0 {
            return self
                .direct
                .iter()
                .position(Option::is_some)
                .map(|i| i as u32);
        }
        self.large.keys().min().copied()
    }
}
