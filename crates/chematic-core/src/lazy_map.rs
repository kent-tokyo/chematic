//! Hash containers that allocate only when they first hold an entry.
//!
//! `Molecule` keeps several index-keyed metadata tables (stereo neighbour
//! orders, bond directions, R-group labels, …) that are empty for most
//! molecules. An empty `HashMap` is 48 bytes inline, so nine of them made up
//! three quarters of a `Molecule` value. These wrappers are one pointer each
//! and behave exactly like the `HashMap`/`HashSet` they hold, including
//! iteration order, once something is inserted.
use std::collections::{HashMap, HashSet, hash_map};
use std::hash::Hash;

/// A `HashMap` boxed on first insertion; one pointer while empty.
#[derive(Clone, Debug)]
#[allow(clippy::box_collection)] // One pointer while empty is the point.
pub(crate) struct LazyMap<K, V>(Option<Box<HashMap<K, V>>>);

impl<K, V> Default for LazyMap<K, V> {
    fn default() -> Self {
        Self(None)
    }
}

impl<K: Eq + Hash, V: PartialEq> PartialEq for LazyMap<K, V> {
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && (self.is_empty() || self.0 == other.0)
    }
}

impl<K: Eq + Hash, V> LazyMap<K, V> {
    pub(crate) fn new() -> Self {
        Self(None)
    }

    pub(crate) fn get(&self, key: &K) -> Option<&V> {
        self.0.as_ref()?.get(key)
    }

    pub(crate) fn get_mut(&mut self, key: &K) -> Option<&mut V> {
        self.0.as_mut()?.get_mut(key)
    }

    pub(crate) fn contains_key(&self, key: &K) -> bool {
        self.0.as_ref().is_some_and(|map| map.contains_key(key))
    }

    pub(crate) fn insert(&mut self, key: K, value: V) -> Option<V> {
        self.0
            .get_or_insert_with(Default::default)
            .insert(key, value)
    }

    pub(crate) fn remove(&mut self, key: &K) -> Option<V> {
        self.0.as_mut()?.remove(key)
    }

    pub(crate) fn len(&self) -> usize {
        self.0.as_ref().map_or(0, |map| map.len())
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub(crate) fn clear(&mut self) {
        self.0 = None;
    }

    pub(crate) fn iter(&self) -> LazyIter<'_, K, V> {
        LazyIter(self.0.as_ref().map(|map| map.iter()))
    }

    pub(crate) fn keys(&self) -> impl Iterator<Item = &K> {
        self.iter().map(|(key, _)| key)
    }

    pub(crate) fn values_mut(&mut self) -> impl Iterator<Item = &mut V> {
        self.0.iter_mut().flat_map(|map| map.values_mut())
    }

    pub(crate) fn retain(&mut self, keep: impl FnMut(&K, &mut V) -> bool) {
        if let Some(map) = &mut self.0 {
            map.retain(keep);
        }
    }
}

impl<K: Eq + Hash, V> std::ops::Index<&K> for LazyMap<K, V> {
    type Output = V;
    /// Panics when `key` is absent, like `HashMap`'s indexing.
    fn index(&self, key: &K) -> &V {
        self.get(key).expect("key not present in LazyMap")
    }
}

/// Borrowing iterator of a [`LazyMap`].
pub(crate) struct LazyIter<'a, K, V>(Option<hash_map::Iter<'a, K, V>>);

impl<'a, K, V> Iterator for LazyIter<'a, K, V> {
    type Item = (&'a K, &'a V);
    fn next(&mut self) -> Option<Self::Item> {
        self.0.as_mut()?.next()
    }
    fn size_hint(&self) -> (usize, Option<usize>) {
        self.0
            .as_ref()
            .map_or((0, Some(0)), |iter| iter.size_hint())
    }
}

impl<'a, K: Eq + Hash, V> IntoIterator for &'a LazyMap<K, V> {
    type Item = (&'a K, &'a V);
    type IntoIter = LazyIter<'a, K, V>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<K, V> IntoIterator for LazyMap<K, V> {
    type Item = (K, V);
    type IntoIter = std::iter::Flatten<std::option::IntoIter<HashMap<K, V>>>;
    fn into_iter(self) -> Self::IntoIter {
        self.0.map(|map| *map).into_iter().flatten()
    }
}

impl<K: Eq + Hash, V> Extend<(K, V)> for LazyMap<K, V> {
    fn extend<I: IntoIterator<Item = (K, V)>>(&mut self, iter: I) {
        let mut iter = iter.into_iter().peekable();
        if iter.peek().is_some() {
            self.0.get_or_insert_with(Default::default).extend(iter);
        }
    }
}

impl<K: Eq + Hash, V> FromIterator<(K, V)> for LazyMap<K, V> {
    fn from_iter<I: IntoIterator<Item = (K, V)>>(iter: I) -> Self {
        let mut map = Self::new();
        map.extend(iter);
        map
    }
}

/// A `HashSet` boxed on first insertion; one pointer while empty.
#[derive(Clone, Debug)]
#[allow(clippy::box_collection)] // One pointer while empty is the point.
pub(crate) struct LazySet<T>(Option<Box<HashSet<T>>>);

impl<T> Default for LazySet<T> {
    fn default() -> Self {
        Self(None)
    }
}

impl<T: Eq + Hash> PartialEq for LazySet<T> {
    fn eq(&self, other: &Self) -> bool {
        let len = |set: &Self| set.0.as_ref().map_or(0, |set| set.len());
        len(self) == len(other) && (len(self) == 0 || self.0 == other.0)
    }
}

impl<T: Eq + Hash> LazySet<T> {
    pub(crate) fn new() -> Self {
        Self(None)
    }

    pub(crate) fn contains(&self, value: &T) -> bool {
        self.0.as_ref().is_some_and(|set| set.contains(value))
    }

    pub(crate) fn insert(&mut self, value: T) -> bool {
        self.0.get_or_insert_with(Default::default).insert(value)
    }

    pub(crate) fn remove(&mut self, value: &T) -> bool {
        self.0.as_mut().is_some_and(|set| set.remove(value))
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = &T> {
        self.0.iter().flat_map(|set| set.iter())
    }

    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.0.as_ref().is_none_or(|set| set.is_empty())
    }
}

impl<'a, T: Eq + Hash> IntoIterator for &'a LazySet<T> {
    type Item = &'a T;
    type IntoIter = Box<dyn Iterator<Item = &'a T> + 'a>;
    fn into_iter(self) -> Self::IntoIter {
        Box::new(self.iter())
    }
}

impl<T> IntoIterator for LazySet<T> {
    type Item = T;
    type IntoIter = std::iter::Flatten<std::option::IntoIter<HashSet<T>>>;
    fn into_iter(self) -> Self::IntoIter {
        self.0.map(|set| *set).into_iter().flatten()
    }
}

impl<T: Eq + Hash> Extend<T> for LazySet<T> {
    fn extend<I: IntoIterator<Item = T>>(&mut self, iter: I) {
        let mut iter = iter.into_iter().peekable();
        if iter.peek().is_some() {
            self.0.get_or_insert_with(Default::default).extend(iter);
        }
    }
}

impl<T: Eq + Hash> FromIterator<T> for LazySet<T> {
    fn from_iter<I: IntoIterator<Item = T>>(iter: I) -> Self {
        let mut set = Self::new();
        set.extend(iter);
        set
    }
}

#[cfg(test)]
mod tests {
    use super::{LazyMap, LazySet};

    #[test]
    fn empty_containers_do_not_allocate_and_behave_like_hash_containers() {
        let mut map: LazyMap<u32, u64> = LazyMap::new();
        assert!(map.0.is_none() && map.is_empty() && map.get(&1).is_none());
        assert_eq!(map.remove(&1), None);
        map.extend(std::iter::empty());
        assert!(map.0.is_none());
        assert_eq!(map.insert(3, 30), None);
        assert_eq!(map.insert(3, 31), Some(30));
        *map.get_mut(&3).unwrap() += 1;
        assert_eq!(map.get(&3), Some(&32));
        assert!(map.contains_key(&3) && map.len() == 1);
        for value in map.values_mut() {
            *value += 1;
        }
        assert_eq!(map.iter().collect::<Vec<_>>(), [(&3, &33)]);
        map.clear();
        assert!(map.0.is_none());

        let mut set: LazySet<u32> = [4, 5].into_iter().collect();
        assert!(set.contains(&4) && !set.contains(&6));
        assert!(set.remove(&4) && !set.remove(&4));
        assert_eq!(set.iter().collect::<Vec<_>>(), [&5]);
        assert_eq!(LazySet::<u32>::new().iter().count(), 0);
    }

    #[test]
    fn a_lazy_container_is_one_pointer() {
        assert_eq!(std::mem::size_of::<LazyMap<u32, Vec<u32>>>(), 8);
        assert_eq!(std::mem::size_of::<LazySet<u32>>(), 8);
    }
}
