// ---------------------------------------------------------------------------
// Connectivity utilities
// ---------------------------------------------------------------------------

impl Molecule {
    /// Return `true` if the molecule has exactly one connected component
    /// (i.e. every atom can be reached from every other atom).
    pub fn is_connected(&self) -> bool {
        let n = self.atoms.len();
        if n == 0 {
            return true;
        }
        let mut visited = vec![false; n];
        let mut stack = vec![AtomIdx(0)];
        visited[0] = true;
        let mut count = 1;
        while let Some(cur) = stack.pop() {
            for (nb, _) in self.neighbors(cur) {
                if !visited[nb.0 as usize] {
                    visited[nb.0 as usize] = true;
                    count += 1;
                    stack.push(nb);
                }
            }
        }
        count == n
    }

    /// Split the molecule into its connected components.
    ///
    /// Returns a `Vec` of sub-molecules, one per component.  Atoms are
    /// renumbered within each sub-molecule starting at index 0. Stereo
    /// (chirality neighbour order, double-bond directions, atropisomers,
    /// enhanced stereo groups), R labels and atom tags are remapped into
    /// each fragment, as when the other atoms are deleted.
    /// [`Self::fragments_with_source_atoms`] also returns, per fragment, the
    /// original index of each renumbered atom.
    pub fn fragments(&self) -> Vec<Molecule> {
        self.fragments_with_source_atoms()
            .into_iter()
            .map(|(fragment, _)| fragment)
            .collect()
    }

    /// [`Self::fragments`], also returning for each fragment the index in
    /// `self` of every fragment atom: `source[i]` is the original index of
    /// fragment atom `AtomIdx(i)`.
    ///
    /// Fragments are ordered by their lowest original atom index and keep
    /// the original relative atom order, so each `source` vector is strictly
    /// increasing and the vectors together partition `0..self.atom_count()`.
    pub fn fragments_with_source_atoms(&self) -> Vec<(Molecule, Vec<AtomIdx>)> {
        let n = self.atoms.len();
        if n == 0 {
            return vec![];
        }

        let mut component: Vec<usize> = vec![usize::MAX; n];
        let mut comp_id = 0;

        for start in 0..n {
            if component[start] != usize::MAX {
                continue;
            }
            let mut stack = vec![start];
            component[start] = comp_id;
            while let Some(cur) = stack.pop() {
                for (nb, _) in self.neighbors(AtomIdx(cur as u32)) {
                    let ni = nb.0 as usize;
                    if component[ni] == usize::MAX {
                        component[ni] = comp_id;
                        stack.push(ni);
                    }
                }
            }
            comp_id += 1;
        }

        if comp_id == 1 {
            return vec![(self.clone(), (0..n as u32).map(AtomIdx).collect())];
        }
        // Each fragment is cut out with `remove_atoms_mask`, the same path
        // as atom deletion, so chirality neighbour order, bond directions,
        // atropisomers, enhanced stereo groups, R labels and tags are
        // remapped instead of dropped. Rebuilding a fragment from bare atoms
        // and bonds lost the stereo neighbour order and could invert
        // tetrahedral centres. Halving the component range keeps the cost
        // at O(n log k) for k fragments rather than O(n k).
        let source: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).collect();
        let mut out = Vec::with_capacity(comp_id);
        split_components(self.clone(), component, source, 0, comp_id, &mut out);
        out
    }
}

/// Split `mol`, whose atoms belong to components `lo..hi` (`component[i]`
/// for atom `i`, `source[i]` its index in the original molecule), into one
/// molecule per component, appended to `out` in component order.
fn split_components(
    mol: Molecule,
    component: Vec<usize>,
    source: Vec<AtomIdx>,
    lo: usize,
    hi: usize,
    out: &mut Vec<(Molecule, Vec<AtomIdx>)>,
) {
    if hi - lo == 1 {
        out.push((mol, source));
        return;
    }
    let mid = lo + (hi - lo) / 2;
    let mut halves = Vec::with_capacity(2);
    for (keep_lo, keep_hi) in [(lo, mid), (mid, hi)] {
        let remove: Vec<bool> = component
            .iter()
            .map(|&c| !(keep_lo..keep_hi).contains(&c))
            .collect();
        let mut half = mol.clone();
        half.remove_atoms_mask(&remove);
        let kept = |values: &[usize]| -> Vec<usize> {
            values
                .iter()
                .zip(&remove)
                .filter_map(|(&v, &r)| (!r).then_some(v))
                .collect()
        };
        let half_component = kept(&component);
        let half_source: Vec<AtomIdx> = source
            .iter()
            .zip(&remove)
            .filter_map(|(&a, &r)| (!r).then_some(a))
            .collect();
        halves.push((half, half_component, half_source, keep_lo, keep_hi));
    }
    for (half, half_component, half_source, keep_lo, keep_hi) in halves {
        split_components(half, half_component, half_source, keep_lo, keep_hi, out);
    }
}
