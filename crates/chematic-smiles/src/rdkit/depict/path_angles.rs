/// The pairs `removeCollisionsPathAngleExpansion` has given up on or turned.
type AtomPair = (usize, usize);

fn unordered(c: AtomPair) -> AtomPair {
    (c.0.min(c.1), c.0.max(c.1))
}

/// The angle between two vectors, or `None` when one has no length.
fn angle_between(a: P, b: P) -> Option<f64> {
    let denominator = a.length_sq().sqrt() * b.length_sq().sqrt();
    (denominator >= 1e-8).then(|| (a.dot(b) / denominator).clamp(-1.0, 1.0).acos())
}

impl EFrag {
    /// The collisions this stage works on: clashes of atoms that are not
    /// bonded, and only when there are none, crossing bonds as well.
    fn path_angle_collisions(&mut self, ctx: &Ctx) -> Vec<AtomPair> {
        let mut res = self.find_collisions(ctx, false);
        res.retain(|c| ctx.mol.bond_between(c.0, c.1).is_none());
        if res.is_empty() {
            self.push_bond_crossings(ctx, &mut res);
        }
        res
    }

    /// `getAtomsOnSide`: the embedded atoms reached from `start` without
    /// passing `center` or `exclude`.
    fn atoms_on_side(&self, ctx: &Ctx, center: usize, start: usize, exclude: usize) -> Vec<usize> {
        let mut seen = vec![false; ctx.n];
        seen[center] = true;
        seen[exclude] = true;
        let mut queue = std::collections::VecDeque::from([start]);
        let mut res = Vec::new();
        while let Some(at) = queue.pop_front() {
            if std::mem::replace(&mut seen[at], true) {
                continue;
            }
            if self.has(at) {
                res.push(at);
            }
            queue.extend(ctx.mol.nbrs(at).filter(|&nb| !seen[nb]));
        }
        res
    }

    /// `openAngleByIncrement`: widens the angle `path[0]`-`path[1]`-`path[2]`
    /// by turning one side about the middle atom. `false` when neither side
    /// may move.
    fn open_angle_by_increment(&mut self, ctx: &Ctx, path: &[usize]) -> DResult<bool> {
        let (prev, center, next) = (path[0], path[1], path[2]);
        let pivot = self.loc(center)?;
        let v1 = self.loc(prev)?.sub(pivot);
        let v2 = self.loc(next)?.sub(pivot);
        let side1 = self.atoms_on_side(ctx, center, prev, next);
        let side2 = self.atoms_on_side(ctx, center, next, prev);
        // A cycle through the middle atom would be distorted.
        if side2.iter().any(|a| side1.contains(a)) {
            return Ok(false);
        }
        let fixed = |side: &[usize]| side.iter().any(|a| self.ea.get(a).is_some_and(|e| e.fixed));
        let (fixed1, fixed2) = (fixed(&side1), fixed(&side2));
        if fixed1 && fixed2 {
            return Ok(false);
        }
        let turn_first = fixed2 || (!fixed1 && side1.len() < side2.len());
        let (moved, still, probe) = if turn_first {
            (side1, v2, prev)
        } else {
            (side2, v1, next)
        };
        let Some(original) = angle_between(v1, v2) else {
            return Ok(false);
        };
        for candidate in [ANGLE_EXPANSION_INCREMENT, -ANGLE_EXPANSION_INCREMENT] {
            let mut point = self.loc(probe)?;
            T2::rotation_about(pivot, candidate).apply(&mut point);
            if angle_between(point.sub(pivot), still).is_some_and(|a| a > original + 1e-8) {
                let turn = T2::rotation_about(pivot, candidate);
                for &a in &moved {
                    turn.apply(&mut self.at(a).loc);
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Opens each angle along the path between `pair` that is not inside one
    /// ring by one step, up to the limit kept in `turned`.
    fn open_path_angles(
        &mut self,
        ctx: &Ctx,
        pair: AtomPair,
        turned: &mut BTreeMap<(AtomPair, usize), f64>,
    ) -> DResult<bool> {
        let path = ctx.shortest_path(pair.0, pair.1);
        let ri = ctx.mol.ring_info();
        let mut any = false;
        for w in path.windows(3) {
            let in_one_ring = ri
                .atom_rings
                .iter()
                .any(|r| w.iter().all(|a| r.contains(a)));
            let total = turned.entry((unordered(pair), w[1])).or_insert(0.0);
            if in_one_ring || *total >= MAX_ANGLE_EXPANSION {
                continue;
            }
            if self.open_angle_by_increment(ctx, w)? {
                *turned.entry((unordered(pair), w[1])).or_insert(0.0) += ANGLE_EXPANSION_INCREMENT;
                any = true;
            }
        }
        Ok(any)
    }

    /// `removeCollisionsPathAngleExpansion` (on by default from 2026.09).
    fn remove_collisions_path_angle_expansion(&mut self, ctx: &Ctx) -> DResult<()> {
        let mut skipped: Vec<AtomPair> = Vec::new();
        let mut all = self.path_angle_collisions(ctx);
        let mut colls = all.clone();
        let mut turned = BTreeMap::new();
        for _ in 0..MAX_ANGLE_EXPANSION_ITERS {
            let Some(&pair) = colls.first() else {
                break;
            };
            let count = all.len();
            let saved: Vec<(usize, P)> = self.ea.iter().map(|(&k, a)| (k, a.loc)).collect();
            if !self.open_path_angles(ctx, pair, &mut turned)? {
                skipped.push(unordered(pair));
                colls.remove(0);
                continue;
            }
            let next = self.path_angle_collisions(ctx);
            if next.len() > count {
                for (k, loc) in saved {
                    self.at(k).loc = loc;
                }
                turned.retain(|key, _| key.0 != unordered(pair));
                skipped.push(unordered(pair));
                all = self.path_angle_collisions(ctx);
            } else {
                all = next;
            }
            colls = all.clone();
            colls.retain(|&c| !skipped.contains(&unordered(c)));
        }
        Ok(())
    }
}
