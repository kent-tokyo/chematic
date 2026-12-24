//! Substituent prefixes: alkyl, aryl, acyl and oxy groups.

use super::*;

impl<'n, 'a> General<'n, 'a> {
    /// Name the substituent that starts at `first`, attached to `from`.
    pub(super) fn sub(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let mol = self.mol;
        let atom = mol.atom(first);
        if atom.charge != 0 {
            return Err(NS);
        }
        let heavy = self.heavy(first);
        let rest: Vec<(AtomIdx, BondOrder)> = heavy
            .iter()
            .copied()
            .filter(|&(nb, _)| nb != from)
            .collect();
        match self.an(first) {
            an @ (9 | 17 | 35 | 53) => {
                if !rest.is_empty() {
                    return Err(NS);
                }
                self.mark(first);
                Ok(Sub::simple(halogen_prefix(an).ok_or(NS)?))
            }
            8 => {
                self.mark(first);
                match rest[..] {
                    [] if self.total_h(first) == 1 => Ok(Sub::simple("hydroxy")),
                    [(x, BondOrder::Single)] if self.an(x) == 6 => self.oxy_sub(first, x),
                    _ => Err(NS),
                }
            }
            7 => {
                if rest.is_empty() && self.total_h(first) == 2 && !atom.aromatic {
                    self.mark(first);
                    Ok(Sub::simple("amino"))
                } else {
                    Err(NS)
                }
            }
            6 if self.ring_set.contains(&first) => self.aryl(from, first),
            6 if self.oxo_of(first).is_some() => self.carbonyl_sub(from, first),
            6 if self.is_sp3_carbon(first) => self.alkyl(from, first),
            _ => Err(NS),
        }
    }

    /// `-O-x` prefix: acyloxy, (substituted) phenoxy or alkoxy.
    pub(super) fn oxy_sub(&self, o: AtomIdx, x: AtomIdx) -> R<Sub> {
        if self.oxo_of(x).is_some() {
            let acyl = self.acyl(o, x)?;
            return Ok(Sub {
                name: format!("{acyl}oxy"),
                simple: false,
            });
        }
        if self.ring_set.contains(&x) {
            let aryl = self.aryl(o, x)?;
            let name = aryl.name.strip_suffix("phenyl").ok_or(NS)?.to_string() + "phenoxy";
            return Ok(Sub {
                name,
                simple: aryl.simple,
            });
        }
        let alkyl = self.sub(o, x)?;
        Ok(match alkyl.name.as_str() {
            "methyl" | "ethyl" | "propyl" | "butyl" => Sub {
                name: alkyl.name.replace("yl", "oxy"),
                simple: true,
            },
            _ => Sub {
                name: format!("{}oxy", enclose(&alkyl.name)),
                simple: false,
            },
        })
    }

    /// Prefix for a carbonyl carbon: carboxy, carbamoyl, or acyl.
    pub(super) fn carbonyl_sub(&self, from: AtomIdx, c: AtomIdx) -> R<Sub> {
        let oxo = self.oxo_of(c).ok_or(NS)?;
        if let Some(oh) = self.acid_oh(c) {
            if self.mol.atom(oh).charge != 0 {
                return Err(NS);
            }
            for a in [c, oh, oxo] {
                self.mark(a);
            }
            return Ok(Sub::simple("carboxy"));
        }
        if let Some(n) = self.amide_n(c)
            && self.total_h(n) == 2
        {
            for a in [c, n, oxo] {
                self.mark(a);
            }
            return Ok(Sub::simple("carbamoyl"));
        }
        Ok(Sub::simple(&self.acyl(from, c)?))
    }

    /// Acyl group name of carbonyl carbon `c` attached to `from`: formyl,
    /// acetyl, propanoyl..., benzoyl.
    pub(super) fn acyl(&self, from: AtomIdx, c: AtomIdx) -> R<String> {
        let oxo = self.oxo_of(c).ok_or(NS)?;
        let rest: Vec<(AtomIdx, BondOrder)> = self
            .heavy(c)
            .into_iter()
            .filter(|&(nb, _)| nb != from && nb != oxo)
            .collect();
        self.mark(c);
        self.mark(oxo);
        match rest[..] {
            [] => Ok("formyl".into()),
            [(r, BondOrder::Single)] if self.ring_set.contains(&r) => {
                let aryl = self.aryl(c, r)?;
                if aryl.name != "phenyl" {
                    return Err(NS);
                }
                Ok("benzoyl".into())
            }
            [(r, BondOrder::Single)] if self.is_sp3_carbon(r) => {
                // Unbranched saturated alkyl only.
                let mut len = 1;
                let (mut prev, mut cur) = (c, r);
                loop {
                    self.mark(cur);
                    let next: Vec<AtomIdx> = self
                        .heavy(cur)
                        .into_iter()
                        .filter(|&(nb, _)| nb != prev)
                        .map(|(nb, _)| nb)
                        .collect();
                    match next[..] {
                        [] => break,
                        [nx] if self.is_sp3_carbon(nx) => {
                            len += 1;
                            prev = cur;
                            cur = nx;
                        }
                        _ => return Err(NS),
                    }
                }
                Ok(match len + 1 {
                    2 => "acetyl".into(),
                    n if n <= MAX_CARBONS => format!("{}anoyl", alkane_stem(n)),
                    _ => return Err(NS),
                })
            }
            _ => Err(NS),
        }
    }

    /// Substituted phenyl attached at ring atom `first` (locant 1).
    pub(super) fn aryl(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let pos = self.ring.iter().position(|&r| r == first).ok_or(NS)?;
        for &r in &self.ring {
            self.mark(r);
        }
        let mut per_atom: Vec<Option<Sub>> = vec![None; 6];
        for (i, &r) in self.ring.iter().enumerate() {
            let outs: Vec<(AtomIdx, BondOrder)> = self
                .heavy(r)
                .into_iter()
                .filter(|(nb, _)| !self.ring_set.contains(nb) && *nb != from)
                .collect();
            match outs[..] {
                [] => {}
                [(x, BondOrder::Single)] if i != pos => per_atom[i] = Some(self.sub(r, x)?),
                _ => return Err(NS),
            }
        }
        let mut best: Option<(ArylKey, Vec<(String, Sub)>)> = None;
        for rev in [false, true] {
            let loc = |i: usize| {
                let d = if rev {
                    (pos + 6 - i) % 6
                } else {
                    (i + 6 - pos) % 6
                };
                d + 1
            };
            let mut locs: Vec<usize> = (0..6).filter(|&i| per_atom[i].is_some()).map(loc).collect();
            locs.sort_unstable();
            let mut cited: Vec<((String, String), usize)> = (0..6)
                .filter_map(|i| per_atom[i].as_ref().map(|s| (cite_key(&s.name), loc(i))))
                .collect();
            cited.sort();
            let key = (locs, cited.into_iter().map(|(_, l)| l).collect());
            let subs: Vec<(String, Sub)> = (0..6)
                .filter_map(|i| {
                    per_atom[i]
                        .as_ref()
                        .map(|s| (loc(i).to_string(), s.clone()))
                })
                .collect();
            if best.as_ref().is_none_or(|(b, _)| key < *b) {
                best = Some((key, subs));
            }
        }
        let (_, subs) = best.ok_or(NS)?;
        if subs.is_empty() {
            return Ok(Sub::simple("phenyl"));
        }
        Ok(Sub {
            name: join_name(&format_prefixes(&subs)?, "phenyl"),
            simple: false,
        })
    }

    /// Saturated (substituted) alkyl group starting at `first`. The chain
    /// is the longest one through `first`; the free valence gets the
    /// lowest locant, then the substituents (P-29.2, P-31.1.4).
    /// Every candidate chain through `first` in its saturated carbon tree
    /// (not passing `from`), in both directions.
    pub(super) fn alkyl_candidates(&self, from: AtomIdx, first: AtomIdx) -> Vec<Vec<AtomIdx>> {
        let mut tree: HashSet<AtomIdx> = HashSet::new();
        let mut stack = vec![first];
        while let Some(c) = stack.pop() {
            if !tree.insert(c) {
                continue;
            }
            for (nb, _) in self.heavy(c) {
                if nb != from && self.is_sp3_carbon(nb) && !tree.contains(&nb) {
                    stack.push(nb);
                }
            }
        }
        // Arms: paths from a neighbour of `first` into the tree.
        fn arms(
            g: &General<'_, '_>,
            tree: &HashSet<AtomIdx>,
            start: AtomIdx,
            prev: AtomIdx,
        ) -> Vec<Vec<AtomIdx>> {
            let mut out = vec![vec![start]];
            for (nb, _) in g.heavy(start) {
                if nb != prev && tree.contains(&nb) {
                    for mut a in arms(g, tree, nb, start) {
                        a.insert(0, start);
                        out.push(a);
                    }
                }
            }
            out
        }
        let by_nb: Vec<Vec<Vec<AtomIdx>>> = self
            .heavy(first)
            .into_iter()
            .filter(|(nb, _)| *nb != from && tree.contains(nb))
            .map(|(nb, _)| arms(self, &tree, nb, first))
            .collect();
        let mut candidates: Vec<Vec<AtomIdx>> = vec![vec![first]];
        let mut push_both = |p: Vec<AtomIdx>| {
            let mut r = p.clone();
            r.reverse();
            candidates.push(p);
            candidates.push(r);
        };
        for (i, arms_i) in by_nb.iter().enumerate() {
            for a in arms_i {
                let mut p = vec![first];
                p.extend(a);
                push_both(p);
                for arms_j in by_nb.iter().skip(i + 1) {
                    for b in arms_j {
                        let mut q: Vec<AtomIdx> = a.iter().rev().copied().collect();
                        q.push(first);
                        q.extend(b);
                        push_both(q);
                    }
                }
            }
        }
        candidates
    }

    /// Saturated (substituted) alkyl group starting at `first`. The chain
    /// is the longest one through `first`; the free valence gets the
    /// lowest locant, then the substituents (P-29.2, P-31.1.4).
    pub(super) fn alkyl(&self, from: AtomIdx, first: AtomIdx) -> R<Sub> {
        let mut best: Option<(AlkylKey, Vec<AtomIdx>)> = None;
        for p in self.alkyl_candidates(from, first) {
            let attach = p.iter().position(|&c| c == first).ok_or(NS)? + 1;
            let mut s_locs: Vec<usize> = Vec::new();
            for (i, &c) in p.iter().enumerate() {
                for (nb, _) in self.heavy(c) {
                    if !p.contains(&nb) && !(c == first && nb == from) {
                        s_locs.push(i + 1);
                    }
                }
            }
            let key = (
                std::cmp::Reverse(p.len()),
                attach,
                std::cmp::Reverse(s_locs.len()),
                s_locs,
            );
            if best.as_ref().is_none_or(|(b, _)| key < *b) {
                best = Some((key, p));
            }
        }
        let (key, chain) = best.ok_or(NS)?;
        let attach = key.1;
        for &c in &chain {
            self.mark(c);
        }
        let mut subs: Vec<(String, Sub)> = Vec::new();
        for (i, &c) in chain.iter().enumerate() {
            for (nb, o) in self.heavy(c) {
                if chain.contains(&nb) || (c == first && nb == from) {
                    continue;
                }
                if o != BondOrder::Single {
                    return Err(NS);
                }
                subs.push(((i + 1).to_string(), self.sub(c, nb)?));
            }
        }
        Self::alkyl_name(chain.len(), attach, subs)
    }

    /// Spell an alkyl prefix from its chain length, attachment locant and
    /// prefixes.
    pub(super) fn alkyl_name(n: usize, attach: usize, mut subs: Vec<(String, Sub)>) -> R<Sub> {
        let stem = alkane_stem(n);
        let base = if attach == 1 {
            format!("{stem}yl")
        } else {
            format!("{stem}an-{attach}-yl")
        };
        if subs.is_empty() {
            return Ok(Sub {
                simple: attach == 1,
                name: base,
            });
        }
        // Retained preferred prefix (P-29.6.1): unsubstituted tert-butyl.
        if base == "propan-2-yl" && subs == [("2".to_string(), Sub::simple("methyl"))] {
            return Ok(Sub::simple("tert-butyl"));
        }
        if n == 1 {
            let kinds: HashSet<&str> = subs.iter().map(|(_, s)| s.name.as_str()).collect();
            if kinds.len() > 1 {
                return Err(NS);
            }
            for (loc, _) in subs.iter_mut() {
                loc.clear();
            }
        }
        Ok(Sub {
            name: join_name(&format_prefixes(&subs)?, &base),
            simple: false,
        })
    }
}
