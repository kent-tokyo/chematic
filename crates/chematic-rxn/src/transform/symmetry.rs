//! Symmetry-equivalent reaction matches (`run_reactants_unique_*`).
//!
//! Two matches build the same product graphs when `b = σ ∘ a ∘ τ`, where
//! `σ` is an automorphism of each reactant molecule
//! ([`chematic_smiles::canonical_search::MoleculeSymmetry`]) and `τ` a symmetry of the
//! reaction template itself: a permutation of reactant-template atoms that
//! keeps every atom and bond query, and whose induced relabelling of atom
//! maps extends to an automorphism of every product template. Only
//! symmetries that are verified are used, so a missed one merely leaves a
//! duplicate product set; nothing distinct is ever dropped.

use super::*;
use chematic_smiles::canonical_search::MoleculeSymmetry;

/// Upper bound on template symmetries collected (the identity included).
const MAX_TEMPLATE_SYMMETRIES: usize = 16;

/// One template symmetry: per reactant slot, `perm[slot][t]` is the image
/// of template atom `t`.
pub(super) type TemplateSymmetry = Vec<Vec<usize>>;

/// Template symmetries of `prepared`, identity first.
pub(super) fn template_symmetries(prepared: &PreparedReaction) -> Vec<TemplateSymmetry> {
    let identity: TemplateSymmetry = prepared
        .queries
        .iter()
        .map(|q| (0..q.atoms.len()).collect())
        .collect();
    if prepared.has_stereo
        || prepared.has_ez_stereo
        || prepared.queries.iter().any(query_has_directed_bond)
        || prepared
            .rxn
            .products
            .iter()
            .any(product_has_stereo_or_directed_bond)
    {
        return vec![identity];
    }
    // Per slot, the query-graph automorphisms (identity first).
    let per_slot: Vec<Vec<Vec<usize>>> = prepared.queries.iter().map(query_automorphisms).collect();
    let mut out = Vec::new();
    let mut pick = vec![0usize; per_slot.len()];
    'combos: loop {
        let perm: TemplateSymmetry = pick
            .iter()
            .zip(&per_slot)
            .map(|(&i, autos)| autos[i].clone())
            .collect();
        if out.is_empty() || products_are_invariant(prepared, &perm) {
            out.push(perm);
            if out.len() >= MAX_TEMPLATE_SYMMETRIES {
                break;
            }
        }
        for slot in (0..pick.len()).rev() {
            pick[slot] += 1;
            if pick[slot] < per_slot[slot].len() {
                continue 'combos;
            }
            pick[slot] = 0;
        }
        break;
    }
    out
}

fn bond_query_is_directed(q: &BondQuery) -> bool {
    match q {
        BondQuery::Primitive(p) => matches!(
            p,
            BondPrimitive::DativeForward
                | BondPrimitive::DativeBackward
                | BondPrimitive::Up
                | BondPrimitive::Down
        ),
        BondQuery::And(a, b) | BondQuery::Or(a, b) => {
            bond_query_is_directed(a) || bond_query_is_directed(b)
        }
        BondQuery::Not(a) => bond_query_is_directed(a),
        BondQuery::Any => false,
    }
}

fn query_has_directed_bond(q: &QueryMolecule) -> bool {
    q.bonds.iter().any(|b| bond_query_is_directed(&b.query))
}

/// Product stereo is spelled relative to neighbour order, which a map
/// relabelling permutes, so stereo product templates keep only `τ = id`.
fn product_has_stereo_or_directed_bond(p: &Molecule) -> bool {
    p.atoms().any(|(_, a)| a.chirality != Chirality::None)
        || p.bonds()
            .any(|(_, b)| matches!(b.order, BondOrder::Dative | BondOrder::Up | BondOrder::Down))
}

fn query_bond(q: &QueryMolecule, a: usize, b: usize) -> Option<&BondQuery> {
    q.adj[a]
        .iter()
        .find(|&&(_, nb)| nb == b)
        .map(|&(bi, _)| &q.bonds[bi].query)
}

/// Automorphisms of one query graph (equal atom queries, mapped onto
/// mapped atoms, equal bond queries), identity first, at most
/// [`MAX_TEMPLATE_SYMMETRIES`].
fn query_automorphisms(q: &QueryMolecule) -> Vec<Vec<usize>> {
    let n = q.atoms.len();
    let mut out = vec![(0..n).collect::<Vec<_>>()];
    let mut image = vec![usize::MAX; n];
    let mut used = vec![false; n];
    let compatible = |u: usize, v: usize, image: &[usize]| {
        let (a, b) = (&q.atoms[u], &q.atoms[v]);
        if a.query != b.query
            || a.atom_map.is_some() != b.atom_map.is_some()
            || q.adj[u].len() != q.adj[v].len()
        {
            return false;
        }
        q.adj[u].iter().all(|&(bi, nb)| {
            let w = image[nb];
            w == usize::MAX || query_bond(q, v, w) == Some(&q.bonds[bi].query)
        })
    };
    let mut steps = 0usize;
    fn rec(
        u: usize,
        n: usize,
        image: &mut [usize],
        used: &mut [bool],
        out: &mut Vec<Vec<usize>>,
        steps: &mut usize,
        compatible: &dyn Fn(usize, usize, &[usize]) -> bool,
    ) {
        *steps += 1;
        if out.len() >= MAX_TEMPLATE_SYMMETRIES || *steps > 10_000 {
            return;
        }
        if u == n {
            if image.iter().enumerate().any(|(i, &v)| i != v) {
                out.push(image.to_vec());
            }
            return;
        }
        for v in 0..n {
            if !used[v] && compatible(u, v, image) {
                image[u] = v;
                used[v] = true;
                rec(u + 1, n, image, used, out, steps, compatible);
                image[u] = usize::MAX;
                used[v] = false;
            }
        }
    }
    rec(
        0,
        n,
        &mut image,
        &mut used,
        &mut out,
        &mut steps,
        &compatible,
    );
    out
}

/// Whether relabelling atom maps by `perm` maps every product template onto
/// itself (atoms, specs and bonds kept).
fn products_are_invariant(prepared: &PreparedReaction, perm: &TemplateSymmetry) -> bool {
    let mut map_image: FxHashMap<u16, u16> = FxHashMap::default();
    for (slot, p) in perm.iter().enumerate() {
        let maps = &prepared.template_atom_maps[slot];
        for (t, &img) in p.iter().enumerate() {
            if let (Some(a), Some(b)) = (maps[t], maps[img]) {
                map_image.insert(a, b);
            }
        }
    }
    prepared
        .rxn
        .products
        .iter()
        .zip(&prepared.product_specs)
        .all(|(prod, specs)| product_automorphism_exists(prod, specs, &map_image))
}

fn same_product_atom(p: &Molecule, specs: &[ProductAtomSpec], u: usize, v: usize) -> bool {
    let (a, b) = (p.atom(AtomIdx(u as u32)), p.atom(AtomIdx(v as u32)));
    a.element == b.element
        && a.isotope == b.isotope
        && a.charge == b.charge
        && a.hydrogen_count == b.hydrogen_count
        && a.aromatic == b.aromatic
        && a.wildcard == b.wildcard
        && specs.get(u) == specs.get(v)
        && p.neighbors(AtomIdx(u as u32)).count() == p.neighbors(AtomIdx(v as u32)).count()
}

fn product_bond(p: &Molecule, a: usize, b: usize) -> Option<BondOrder> {
    p.neighbors(AtomIdx(a as u32))
        .find(|&(nb, _)| nb.0 as usize == b)
        .map(|(_, bi)| p.bond(bi).order)
}

/// A bijection of `p`'s atoms that sends the atom mapped `k` to the atom
/// mapped `map_image[k]` (unmapped maps fixed) and keeps atoms and bonds.
fn product_automorphism_exists(
    p: &Molecule,
    specs: &[ProductAtomSpec],
    map_image: &FxHashMap<u16, u16>,
) -> bool {
    let n = p.atom_count();
    let by_map: FxHashMap<u16, usize> = (0..n)
        .filter_map(|i| p.atom(AtomIdx(i as u32)).atom_map.map(|m| (m, i)))
        .collect();
    let mut image = vec![usize::MAX; n];
    let mut used = vec![false; n];
    for (i, slot) in image.iter_mut().enumerate() {
        if let Some(m) = p.atom(AtomIdx(i as u32)).atom_map {
            let target = map_image.get(&m).copied().unwrap_or(m);
            let Some(&j) = by_map.get(&target) else {
                return false;
            };
            if used[j] || !same_product_atom(p, specs, i, j) {
                return false;
            }
            *slot = j;
            used[j] = true;
        }
    }
    let mut steps = 0usize;
    fn rec(
        p: &Molecule,
        specs: &[ProductAtomSpec],
        u: usize,
        image: &mut [usize],
        used: &mut [bool],
        steps: &mut usize,
    ) -> bool {
        *steps += 1;
        if *steps > 10_000 {
            return false;
        }
        let n = image.len();
        let Some(u) = (u..n).find(|&i| image[i] == usize::MAX) else {
            return (0..n).all(|a| {
                p.neighbors(AtomIdx(a as u32)).all(|(nb, bi)| {
                    product_bond(p, image[a], image[nb.0 as usize]) == Some(p.bond(bi).order)
                })
            });
        };
        for v in 0..n {
            if !used[v]
                && p.atom(AtomIdx(v as u32)).atom_map.is_none()
                && same_product_atom(p, specs, u, v)
            {
                image[u] = v;
                used[v] = true;
                if rec(p, specs, u + 1, image, used, steps) {
                    return true;
                }
                image[u] = usize::MAX;
                used[v] = false;
            }
        }
        false
    }
    rec(p, specs, 0, &mut image, &mut used, &mut steps)
}

/// Whether `b = σ ∘ a ∘ τ` for one of `taus` and one reactant automorphism
/// per slot.
pub(super) fn matches_are_symmetric(
    symmetry: &[Option<MoleculeSymmetry<'_>>],
    taus: &[TemplateSymmetry],
    a: &ReactionMatch,
    b: &ReactionMatch,
) -> bool {
    taus.iter().any(|tau| {
        a.per_reactant
            .iter()
            .zip(&b.per_reactant)
            .enumerate()
            .all(|(slot, (ma, mb))| {
                // Both matches come from one template: same slots, same
                // template atoms, and every slot's symmetry is built.
                let (Some(sym), perm) = (symmetry[slot].as_ref(), &tau[slot]) else {
                    return false;
                };
                let mut pairs = Vec::with_capacity(ma.len());
                for (&t, &y) in mb {
                    // (a ∘ τ)(t) must map to b(t).
                    let x = ma[&perm[t]];
                    if sym.class_of(x) != sym.class_of(y) {
                        return false;
                    }
                    pairs.push((x, y));
                }
                sym.maps_atoms(&pairs)
            })
    })
}

#[cfg(test)]
mod tests {
    use super::super::{ReactionTransformLimits, run_reactants_with_diagnostics};
    use crate::run_reactants_unique_with_diagnostics;
    use chematic_core::Molecule;
    use chematic_smiles::{canonical_smiles, parse};
    use std::collections::BTreeSet;

    fn product_keys(sets: &[Vec<Molecule>]) -> Vec<String> {
        sets.iter()
            .map(|set| {
                let mut v: Vec<String> = set.iter().map(canonical_smiles).collect();
                v.sort();
                v.join(".")
            })
            .collect()
    }

    /// Returns (full product-set count, unique product-set count).
    fn compare(smirks: &str, reactants: &[&str]) -> (usize, usize) {
        let mols: Vec<Molecule> = reactants.iter().map(|s| parse(s).unwrap()).collect();
        let refs: Vec<&Molecule> = mols.iter().collect();
        let limits = ReactionTransformLimits::default();
        let full = run_reactants_with_diagnostics(smirks, &refs, &limits).unwrap();
        let uniq = run_reactants_unique_with_diagnostics(smirks, &refs, &limits).unwrap();
        let full_keys = product_keys(&full.products);
        let uniq_keys = product_keys(&uniq.products);
        let full_set: BTreeSet<_> = full_keys.iter().cloned().collect();
        let uniq_set: BTreeSet<_> = uniq_keys.iter().cloned().collect();
        assert_eq!(full_set, uniq_set, "{smirks} {reactants:?}");
        assert_eq!(
            uniq.diagnostics.accepted_matches,
            full.diagnostics.accepted_matches
        );
        assert_eq!(uniq.diagnostics.applied_products, uniq.products.len());
        // First occurrences keep their order.
        let mut seen = BTreeSet::new();
        let first: Vec<_> = full_keys
            .iter()
            .filter(|k| seen.insert((*k).clone()))
            .cloned()
            .collect();
        let mut seen = BTreeSet::new();
        let uniq_first: Vec<_> = uniq_keys
            .iter()
            .filter(|k| seen.insert((*k).clone()))
            .cloned()
            .collect();
        assert_eq!(first, uniq_first);
        (full.products.len(), uniq.products.len())
    }

    const CHLORINATE: &str = "[c:2]:[cH:1]:[c:3]>>Cl-[c:1](:[c:2]):[c:3]";

    #[test]
    fn issue_1856_examples_build_one_set_per_distinct_product() {
        let amide =
            "[C:4]-[N:5](-[C:1](=[O:2])-[c:3])-[C:6]>>O-[C:1](=[O:2])-[c:3].[C:4]-[NH:5]-[C:6]";
        assert_eq!(compare(amide, &["Nc1ccccc1C(=O)N1CCCC1"]), (2, 1));
        assert_eq!(compare(CHLORINATE, &["C[C@H](N)C(=O)OCc1ccccc1"]), (10, 3));
        assert_eq!(
            compare(CHLORINATE, &["CC(C)[C@@H](O)C(=O)Nc1ccc(Cl)cc1"]),
            (8, 2)
        );
    }

    #[test]
    fn asymmetric_and_stereo_cases_keep_every_distinct_product() {
        // No symmetry at all: nothing is skipped.
        let (full, uniq) = compare(CHLORINATE, &["Cc1ccc(F)c(Br)c1"]);
        assert_eq!(full, uniq * 2);
        // A product stereo template: swapping :1/:3 inverts the new centre,
        // so the template symmetry must not be used.
        let stereo = "[C:1]-[C;H1:2](-[C:3])-[OH:4]>>[C:1]-[C@H:2](-[C:3])-[OH:4]";
        let (_, uniq) = compare(stereo, &["CCC(O)CC(C)C"]);
        assert_eq!(uniq, 2);
        // Stereo in the reactant pins the centre and its neighbours.
        compare(CHLORINATE, &["C[C@H](c1ccccc1)c1ccccc1"]);
        compare(CHLORINATE, &["F/C=C/c1ccccc1"]);
        // Dative bonds in a template keep only the identity symmetry.
        compare("[N:1]->[Cu:2]>>[N:1].[Cu:2]", &["N->[Cu]<-N"]);
    }

    #[test]
    fn two_reactant_and_variant_templates() {
        let esterify = "[C:1](=[O:2])-[OH:3].[OH:4]-[C:5]>>[C:1](=[O:2])-[O:4]-[C:5]";
        let (full, uniq) = compare(esterify, &["OC(=O)CC(=O)O", "OCCO"]);
        assert!(uniq < full);
        // Atomic-number primitives give normalized variants.
        compare("[#6:1]-[Cl:2]>>[#6:1]-[F:2]", &["ClCC(Cl)c1ccc(Cl)cc1"]);
        // Unmapped product atoms (the added acetyl) and a deleted reactant atom.
        compare("[N;H2:1]-[c:2]>>[N:1](-C(=O)C)-[c:2]", &["Nc1ccc(N)cc1"]);
        compare("[c:1]-[O:2]-[CH3:3]>>[c:1]-[OH:2]", &["COc1cc(OC)cc(OC)c1"]);
        // A swap of a kept map with a dropped one is not a symmetry.
        compare("[C:1](-[Br:2])-[Br:3]>>[C:1]-[Br:2]", &["BrC(Br)CC(Br)Br"]);
        // Many template symmetries (capped) on a symmetric reactant.
        compare(
            "[C:1](-[F:2])(-[F:3])(-[F:4])-[C:5]>>[C:1](-[F:2])(-[F:3])(-[Cl:4])-[C:5]",
            &["FC(F)(F)C(F)(F)C(F)(F)F"],
        );
        // No match and a single match.
        assert_eq!(compare(CHLORINATE, &["CCO"]), (0, 0));
        assert_eq!(compare("[CH2:1]-[OH:2]>>[CH:1]=[O:2]", &["CCO"]), (1, 1));
    }

    #[test]
    fn prepared_reaction_method_matches_free_function() {
        let prepared = super::super::PreparedReaction::new(CHLORINATE).unwrap();
        let mol = parse("c1ccccc1").unwrap();
        let report = prepared
            .run_reactants_unique_with_diagnostics(&[&mol], &ReactionTransformLimits::default())
            .unwrap();
        assert_eq!(report.products.len(), 1);
        assert_eq!(report.diagnostics.accepted_matches, 12);
    }
    #[test]
    fn directed_bond_detection_walks_compound_queries() {
        use super::bond_query_is_directed;
        use chematic_smarts::{BondPrimitive, BondQuery};
        let up = || Box::new(BondQuery::Primitive(BondPrimitive::Up));
        let single = || Box::new(BondQuery::Primitive(BondPrimitive::Single));
        assert!(bond_query_is_directed(&BondQuery::Or(single(), up())));
        assert!(bond_query_is_directed(&BondQuery::And(up(), single())));
        assert!(bond_query_is_directed(&BondQuery::Not(up())));
        assert!(!bond_query_is_directed(&BondQuery::Not(single())));
        assert!(!bond_query_is_directed(&BondQuery::Any));
        // Compound and implicit bond queries in a template.
        compare("[C:1]-,=[C:2]-[Cl:3]>>[C:1]-,=[C:2]-[F:3]", &["ClCC(Cl)Cl"]);
    }

    #[test]
    fn unmapped_product_atoms_need_backtracking() {
        // Swapping :1/:3 is a query symmetry, but the unmapped methyl and
        // ethyl make the product asymmetric: the automorphism search tries
        // and undoes same-kind candidates before rejecting the swap.
        let (full, uniq) = compare("[C:1]-[N:2]-[C:3]>>C[C:1]-[N:2]-[C:3]CC", &["CNC"]);
        assert_eq!((full, uniq), (2, 1));
    }
}
