//! Böttcher molecular complexity (Böttcher, *J. Chem. Inf. Model.* 2016,
//! 56, 462-470, doi:10.1021/acs.jcim.5b00723), eq. 3:
//!
//! `C_m = Σ_i d_i e_i s_i log2(V_i b_i) − ½ Σ_{i ∈ symmetric} d_i e_i s_i log2(V_i b_i)`
//!
//! summed over heavy (non-hydrogen) atoms, where for atom `i`:
//!
//! - `d_i`: heavy neighbours, counting symmetry-equivalent neighbours once;
//! - `e_i`: distinct elements (isotopes distinct) among `i` and its heavy
//!   neighbours;
//! - `s_i`: 2 for a potential tetrahedral stereocentre, else 1. For each
//!   double bond that can carry E/Z stereo, `s` is 2 on the end whose term is
//!   smaller (the first end on a tie);
//! - `V_i`: `8 − total valence + formal charge` (Kekulé bond orders and all
//!   hydrogens counted in the valence);
//! - `b_i`: sum of Kekulé bond orders to heavy neighbours. The two terminal
//!   oxygens of a carboxylate-like `[O;X1]=*-[O;X1]` group (carboxylate,
//!   nitro) get 1.5 per bond instead, and count as equivalent;
//!
//! and the second sum runs over atoms that have a symmetry-equivalent
//! partner. An atom whose `V_i b_i ≤ 0` contributes 0. A molecule with fewer
//! than two atoms scores 0.
//!
//! The conventions (mesomeric oxygens, E/Z rule, `V_i`) follow the ForliLab
//! `bottchscore` program, which the paper's authors cite (Demoret et al.,
//! 2020). This is an independent implementation, and it differs as follows:
//! symmetry classes come from iterative refinement over the hydrogen-suppressed
//! graph, which can be coarser than exact automorphism orbits in rare highly
//! regular graphs, and treat single, double and aromatic bonds inside a
//! conjugated ring system alike, so every Kekulé or aromatic spelling of a
//! molecule scores the same; E/Z and tetrahedral stereo are counted where the graph
//! allows them, whether or not the input specifies them; and the
//! program's azete mesomery pattern is not applied.

use std::collections::{BTreeMap, HashMap};

use chematic_core::{AtomIdx, BondIdx, BondOrder, KekuleError, Molecule};

/// One heavy atom's terms.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BottcherAtomTerms {
    /// Atom index in the input molecule.
    pub atom: usize,
    /// Non-equivalent heavy neighbours.
    pub d: u32,
    /// Distinct elements in the atom's heavy microenvironment.
    pub e: u32,
    /// Stereo term (1 or 2).
    pub s: u32,
    /// `8 − valence + charge`.
    pub v: i32,
    /// Heavy-neighbour bond-order sum.
    pub b: f64,
    /// `d·e·s·log2(V·b)` (0 when `V·b ≤ 0`).
    pub complexity: f64,
    /// Whether the atom has a symmetry-equivalent partner (half its term is subtracted).
    pub symmetric: bool,
}

/// Böttcher complexity with its per-atom terms.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct BottcherComplexity {
    /// `C_m`.
    pub total: f64,
    /// Heavy-atom terms in atom order.
    pub atoms: Vec<BottcherAtomTerms>,
}

/// Böttcher complexity `C_m` of `mol` (see the [module docs](self)).
pub fn bottcher_complexity(mol: &Molecule) -> Result<f64, KekuleError> {
    bottcher_complexity_terms(mol).map(|c| c.total)
}

/// [`bottcher_complexity`] with the per-atom terms.
pub fn bottcher_complexity_terms(mol: &Molecule) -> Result<BottcherComplexity, KekuleError> {
    // Work on the aromatic form so Kekulé input and aromatic input see the
    // same symmetry; atom order is unchanged.
    let mut aromatic = mol.clone();
    chematic_perception::aromatize(&mut aromatic);
    let mol = &aromatic;
    let n = mol.atom_count();
    if n < 2 {
        return Ok(BottcherComplexity {
            total: 0.0,
            atoms: Vec::new(),
        });
    }
    let kekule = chematic_core::kekulize(mol)?;
    let order = |b: BondIdx| -> f64 {
        let o = kekule.get(&b).copied().unwrap_or(mol.bond(b).order);
        match o {
            BondOrder::Double => 2.0,
            BondOrder::Triple => 3.0,
            BondOrder::Quadruple => 4.0,
            BondOrder::Zero => 0.0,
            _ => 1.0,
        }
    };
    let is_h = |a: AtomIdx| mol.atom(a).element.atomic_number() == 1;
    let heavy: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).filter(|&a| !is_h(a)).collect();

    let mesomeric = mesomeric_oxygens(mol, &order);
    let mut class = symmetry_classes(mol, &is_h);
    // Mesomeric oxygen pairs are equivalent.
    for &(a, b) in &mesomeric.pairs {
        let (ca, cb) = (class[a.0 as usize], class[b.0 as usize]);
        if ca != cb {
            for c in class.iter_mut() {
                if *c == cb {
                    *c = ca;
                }
            }
        }
    }
    let mut class_size: HashMap<usize, usize> = HashMap::new();
    for &a in &heavy {
        *class_size.entry(class[a.0 as usize]).or_default() += 1;
    }

    let stereocentres = crate::descriptors::potential_stereocenter_indices(mol);
    let mut terms: BTreeMap<usize, BottcherAtomTerms> = BTreeMap::new();
    for &a in &heavy {
        let atom = mol.atom(a);
        let mut groups: Vec<usize> = Vec::new();
        let mut elements = vec![element_key(mol, a)];
        let mut b = 0.0;
        let mut valence = mol.implicit_hydrogen_count(a) as f64;
        for (nb, bidx) in mol.neighbors(a) {
            let o = order(bidx);
            valence += o;
            if is_h(nb) {
                continue;
            }
            b += if mesomeric.atoms.contains(&a) { 1.5 } else { o };
            elements.push(element_key(mol, nb));
            let c = class[nb.0 as usize];
            if !groups.contains(&c) {
                groups.push(c);
            }
        }
        elements.sort_unstable();
        elements.dedup();
        let v = 8 - valence.round() as i32 + atom.charge as i32;
        let s = if stereocentres.contains(&a) { 2 } else { 1 };
        let mut t = BottcherAtomTerms {
            atom: a.0 as usize,
            d: groups.len() as u32,
            e: elements.len() as u32,
            s,
            v,
            b,
            complexity: 0.0,
            symmetric: class_size[&class[a.0 as usize]] > 1,
        };
        t.complexity = term(&t);
        terms.insert(a.0 as usize, t);
    }

    for i in 0..mol.bond_count() {
        let bidx = BondIdx(i as u32);
        let bond = mol.bond(bidx);
        if is_h(bond.atom1) || is_h(bond.atom2) || !crate::cip::is_potential_ez_bond(mol, bidx) {
            continue;
        }
        let (i1, i2) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        let pick = if terms[&i1].complexity <= terms[&i2].complexity {
            i1
        } else {
            i2
        };
        let t = terms.get_mut(&pick).expect("heavy atom");
        t.s += 1;
        t.complexity *= 2.0;
    }

    let total = terms
        .values()
        .map(|t| {
            if t.symmetric {
                0.5 * t.complexity
            } else {
                t.complexity
            }
        })
        .sum();
    Ok(BottcherComplexity {
        total,
        atoms: terms.into_values().collect(),
    })
}

fn term(t: &BottcherAtomTerms) -> f64 {
    let vb = t.v as f64 * t.b;
    if vb <= 0.0 {
        0.0
    } else {
        (t.d * t.e * t.s) as f64 * vb.log2()
    }
}

fn element_key(mol: &Molecule, a: AtomIdx) -> (u8, u16) {
    let atom = mol.atom(a);
    (atom.element.atomic_number(), atom.isotope.unwrap_or(0))
}

struct Mesomeric {
    atoms: Vec<AtomIdx>,
    pairs: Vec<(AtomIdx, AtomIdx)>,
}

/// Oxygen pairs `O=X-O` where both oxygens have one connection (hydrogens included).
fn mesomeric_oxygens(mol: &Molecule, order: &impl Fn(BondIdx) -> f64) -> Mesomeric {
    let terminal_o = |a: AtomIdx| {
        mol.atom(a).element.atomic_number() == 8
            && mol.degree(a) + mol.implicit_hydrogen_count(a) as usize == 1
    };
    let mut out = Mesomeric {
        atoms: Vec::new(),
        pairs: Vec::new(),
    };
    for (center, _) in mol.atoms() {
        let double: Vec<AtomIdx> = mol
            .neighbors(center)
            .filter(|&(nb, b)| terminal_o(nb) && order(b) == 2.0)
            .map(|(nb, _)| nb)
            .collect();
        let single: Vec<AtomIdx> = mol
            .neighbors(center)
            .filter(|&(nb, b)| terminal_o(nb) && order(b) == 1.0)
            .map(|(nb, _)| nb)
            .collect();
        for &d in &double {
            for &s in &single {
                for x in [d, s] {
                    if !out.atoms.contains(&x) {
                        out.atoms.push(x);
                    }
                }
                out.pairs.push((d, s));
            }
        }
    }
    out
}

/// Equivalence classes of heavy atoms by iterative neighbourhood refinement
/// (element, isotope, charge, attached hydrogens by isotope, then
/// neighbour classes with bond orders). Hydrogen atoms get unique classes.
fn symmetry_classes(mol: &Molecule, is_h: &impl Fn(AtomIdx) -> bool) -> Vec<usize> {
    let n = mol.atom_count();
    let mut labels: Vec<Vec<i64>> = (0..n)
        .map(|i| {
            let a = AtomIdx(i as u32);
            let atom = mol.atom(a);
            if is_h(a) {
                return vec![-1, i as i64];
            }
            let mut hs: Vec<i64> = mol
                .neighbors(a)
                .filter(|&(nb, _)| is_h(nb))
                .map(|(nb, _)| mol.atom(nb).isotope.unwrap_or(0) as i64)
                .collect();
            hs.extend(std::iter::repeat_n(
                0,
                mol.implicit_hydrogen_count(a) as usize,
            ));
            hs.sort_unstable();
            let mut l = vec![
                atom.element.atomic_number() as i64,
                atom.isotope.unwrap_or(0) as i64,
                atom.charge as i64,
                hs.len() as i64,
            ];
            l.extend(hs);
            l
        })
        .collect();
    let keys = symmetry_bond_keys(mol);
    let mut class = relabel(&labels);
    let mut count = class.iter().copied().max().map_or(0, |m| m + 1);
    loop {
        labels = (0..n)
            .map(|i| {
                let a = AtomIdx(i as u32);
                let mut nbs: Vec<(usize, u8)> = mol
                    .neighbors(a)
                    .filter(|&(nb, _)| !is_h(nb))
                    .map(|(nb, b)| (class[nb.0 as usize], keys[b.0 as usize]))
                    .collect();
                nbs.sort_unstable();
                let mut l = vec![class[i] as i64];
                for (c, o) in nbs {
                    l.push(c as i64);
                    l.push(o as i64);
                }
                l
            })
            .collect();
        let next = relabel(&labels);
        let next_count = next.iter().copied().max().map_or(0, |m| m + 1);
        class = next;
        if next_count == count {
            return class;
        }
        count = next_count;
    }
}

/// Bond labels for symmetry refinement. Single, double and aromatic ring
/// bonds between two unsaturated atoms share one label, so the choice of
/// Kekulé structure (or whether a charged ring was perceived aromatic) does
/// not break symmetry.
fn symmetry_bond_keys(mol: &Molecule) -> Vec<u8> {
    let unsaturated: Vec<bool> = (0..mol.atom_count())
        .map(|i| {
            mol.neighbors(AtomIdx(i as u32))
                .any(|(_, b)| matches!(mol.bond(b).order, BondOrder::Double | BondOrder::Aromatic))
        })
        .collect();
    (0..mol.bond_count())
        .map(|i| {
            let bidx = BondIdx(i as u32);
            let bond = mol.bond(bidx);
            let conjugated_ring = matches!(
                bond.order,
                BondOrder::Single | BondOrder::Double | BondOrder::Aromatic
            ) && unsaturated[bond.atom1.0 as usize]
                && unsaturated[bond.atom2.0 as usize]
                && in_ring(mol, bidx);
            if conjugated_ring {
                9
            } else {
                bond_key(bond.order)
            }
        })
        .collect()
}

/// Whether the endpoints of `bidx` stay connected without it.
fn in_ring(mol: &Molecule, bidx: BondIdx) -> bool {
    let bond = mol.bond(bidx);
    let mut seen = vec![false; mol.atom_count()];
    let mut stack = vec![bond.atom1];
    seen[bond.atom1.0 as usize] = true;
    while let Some(a) = stack.pop() {
        for (nb, b) in mol.neighbors(a) {
            if b == bidx || seen[nb.0 as usize] {
                continue;
            }
            if nb == bond.atom2 {
                return true;
            }
            seen[nb.0 as usize] = true;
            stack.push(nb);
        }
    }
    false
}

fn bond_key(order: BondOrder) -> u8 {
    match order {
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
        BondOrder::Aromatic => 5,
        BondOrder::Zero => 0,
        _ => 1,
    }
}

fn relabel(labels: &[Vec<i64>]) -> Vec<usize> {
    let mut sorted: Vec<&Vec<i64>> = labels.iter().collect();
    sorted.sort();
    sorted.dedup();
    labels
        .iter()
        .map(|l| sorted.binary_search(&l).expect("label present"))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn score(s: &str) -> f64 {
        bottcher_complexity(&chematic_smiles::parse(s).unwrap()).unwrap()
    }

    /// Scores listed by the bottchscore program's documentation for its E/Z
    /// handling ("New Score" column); the first equals the paper's Fig. S6.
    #[test]
    fn reference_scores() {
        for (smiles, expected) in [
            ("CC(/C=C/C1=CC=CC=C1)=O", 80.60),
            (r"Cl/C=C\C=C\Br", 68.59),
            ("CC/C(C1=CC=CC=C1)=C(C2=CC=CC=C2)/CC", 66.26),
            (r"C/C(=C(/C=C/C)\CCC)/CC", 83.51),
            ("CC/C=C(C)/[2H]", 31.51),
            ("CC/C=C1CCC[C@H](Br)C/1", 106.97),
            ("C/C=C(C)/C", 19.17),
            ("CC/C=C1CCCCC/1", 38.17),
        ] {
            let got = score(smiles);
            assert!(
                (got - expected).abs() < 0.006,
                "{smiles}: got {got:.3}, expected {expected}"
            );
        }
    }

    #[test]
    fn small_and_trivial() {
        assert_eq!(score("C"), 0.0);
        assert_eq!(score("[Na+]"), 0.0);
        // Benzene: six equivalent atoms, each 1·1·1·log2(4·3), halved.
        assert!((score("c1ccccc1") - 3.0 * 12f64.log2()).abs() < 1e-9);
    }

    #[test]
    fn carboxylate_oxygens_are_mesomeric() {
        let c = bottcher_complexity_terms(&chematic_smiles::parse("CC(=O)[O-]").unwrap()).unwrap();
        let o: Vec<&BottcherAtomTerms> = c.atoms.iter().filter(|t| t.atom >= 2).collect();
        assert!(o.iter().all(|t| t.b == 1.5 && t.symmetric));
        // Carboxyl carbon sees the two oxygens as one group.
        assert_eq!(c.atoms[1].d, 2);
    }

    #[test]
    fn stereocentre_doubles_its_term() {
        let t = bottcher_complexity_terms(&chematic_smiles::parse("CC(Br)CC").unwrap()).unwrap();
        assert_eq!(t.atoms[1].s, 2);
    }

    #[test]
    fn kekule_and_aromatic_inputs_agree() {
        let a = score("CN(C)C1=CC2=C(C=C1)N=C3C=CC(=CC3=[S+]2)N(C)C");
        let b = score("CN(c1ccc2c(c1)[s+]c1cc(N(C)C)ccc1n2)C");
        assert!((a - b).abs() < 1e-9, "{a} vs {b}");
    }

    #[test]
    fn atom_order_invariant() {
        let a = score("OC(=O)c1ccccc1N[C@@H](C)C(=O)[O-]");
        let b = score("[O-]C(=O)[C@H](C)Nc1ccccc1C(=O)O");
        assert!((a - b).abs() < 1e-9);
    }

    #[test]
    fn triple_bonds_count_three_in_valence_and_bond_sum() {
        // Hand-computed from eq. 3: CH3 (d1 e1 V4 b1) = 2; C# (d2 e2 V4 b4)
        // = 16; N (d1 e2 V5 b3) = 2*log2(15).
        let expected = 2.0 + 16.0 + 2.0 * 15f64.log2();
        assert!((score("CC#N") - expected).abs() < 1e-9, "{}", score("CC#N"));
        // Symmetric dinitrile: every atom has an equivalent partner, so the
        // second sum removes half of (2 * N + 2 * C).
        let half = 2.0 * 15f64.log2() + 16.0;
        assert!((score("N#CC#N") - half).abs() < 1e-9, "{}", score("N#CC#N"));
        // Quadruple: Mo (d2 e2 V3 b5) = 4*log2(15), CH3 (d1 e2 V4 b1) = 4;
        // the symmetric halves are counted once.
        let quad = 4.0 + 4.0 * 15f64.log2();
        assert!(
            (score("C[Mo]$[Mo]C") - quad).abs() < 1e-9,
            "{}",
            score("C[Mo]$[Mo]C")
        );
    }
}
