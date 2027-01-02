//! Fixed substructure-key fingerprints: the 881 PubChem (CACTVS) keys and the
//! 4860 Klekota-Roth keys.
//!
//! Both are matched on the molecule as RDKit sanitizes it (implicit
//! hydrogens, RDKit aromaticity), so Kekule and aromatic spellings agree.
//!
//! Sources: the PubChem Substructure Fingerprint specification, and J.
//! Klekota and F. P. Roth, *Bioinformatics* 24, 2518 (2008). The SMARTS
//! tables are the ones published in scikit-fingerprints (MIT), which follow
//! the CDK fingerprinters; see `THIRD_PARTY_NOTICES.md`.

use std::sync::LazyLock;

use chematic_core::{BondOrder, Molecule};
use chematic_smarts::{MatchConfig, SmartsSet};

use crate::bitvec::BitVecN;

/// Number of PubChem substructure keys.
pub const PUBCHEM_BITS: usize = 881;
/// Number of Klekota-Roth keys.
pub const KLEKOTA_ROTH_BITS: usize = 4860;

const ELEMENT_BITS: usize = 115;
const RING_BITS: usize = 148;

/// PubChem section 1: `(atomic number, minimum count)` of bits 0..115.
#[rustfmt::skip]
const ELEMENT_KEYS: [(u8, u16); ELEMENT_BITS] = [
    (1, 4), (1, 8), (1, 16), (1, 32), (3, 1), (3, 2), (5, 1), (5, 2), (5, 4),
    (6, 2), (6, 4), (6, 8), (6, 16), (6, 32), (7, 1), (7, 2), (7, 4), (7, 8),
    (8, 1), (8, 2), (8, 4), (8, 8), (8, 16), (9, 1), (9, 2), (9, 4), (11, 1),
    (11, 2), (14, 1), (14, 2), (15, 1), (15, 2), (15, 4), (16, 1), (16, 2),
    (16, 4), (16, 8), (17, 1), (17, 2), (17, 4), (17, 8), (19, 1), (19, 2),
    (35, 1), (35, 2), (35, 4), (53, 1), (53, 2), (53, 4), (4, 1), (12, 1),
    (13, 1), (20, 1), (21, 1), (22, 1), (23, 1), (24, 1), (25, 1), (26, 1),
    (27, 1), (28, 1), (29, 1), (30, 1), (31, 1), (32, 1), (33, 1), (34, 1),
    (36, 1), (37, 1), (38, 1), (39, 1), (40, 1), (41, 1), (42, 1), (44, 1),
    (45, 1), (46, 1), (47, 1), (48, 1), (49, 1), (50, 1), (51, 1), (52, 1),
    (54, 1), (55, 1), (56, 1), (71, 1), (72, 1), (73, 1), (74, 1), (75, 1),
    (76, 1), (77, 1), (78, 1), (79, 1), (80, 1), (81, 1), (82, 1), (83, 1),
    (57, 1), (58, 1), (59, 1), (60, 1), (61, 1), (62, 1), (63, 1), (64, 1),
    (65, 1), (66, 1), (67, 1), (68, 1), (69, 1), (70, 1), (43, 1), (92, 1),
];

/// PubChem section 2: `(ring size, ring-count thresholds)` of bits 115..255.
const RING_GROUPS: [(usize, u16); 8] = [
    (3, 2),
    (4, 2),
    (5, 5),
    (6, 5),
    (7, 2),
    (8, 2),
    (9, 1),
    (10, 1),
];

fn compile(table: &str) -> SmartsSet {
    SmartsSet::from_smarts(table.lines())
        .unwrap_or_else(|e| panic!("built-in substructure key: {e}"))
        .with_config(MatchConfig::ignoring_stereo())
}

static PUBCHEM_SMARTS: LazyLock<SmartsSet> =
    LazyLock::new(|| compile(include_str!("substructure_keys/pubchem.smarts")));
static KLEKOTA_ROTH_SMARTS: LazyLock<SmartsSet> =
    LazyLock::new(|| compile(include_str!("substructure_keys/klekota_roth.smarts")));

/// The molecule the keys are matched on.
fn with_key_view<T>(mol: &Molecule, f: impl FnOnce(&Molecule) -> T) -> T {
    if let Some(h) = chematic_smiles::rdkit_hydrogen_suppressed(mol) {
        return with_key_view(&h, f);
    }
    chematic_perception::with_rdkit_parity_view(mol, |view| f(view.unwrap_or(mol)))
}

/// The 4860 Klekota-Roth keys of `mol`; bit `i` is the `i`-th pattern.
pub fn klekota_roth(mol: &Molecule) -> BitVecN {
    let mut fp = BitVecN::new(KLEKOTA_ROTH_BITS);
    with_key_view(mol, |view| {
        KLEKOTA_ROTH_SMARTS.for_each_match(view, |i| fp.set(i));
    });
    fp
}

/// The 881 PubChem substructure keys of `mol`, in the specification's order.
pub fn pubchem_fp(mol: &Molecule) -> BitVecN {
    let mut fp = BitVecN::new(PUBCHEM_BITS);
    with_key_view(mol, |view| {
        set_element_bits(view, &mut fp);
        set_ring_bits(view, &mut fp);
        PUBCHEM_SMARTS.for_each_match(view, |i| fp.set(ELEMENT_BITS + RING_BITS + i));
    });
    fp
}

fn set_element_bits(mol: &Molecule, fp: &mut BitVecN) {
    let mut count = [0u16; 128];
    for (idx, atom) in mol.atoms() {
        if !atom.wildcard {
            let z = &mut count[usize::from(atom.element.atomic_number()).min(127)];
            *z = z.saturating_add(1);
        }
        let h = u16::from(chematic_core::implicit_hcount(mol, idx));
        count[1] = count[1].saturating_add(h);
    }
    for (bit, &(z, min)) in ELEMENT_KEYS.iter().enumerate() {
        if count[usize::from(z)] >= min {
            fp.set(bit);
        }
    }
}

/// Per ring size 0..=10, the seven counts of section 2: all rings; saturated
/// or aromatic rings that are carbon-only / contain nitrogen / contain a
/// heteroatom; then the same three for unsaturated non-aromatic rings.
fn set_ring_bits(mol: &Molecule, fp: &mut BitVecN) {
    let mut counts = [[0u16; 7]; 11];
    let (mut aromatic_rings, mut hetero_aromatic_rings) = (0u16, 0u16);
    for ring in chematic_perception::find_symmetrized_sssr(mol).rings() {
        let size = ring.len();
        if !(3..=10).contains(&size) {
            continue;
        }
        let (mut aromatic, mut saturated) = (true, true);
        for i in 0..size {
            let order = mol
                .bond_between(ring[i], ring[(i + 1) % size])
                .map(|(_, bond)| bond.order);
            aromatic &= order == Some(BondOrder::Aromatic);
            saturated &= !matches!(
                order,
                Some(BondOrder::Double | BondOrder::Triple | BondOrder::Quadruple)
            );
        }
        let (mut carbon_only, mut nitrogen, mut hetero) = (true, false, false);
        for &idx in ring {
            let z = mol.atom(idx).element.atomic_number();
            carbon_only &= z == 6;
            nitrogen |= z == 7;
            hetero |= z != 6 && z != 1;
        }
        let row = &mut counts[size];
        row[0] += 1;
        let group = if aromatic || saturated { 1 } else { 4 };
        row[group] += u16::from(carbon_only);
        row[group + 1] += u16::from(nitrogen);
        row[group + 2] += u16::from(hetero);
        aromatic_rings += u16::from(aromatic);
        hetero_aromatic_rings += u16::from(aromatic && hetero);
    }
    let mut bit = ELEMENT_BITS;
    for (size, thresholds) in RING_GROUPS {
        for threshold in 1..=thresholds {
            for &n in &counts[size] {
                if n >= threshold {
                    fp.set(bit);
                }
                bit += 1;
            }
        }
    }
    for threshold in 1..=4 {
        for n in [aromatic_rings, hetero_aromatic_rings] {
            if n >= threshold {
                fp.set(bit);
            }
            bit += 1;
        }
    }
    debug_assert_eq!(bit, ELEMENT_BITS + RING_BITS);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn on(fp: &BitVecN, bits: usize) -> Vec<usize> {
        (0..bits).filter(|&i| fp.get(i)).collect()
    }

    fn mol(smiles: &str) -> Molecule {
        chematic_smiles::parse(smiles).unwrap()
    }

    /// Bits of the CDK-derived key definitions, as scikit-fingerprints 2.1.0
    /// computes them.
    #[test]
    fn klekota_roth_reference() {
        let fp = klekota_roth(&mol("CCO"));
        assert_eq!(
            on(&fp, KLEKOTA_ROTH_BITS),
            [296, 465, 493, 668, 1147, 2948, 2974, 3223, 3787, 3955, 4330]
        );
        assert!(on(&klekota_roth(&mol("c1ccncc1")), KLEKOTA_ROTH_BITS).is_empty());
    }

    #[test]
    fn pubchem_sections() {
        let ethanol = pubchem_fp(&mol("CCO"));
        // H>=4, C>=2, O>=1; no ring bits.
        assert_eq!(on(&ethanol, ELEMENT_BITS), [0, 9, 18]);
        assert!((ELEMENT_BITS..ELEMENT_BITS + RING_BITS).all(|i| !ethanol.get(i)));
        // Pyridine: one aromatic, nitrogen-containing six-ring.
        let pyridine = pubchem_fp(&mol("c1ccncc1"));
        let rings: Vec<usize> = on(&pyridine, PUBCHEM_BITS)
            .into_iter()
            .filter(|i| (ELEMENT_BITS..ELEMENT_BITS + RING_BITS).contains(i))
            .collect();
        assert_eq!(rings, [178, 180, 181, 255, 256]);
    }

    #[test]
    fn kekule_and_aromatic_spellings_agree() {
        let (a, b) = (mol("c1ccccc1O"), mol("C1=CC=CC=C1O"));
        assert_eq!(pubchem_fp(&a), pubchem_fp(&b));
        assert_eq!(klekota_roth(&a), klekota_roth(&b));
    }
}
