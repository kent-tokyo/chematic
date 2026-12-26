//! Placing the `/p` layer: which site of a restored skeleton loses or gains
//! a proton.

use crate::restore::{MobileGroup, Skeleton};

/// How readily a mobile-hydrogen group gives up a proton: a sulfonic or
/// sulfuric acid, then a phosphorus acid, then a carboxylic acid, then any
/// other group (an amide or a thymine NH).
fn group_acidity(sk: &Skeleton, group: &MobileGroup) -> u8 {
    let oxygen = |a: &&usize| sk.atomic_numbers[**a] == 8;
    let neighbours = |a: usize| {
        sk.bonds
            .iter()
            .filter_map(move |&(x, y)| match (x == a, y == a) {
                (true, _) => Some(y),
                (_, true) => Some(x),
                _ => None,
            })
    };
    let centres: Vec<usize> = group
        .atoms
        .iter()
        .filter(oxygen)
        .flat_map(|&a| neighbours(a))
        .collect();
    if centres.iter().any(|&c| sk.atomic_numbers[c] == 16) {
        3
    } else if centres.iter().any(|&c| sk.atomic_numbers[c] == 15) {
        2
    } else {
        let carboxyl = |&c: &usize| {
            sk.atomic_numbers[c] == 6 && centres.iter().filter(|&&d| d == c).count() > 1
        };
        u8::from(centres.iter().any(carboxyl))
    }
}

pub(crate) fn remove_proton(skeletons: &mut [Skeleton], acidity: &[u8]) -> bool {
    // The most acidic group first; among equals, one not yet deprotonated.
    let best = skeletons
        .iter()
        .enumerate()
        .flat_map(|(k, sk)| {
            sk.mobile
                .iter()
                .enumerate()
                .filter(|(_, g)| g.hydrogens > 0)
                .map(move |(i, g)| ((group_acidity(sk, g), u32::MAX - g.negative), k, i))
        })
        .rev()
        .max_by_key(|&(key, _, _)| key);
    if let Some((_, k, i)) = best {
        let sk = &mut skeletons[k];
        sk.mobile[i].hydrogens -= 1;
        sk.mobile[i].negative += 1;
        sk.charge -= 1;
        return true;
    }
    // An atom already deprotonated here gives a second proton only when no
    // other site is left (two waters become two hydroxides, not H2O + O2-).
    for fresh_only in [true, false] {
        if remove_proton_from_site(skeletons, acidity, fresh_only) {
            return true;
        }
    }
    false
}

fn remove_proton_from_site(skeletons: &mut [Skeleton], acidity: &[u8], fresh_only: bool) -> bool {
    for &z in acidity {
        for sk in skeletons.iter_mut() {
            let site = (0..sk.atomic_numbers.len()).find(|&a| {
                sk.atomic_numbers[a] == z
                    && sk.hydrogens[a] > 0
                    && !(fresh_only && sk.mobile.iter().any(|g| g.negative > 0 && g.atoms == [a]))
            });
            if let Some(a) = site {
                // The deprotonated atom keeps the negative charge.
                sk.hydrogens[a] -= 1;
                sk.charge -= 1;
                sk.mobile.push(MobileGroup {
                    hydrogens: 0,
                    negative: 1,
                    atoms: vec![a],
                });
                return true;
            }
        }
    }
    false
}

pub(crate) fn add_proton(skeletons: &mut [Skeleton]) -> bool {
    for sk in skeletons.iter_mut() {
        if let Some(g) = sk.mobile.iter_mut().find(|g| g.negative > 0) {
            g.negative -= 1;
            g.hydrogens += 1;
            sk.charge += 1;
            return true;
        }
    }
    // A proton added to a molecule with an amine/imine mobile-H group and a
    // ring site for the charge joins that group (acriflavine: four H over
    // the two amino N, the charge on the ring N), not a new group over every
    // heteroatom. Of several such components, the least charged one takes
    // it (two phenazinium dyes under `/p+2` get one proton each).
    // A proton for a component the `/q` layer makes an anion: the ammonium
    // end of a zwitterion, whose other end keeps the negative charge.
    for sk in skeletons.iter_mut().filter(|sk| sk.charge < 0) {
        let mut degree = sk.hydrogens.clone();
        for &(a, b) in &sk.bonds {
            degree[a] += 1;
            degree[b] += 1;
        }
        let site = (0..sk.atomic_numbers.len()).find(|&a| {
            sk.atomic_numbers[a] == 7
                && degree[a] == 3
                && !sk.mobile.iter().any(|g| g.atoms.contains(&a))
        });
        if let Some(a) = site {
            sk.hydrogens[a] += 1;
            sk.fixed_onium.push(a);
            sk.charge += 1;
            return true;
        }
    }
    if skeletons.iter_mut().any(protonate_alkylamine) {
        return true;
    }
    let joinable = |sk: &Skeleton| {
        crate::restore::has_ring_onium_site(sk).then(|| {
            sk.mobile
                .iter()
                .position(|g| g.hydrogens > 0 && g.atoms.iter().any(|&a| sk.atomic_numbers[a] == 7))
        })?
    };
    if let Some((sk, g)) = skeletons
        .iter_mut()
        .filter_map(|sk| joinable(sk).map(|g| (sk, g)))
        .min_by_key(|(sk, _)| sk.charge)
    {
        sk.mobile[g].hydrogens += 1;
        sk.charge += 1;
        return true;
    }
    if skeletons.iter_mut().any(protonate_imine_beside_onium) {
        return true;
    }
    for sk in skeletons.iter_mut() {
        let sites: Vec<usize> = (0..sk.atomic_numbers.len())
            .filter(|&a| matches!(sk.atomic_numbers[a], 7 | 8 | 15 | 16 | 34))
            .collect();
        if !sites.is_empty() {
            sk.mobile.push(MobileGroup {
                hydrogens: 1,
                negative: 0,
                atoms: sites,
            });
            sk.charge += 1;
            return true;
        }
    }
    false
}

/// Heavy-atom neighbour count plus fixed hydrogens.
fn skeleton_valence(sk: &Skeleton, a: usize) -> u32 {
    let bonds = sk.bonds.iter().filter(|&&(x, y)| x == a || y == a).count();
    sk.hydrogens[a] + bonds as u32
}

/// Add the proton to an alkylamine: a nitrogen outside every mobile group
/// with three neighbours and hydrogens, all carbons saturated.
fn protonate_alkylamine(sk: &mut Skeleton) -> bool {
    let site = (0..sk.atomic_numbers.len()).find(|&a| {
        let mut neighbours = sk
            .bonds
            .iter()
            .filter_map(|&(x, y)| match (x == a, y == a) {
                (true, _) => Some(y),
                (_, true) => Some(x),
                _ => None,
            });
        sk.atomic_numbers[a] == 7
            && skeleton_valence(sk, a) == 3
            && !sk.mobile.iter().any(|g| g.atoms.contains(&a))
            && neighbours.all(|b| sk.atomic_numbers[b] == 6 && skeleton_valence(sk, b) == 4)
    });
    let Some(a) = site else {
        return false;
    };
    sk.hydrogens[a] += 1;
    sk.fixed_onium.push(a);
    sk.charge += 1;
    true
}

/// Where a cation has a ring nitrogen that can carry one more charge (a
/// bis-pyridinium hydrazone),
/// the proton goes to a two-coordinate nitrogen without hydrogen.
fn protonate_imine_beside_onium(sk: &mut Skeleton) -> bool {
    if sk.charge <= 0 || !crate::restore::has_ring_onium_site(sk) {
        return false;
    }
    let site = (0..sk.atomic_numbers.len()).find(|&a| {
        sk.atomic_numbers[a] == 7
            && sk.hydrogens[a] == 0
            && skeleton_valence(sk, a) == 2
            && !sk.mobile.iter().any(|g| g.atoms.contains(&a))
    });
    let Some(a) = site else {
        return false;
    };
    sk.hydrogens[a] += 1;
    sk.charge += 1;
    true
}
