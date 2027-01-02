//! Extended topochemical atom (ETA) indices of Roy and Ghosh.

use chematic_core::{
    Atom, AtomIdx, BondOrder, Element, Molecule, MoleculeBuilder, implicit_hcount,
};

use super::matrices::{bond_order, distance_matrix};
use super::{Context, Values};
use crate::rdkit_descriptor_list::estate::{n_outer_elecs, rdkit_atomic_number, total_hs};

fn period(z: u32) -> f64 {
    match z {
        1..=2 => 1.0,
        3..=10 => 2.0,
        11..=18 => 3.0,
        19..=36 => 4.0,
        37..=54 => 5.0,
        55..=86 => 6.0,
        _ => 7.0,
    }
}

fn core_count(z: u32) -> f64 {
    if z == 1 {
        return 0.0;
    }
    let zv = f64::from(n_outer_elecs(z));
    (f64::from(z) - zv) / (zv * (period(z) - 1.0))
}

fn epsilon(z: u32) -> f64 {
    0.3 * f64::from(n_outer_elecs(z)) - core_count(z)
}

fn sigma_beta(neighbour_eps: impl Iterator<Item = f64>, eps: f64) -> f64 {
    neighbour_eps
        .map(|e| if (e - eps).abs() <= 0.3 { 0.5 } else { 0.75 })
        .sum()
}

/// The hydrogen atoms a molecule of these elements, charges and bond orders
/// has after sanitization; `None` for a valence RDKit would refuse.
fn altered_hydrogens(
    mol: &Molecule,
    kekule: &[BondOrder],
    heavy: &[usize],
    saturated: bool,
) -> Option<usize> {
    let mut builder = MoleculeBuilder::new();
    let mut map = vec![usize::MAX; mol.atom_count()];
    for &a in heavy {
        let old = mol.atom(AtomIdx(a as u32));
        let mut atom = Atom::new(if saturated { old.element } else { Element::C });
        if saturated {
            atom.charge = old.charge;
        }
        map[a] = builder.add_atom(atom).0 as usize;
    }
    let mut used = vec![0.0; heavy.len()];
    for (i, bond) in mol.bonds() {
        let (a, b) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        if map[a] == usize::MAX || map[b] == usize::MAX {
            continue;
        }
        let carbon = |x: usize| mol.atom(AtomIdx(x as u32)).element == Element::C;
        let order = if saturated && !(carbon(a) && carbon(b)) {
            kekule[i.0 as usize]
        } else {
            BondOrder::Single
        };
        used[map[a]] += bond_order(order);
        used[map[b]] += bond_order(order);
        builder
            .add_bond(AtomIdx(map[a] as u32), AtomIdx(map[b] as u32), order)
            .ok()?;
    }
    let altered = builder.build();
    let mut hydrogens = 0;
    for (i, &bonds) in used.iter().enumerate() {
        let idx = AtomIdx(i as u32);
        let h = implicit_hcount(&altered, idx);
        let atom = altered.atom(idx);
        // Carbon, nitrogen and oxygen have no higher valence state.
        let limit = match atom.element.atomic_number() {
            6 => 4.0 - f64::from(atom.charge.unsigned_abs()),
            7 => 3.0 + f64::from(atom.charge),
            8 => 2.0 + f64::from(atom.charge),
            _ => f64::INFINITY,
        };
        if bonds > limit {
            return None;
        }
        hydrogens += usize::from(h);
    }
    Some(hydrogens)
}

pub(super) fn compute(ctx: &Context<'_>, out: &mut Values) {
    let mol = ctx.heavy;
    let all = mol.atom_count();
    let heavy: Vec<usize> = (0..all)
        .filter(|&a| rdkit_atomic_number(mol, AtomIdx(a as u32)) != 1)
        .collect();
    let n = all as f64;
    let usable = ctx.connected && all > 0;
    let kekule = ctx.kekule.as_ref().filter(|_| usable);
    let Some(kekule) = kekule else {
        for name in super::ALL_NAMES.iter().filter(|name| name.contains("ETA_")) {
            out.set(name, f64::NAN);
        }
        return;
    };
    let z: Vec<u32> = (0..all)
        .map(|a| rdkit_atomic_number(mol, AtomIdx(a as u32)))
        .collect();
    let core: Vec<f64> = z.iter().map(|&z| core_count(z)).collect();
    let eps: Vec<f64> = z.iter().map(|&z| epsilon(z)).collect();
    let degree: Vec<usize> = (0..all).map(|a| mol.degree(AtomIdx(a as u32))).collect();

    let [sigma, non_sigma, delta] = beta_parts(mol, kekule, &z, &eps);
    let alpha: f64 = core.iter().sum();
    // The reference alkane: every heavy atom a carbon, every bond single.
    let reference_ok = mol
        .bonds()
        .all(|(_, b)| degree[b.atom1.0 as usize] <= 4 && degree[b.atom2.0 as usize] <= 4)
        && heavy.iter().all(|&a| degree[a] <= 4);
    let reference_alpha = if reference_ok {
        core_count(6) * heavy.len() as f64
    } else {
        f64::NAN
    };
    let betas: Vec<f64> = (0..all)
        .map(|a| sigma[a] + non_sigma[a] + delta[a])
        .collect();
    let reference_heavy = if reference_ok {
        Some(heavy.as_slice())
    } else {
        None
    };
    let eta_reference = composite_indices(mol, out, &z, &core, &betas, reference_heavy);
    branching(mol, out, eta_reference);
    shape_and_alpha(out, n, &degree, &core, alpha, reference_alpha);
    let (beta_s, beta_ns) = beta_sums(out, n, &sigma, &non_sigma, &delta);
    let e2 = epsilons(ctx, out, kekule, &z, &eps, &heavy);
    pair(out, n, "dBeta", beta_ns - beta_s);
    let psi = alpha / (n * e2);
    out.set("ETA_psi_1", psi);
    out.set("ETA_dPsi_A", (0.714 - psi).max(0.0));
    out.set("ETA_dPsi_B", (psi - 0.714).max(0.0));
}

/// Sets `ETA_<name>` and its per-atom average.
fn pair(out: &mut Values, n: f64, name: &str, v: f64) {
    out.set(&format!("ETA_{name}"), v);
    out.set(&format!("AETA_{name}"), v / n);
}

/// Per atom: the sigma, non-sigma and lone-pair contributions to beta.
fn beta_parts(mol: &Molecule, kekule: &[BondOrder], z: &[u32], eps: &[f64]) -> [Vec<f64>; 3] {
    let all = mol.atom_count();
    let ring = chematic_perception::ring_atom_flags(mol);
    let (mut sigma, mut non_sigma, mut delta) = (vec![0.0; all], vec![0.0; all], vec![0.0; all]);
    for a in 0..all {
        let idx = AtomIdx(a as u32);
        sigma[a] = sigma_beta(
            mol.neighbors(idx)
                .map(|(b, _)| b.0 as usize)
                .filter(|&b| z[b] != 1)
                .map(|b| eps[b]),
            eps[a],
        );
        let mut valence = f64::from(total_hs(mol, idx));
        let mut next_aromatic = false;
        for (b, bond) in mol.neighbors(idx) {
            let b = b.0 as usize;
            let order = kekule[bond.0 as usize];
            valence += bond_order(order);
            next_aromatic |= mol.atom(AtomIdx(b as u32)).aromatic;
            if z[b] == 1 || order == BondOrder::Single {
                continue;
            }
            let factor = if order == BondOrder::Triple { 2.0 } else { 1.0 };
            let weight = if mol.bond(bond).order == BondOrder::Aromatic {
                2.0
            } else if (eps[a] - eps[b]).abs() > 0.3 {
                1.5
            } else {
                1.0
            };
            non_sigma[a] += weight * factor;
        }
        let lone_pair =
            !mol.atom(idx).aromatic && !ring[a] && f64::from(n_outer_elecs(z[a])) - valence > 0.0;
        if lone_pair && next_aromatic {
            delta[a] = 0.5;
        }
    }

    [sigma, non_sigma, delta]
}

/// The composite indices and their functionality; returns the reference
/// alkane's values (all pairs, bonded pairs).
fn composite_indices(
    mol: &Molecule,
    out: &mut Values,
    z: &[u32],
    core: &[f64],
    betas: &[f64],
    reference: Option<&[usize]>,
) -> [f64; 2] {
    let all = mol.atom_count();
    let n = all as f64;
    let heavy: Vec<usize> = (0..all).filter(|&a| z[a] != 1).collect();
    let gamma: Vec<f64> = (0..all)
        .map(|a| {
            if betas[a] == 0.0 {
                f64::NAN
            } else {
                core[a] / betas[a]
            }
        })
        .collect();
    let reference_gamma: Vec<f64> = (0..all)
        .map(|a| {
            let beta = 0.5
                * mol
                    .neighbors(AtomIdx(a as u32))
                    .filter(|(b, _)| z[b.0 as usize] != 1)
                    .count() as f64;
            if beta == 0.0 {
                f64::NAN
            } else {
                core_count(6) / beta
            }
        })
        .collect();
    let dist = distance_matrix(mol);
    // Sum over atom pairs of sqrt(gamma_i gamma_j) / r, all or bonded.
    let composite = |gamma: &[f64], atoms: &[usize], local: bool| -> f64 {
        let mut v = 0.0;
        for (p, &i) in atoms.iter().enumerate() {
            for &j in &atoms[p + 1..] {
                let r = dist[i * all + j];
                if r != 0.0 && (!local || r == 1.0) {
                    v += (gamma[i] * gamma[j] / (r * r)).sqrt();
                }
            }
        }
        v
    };
    let every: Vec<usize> = (0..all).collect();
    let mut eta = [0.0; 2];
    let mut eta_reference = [f64::NAN; 2];
    for (local, suffix) in [(false, ""), (true, "_L")] {
        let l = usize::from(local);
        eta[l] = composite(&gamma, &every, local);
        if reference.is_some() {
            eta_reference[l] = composite(&reference_gamma, &heavy, local);
        }
        // The reference molecule holds the heavy atoms only.
        let reference_n = heavy.len() as f64;
        pair(out, n, &format!("eta{suffix}"), eta[l]);
        out.set(
            &format!("ETA_eta_R{}", if local { "L" } else { "" }),
            eta_reference[l],
        );
        out.set(
            &format!("AETA_eta_R{}", if local { "L" } else { "" }),
            eta_reference[l] / reference_n,
        );
        pair(
            out,
            n,
            &format!("eta_F{}", if local { "L" } else { "" }),
            eta_reference[l] - eta[l],
        );
    }
    eta_reference
}

fn branching(mol: &Molecule, out: &mut Values, eta_reference: [f64; 2]) {
    let all = mol.atom_count();
    let n = all as f64;
    let rings = super::rings(mol).len() as f64;
    let linear = match all {
        0 | 1 => f64::NAN,
        2 => 1.0,
        _ => std::f64::consts::SQRT_2 + 0.5 * (n - 3.0),
    };
    let branching = linear - eta_reference[1];
    pair(out, n, "eta_B", branching);
    pair(out, n, "eta_BR", branching + 0.086 * rings);
}

fn shape_and_alpha(
    out: &mut Values,
    n: f64,
    degree: &[usize],
    core: &[f64],
    alpha: f64,
    reference_alpha: f64,
) {
    let all = degree.len();
    pair(out, n, "alpha", alpha);
    for (name, d) in [("p", 1), ("y", 3), ("x", 4)] {
        let v: f64 = (0..all).filter(|&a| degree[a] == d).map(|a| core[a]).sum();
        out.set(
            &format!("ETA_shape_{name}"),
            if alpha == 0.0 { f64::NAN } else { v / alpha },
        );
    }
    out.set("ETA_dAlpha_A", ((alpha - reference_alpha) / n).max(0.0));
    out.set("ETA_dAlpha_B", ((reference_alpha - alpha) / n).max(0.0));
    if reference_alpha.is_nan() {
        out.set("ETA_dAlpha_A", f64::NAN);
        out.set("ETA_dAlpha_B", f64::NAN);
    }
}

fn beta_sums(
    out: &mut Values,
    n: f64,
    sigma: &[f64],
    non_sigma: &[f64],
    delta: &[f64],
) -> (f64, f64) {
    let beta_s = sigma.iter().sum::<f64>() / 2.0;
    let beta_ns_d: f64 = delta.iter().sum();
    let beta_ns = non_sigma.iter().sum::<f64>() / 2.0 + beta_ns_d;
    pair(out, n, "beta", beta_s + beta_ns);
    pair(out, n, "beta_s", beta_s);
    pair(out, n, "beta_ns", beta_ns);
    pair(out, n, "beta_ns_d", beta_ns_d);
    (beta_s, beta_ns)
}

/// The five epsilon averages and their differences; returns the second.
fn epsilons(
    ctx: &Context<'_>,
    out: &mut Values,
    kekule: &[BondOrder],
    z: &[u32],
    eps: &[f64],
    heavy: &[usize],
) -> f64 {
    let mol = ctx.heavy;
    let all = mol.atom_count();
    let n = all as f64;
    let hydrogens: usize = (0..all)
        .map(|a| total_hs(mol, AtomIdx(a as u32)) as usize)
        .sum::<usize>()
        + (all - heavy.len());
    let eps_h = epsilon(1);
    let heavy_eps: f64 = heavy.iter().map(|&a| eps[a]).sum();
    let with_h = |sum: f64, h: usize| (sum + eps_h * h as f64) / (heavy.len() + h) as f64;
    let e1 = with_h(heavy_eps, hydrogens);
    let e2 = eps.iter().sum::<f64>() / n;
    // Mordred counts hydrogens in the degree limit of this one.
    let crowded = (0..all).any(|a| ctx.full.degree(AtomIdx(a as u32)) > 4);
    let e3 = altered_hydrogens(mol, kekule, heavy, false)
        .filter(|_| !crowded)
        .map_or(f64::NAN, |h| with_h(epsilon(6) * heavy.len() as f64, h));
    // This one is built from the hydrogen-explicit Kekulé structure.
    let e4 = ctx
        .kekule_full
        .as_ref()
        .and_then(|k| altered_hydrogens(mol, k, heavy, true))
        .map_or(f64::NAN, |h| with_h(heavy_eps, h));
    // Every atom but the hydrogens on carbon.
    let on_other: usize = heavy
        .iter()
        .filter(|&&a| z[a] != 6)
        .map(|&a| {
            let idx = AtomIdx(a as u32);
            total_hs(mol, idx) as usize
                + mol
                    .neighbors(idx)
                    .filter(|(b, _)| z[b.0 as usize] == 1)
                    .count()
        })
        .sum();
    let e5 = with_h(heavy_eps, on_other);
    for (i, e) in [e1, e2, e3, e4, e5].into_iter().enumerate() {
        out.set(&format!("ETA_epsilon_{}", i + 1), e);
    }
    out.set("ETA_dEpsilon_A", e1 - e3);
    out.set("ETA_dEpsilon_B", e1 - e4);
    out.set("ETA_dEpsilon_C", e3 - e4);
    out.set("ETA_dEpsilon_D", e2 - e5);
    e2
}
