//! Eigenvalue-based RDKit descriptors: `BCUT2D` (`BCUT.cpp`) and
//! `Ipc`/`AvgIpc` (`GraphDescriptors.cpp`, 2026.09).
//!
//! RDKit uses Eigen's `SelfAdjointEigenSolver`; this module uses a
//! Householder tridiagonalization with implicit QL iteration. Both are
//! backward stable, so the eigenvalues agree to rounding, not bit for bit.

use chematic_core::{BondOrder, Molecule};

/// Eigenvalues of the symmetric `n`×`n` row-major matrix `a`, ascending.
pub(crate) fn symmetric_eigenvalues(mut a: Vec<f64>, n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n];
    tridiagonalize(&mut a, n, &mut d, &mut e);
    implicit_ql(&mut d, &mut e);
    d.sort_by(f64::total_cmp);
    d
}

/// Householder reduction to tridiagonal form (eigenvalues only):
/// diagonal in `d`, sub-diagonal in `e[1..]`.
fn tridiagonalize(a: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64]) {
    for i in (1..n).rev() {
        // Row `i` left of the diagonal, and the rows above it.
        let (above, row) = a.split_at_mut(i * n);
        let v = &mut row[..i];
        let last = v[i - 1];
        if i == 1 {
            e[i] = last;
            continue;
        }
        let scale: f64 = v.iter().map(|x| x.abs()).sum();
        if scale == 0.0 {
            e[i] = last;
            continue;
        }
        let mut h = 0.0;
        for x in v.iter_mut() {
            *x /= scale;
            h += *x * *x;
        }
        let f = v[i - 1];
        let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
        e[i] = scale * g;
        h -= f * g;
        v[i - 1] = f - g;
        // e = (lower triangle as a symmetric matrix) * v, row by row. Each
        // sum takes its terms in column order.
        for (j, row) in above.chunks_exact(n).enumerate() {
            let vj = v[j];
            let mut g = 0.0;
            for ((&x, &vk), ek) in row[..j].iter().zip(&v[..j]).zip(&mut e[..j]) {
                g += x * vk;
                *ek += x * vj;
            }
            e[j] = g + row[j] * vj;
        }
        let mut f = 0.0;
        for (ej, &vj) in e.iter_mut().zip(v.iter()) {
            *ej /= h;
            f += *ej * vj;
        }
        let hh = f / (h + h);
        for (j, row) in above.chunks_exact_mut(n).enumerate() {
            let f = v[j];
            let g = e[j] - hh * f;
            e[j] = g;
            for ((x, &ek), &vk) in row[..=j].iter_mut().zip(&e[..=j]).zip(&v[..=j]) {
                *x -= f * ek + g * vk;
            }
        }
    }
    e[0] = 0.0;
    for (i, di) in d.iter_mut().enumerate() {
        *di = a[i * n + i];
    }
}

/// Implicit-shift QL on a symmetric tridiagonal matrix.
fn implicit_ql(d: &mut [f64], e: &mut [f64]) {
    let n = d.len();
    for i in 1..n {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;
    for l in 0..n {
        let mut iter = 0;
        loop {
            let mut m = l;
            while m + 1 < n {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= f64::EPSILON * dd {
                    break;
                }
                m += 1;
            }
            if m == l || iter == 60 {
                break;
            }
            iter += 1;
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r.abs() } else { -r.abs() });
            let (mut s, mut c, mut p) = (1.0, 1.0, 0.0);
            let mut i = m;
            let mut underflow = false;
            while i > l {
                i -= 1;
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    underflow = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
            }
            if underflow {
                continue;
            }
            d[l] -= p;
            e[l] = g;
            e[m] = 0.0;
        }
    }
}

/// `rdInfoTheory.InfoEntropy` (`InfoGainFuncs.h`).
fn info_entropy(values: &[f64]) -> f64 {
    let total: f64 = values.iter().sum();
    let mut accum = 0.0f64;
    if total != 0.0 {
        for &v in values {
            let d = v / total;
            if d != 0.0 {
                accum += -d * d.ln();
            }
        }
    }
    accum / std::f64::consts::LN_2
}

/// RDKit 2026.09 `calcIpc(mol, avg)`: the characteristic polynomial of the
/// adjacency matrix, expanded from its eigenvalues in order of increasing
/// magnitude; `(Ipc, AvgIpc)`.
pub(crate) fn ipc_and_avg(mol: &Molecule) -> (f64, f64) {
    let n = mol.atom_count();
    let mut adj = vec![0.0; n * n];
    for (_, bond) in mol.bonds() {
        let (i, j) = (bond.atom1.0 as usize, bond.atom2.0 as usize);
        if i != j {
            adj[i * n + j] = 1.0;
            adj[j * n + i] = 1.0;
        }
    }
    let mut roots = symmetric_eigenvalues(adj, n);
    roots.sort_by(|x, y| x.abs().total_cmp(&y.abs()));
    let mut poly = Vec::with_capacity(n + 1);
    poly.push(1.0f64);
    for r in roots {
        poly.push(0.0);
        for i in (1..poly.len()).rev() {
            poly[i] -= r * poly[i - 1];
        }
    }
    for v in &mut poly {
        *v = v.abs();
    }
    let entropy = info_entropy(&poly);
    let sum: f64 = poly.iter().sum();
    (sum * entropy, entropy)
}

/// RDKit `BCUT2D(mol)`: the highest and lowest eigenvalues of the Burden
/// matrix with atomic mass, Gasteiger charge, Crippen logP and Crippen MR
/// on the diagonal, in RDKit's order (MWHI, MWLOW, CHGHI, CHGLO, LOGPHI,
/// LOGPLOW, MRHI, MRLOW). `None` where RDKit raises: a bond other than
/// single, double, triple or aromatic, or an atom without Gasteiger
/// parameters.
pub(super) fn bcut2d(mol: &Molecule, charge_source: &Molecule, masses: &[f64]) -> Option<[f64; 8]> {
    let heavy: Vec<usize> = mol
        .atoms()
        .filter(|(_, a)| a.wildcard || a.element.atomic_number() != 1)
        .map(|(i, _)| i.0 as usize)
        .collect();
    let n = heavy.len();
    if mol.atom_count() == 0 {
        return Some([0.0; 8]);
    }
    let mut pos = vec![usize::MAX; mol.atom_count()];
    for (p, &a) in heavy.iter().enumerate() {
        pos[a] = p;
    }
    let mut burden = vec![0.001; n * n];
    for (bond_idx, bond) in mol.bonds() {
        let (i, j) = (pos[bond.atom1.0 as usize], pos[bond.atom2.0 as usize]);
        if i == usize::MAX || j == usize::MAX {
            continue;
        }
        let order = if bond.order == BondOrder::Aromatic
            && charge_source.bond(bond_idx).order == BondOrder::Triple
        {
            BondOrder::Triple
        } else {
            bond.order
        };
        let score = match order {
            BondOrder::Aromatic => 0.816_496_580_927_726_1,
            BondOrder::Single | BondOrder::Up | BondOrder::Down => 1.0,
            BondOrder::Double => 0.707_106_781_186_547_5,
            BondOrder::Triple => 0.577_350_269_189_625_8,
            _ => return None,
        };
        burden[i * n + j] = score;
        burden[j * n + i] = score;
    }
    let charges = crate::gasteiger::gasteiger_charges_strict(charge_source)?;
    let (logp, mr) = crate::descriptors::crippen_heavy_atom_contribs(mol);
    let mut out = [0.0; 8];
    for (k, prop) in [masses, &charges, &logp, &mr].into_iter().enumerate() {
        let mut m = burden.clone();
        for (p, &a) in heavy.iter().enumerate() {
            m[p * n + p] = prop[a];
        }
        let eig = symmetric_eigenvalues(m, n);
        if let (Some(&lo), Some(&hi)) = (eig.first(), eig.last()) {
            out[2 * k] = hi;
            out[2 * k + 1] = lo;
        }
    }
    Some(out)
}

#[cfg(test)]
mod reduction_tests {
    use super::*;

    /// The reduction written with index arithmetic, column by column.
    fn column_wise(a: &mut [f64], n: usize, d: &mut [f64], e: &mut [f64]) {
        let at = |i: usize, j: usize| i * n + j;
        for i in (1..n).rev() {
            let l = i - 1;
            let mut h = 0.0;
            if l > 0 {
                let scale: f64 = (0..=l).map(|k| a[at(i, k)].abs()).sum();
                if scale == 0.0 {
                    e[i] = a[at(i, l)];
                } else {
                    for k in 0..=l {
                        a[at(i, k)] /= scale;
                        h += a[at(i, k)] * a[at(i, k)];
                    }
                    let f = a[at(i, l)];
                    let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                    e[i] = scale * g;
                    h -= f * g;
                    a[at(i, l)] = f - g;
                    let mut f = 0.0;
                    for j in 0..=l {
                        let mut g = 0.0;
                        for k in 0..=j {
                            g += a[at(j, k)] * a[at(i, k)];
                        }
                        for k in (j + 1)..=l {
                            g += a[at(k, j)] * a[at(i, k)];
                        }
                        e[j] = g / h;
                        f += e[j] * a[at(i, j)];
                    }
                    let hh = f / (h + h);
                    for j in 0..=l {
                        let f = a[at(i, j)];
                        let g = e[j] - hh * f;
                        e[j] = g;
                        for k in 0..=j {
                            a[at(j, k)] -= f * e[k] + g * a[at(i, k)];
                        }
                    }
                }
            } else {
                e[i] = a[at(i, l)];
            }
            d[i] = h;
        }
        e[0] = 0.0;
        for (i, di) in d.iter_mut().enumerate() {
            *di = a[at(i, i)];
        }
    }

    #[test]
    fn row_wise_reduction_is_bit_identical() {
        let mut state = 11u64;
        for n in [1usize, 2, 3, 4, 7, 16, 41] {
            for _ in 0..20 {
                let mut a = vec![0.0f64; n * n];
                for i in 0..n {
                    for j in i..n {
                        state = state
                            .wrapping_mul(6_364_136_223_846_793_005)
                            .wrapping_add(1);
                        // Mostly zeros, as in adjacency and Burden matrices.
                        let v =
                            [0.0, 0.0, 0.0, 0.001, 1.0, -0.707, 12.011][(state >> 40) as usize % 7];
                        a[i * n + j] = v;
                        a[j * n + i] = v;
                    }
                }
                let run = |f: fn(&mut [f64], usize, &mut [f64], &mut [f64])| {
                    let (mut m, mut d, mut e) = (a.clone(), vec![0.0; n], vec![0.0; n]);
                    f(&mut m, n, &mut d, &mut e);
                    d.iter().chain(&e).map(|x| x.to_bits()).collect::<Vec<_>>()
                };
                assert_eq!(run(tridiagonalize), run(column_wise), "n = {n}");
            }
        }
    }
}
