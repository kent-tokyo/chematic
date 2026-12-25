//! `InchiToMol` valence cleanup rules.

use super::*;

pub(super) fn set_bt(m: &mut Mol, a: usize, b: usize, bt: BondType) {
    if let Some(x) = m.bond_between(a, b) {
        m.bonds[x].bt = bt;
    }
}

pub(super) fn ev(m: &mut Mol, a: usize) -> i32 {
    m.calc_explicit_valence(a, false).unwrap_or(-1)
}

/// `_Valence4NCleanUp1`: C1=NN=[N-]=N1.
pub(super) fn v4n_1(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 7 || m.atoms[a].charge != -1 || ev(m, a) != 4 {
        return false;
    }
    m.atoms[a].anum = 50;
    m.atoms[a].charge = 0;
    let mt = substruct_matches(
        m,
        &[6, 7, 50, 7, 7],
        &[
            (0, 1, Some(S)),
            (1, 2, Some(D)),
            (2, 3, Some(D)),
            (3, 4, Some(S)),
            (4, 0, Some(D)),
        ],
    );
    if mt.len() != 1 {
        m.atoms[a].anum = 7;
        m.atoms[a].charge = -1;
        return false;
    }
    let p = &mt[0];
    set_bt(m, p[0], p[1], D);
    set_bt(m, p[1], p[2], S);
    set_bt(m, p[2], p[3], S);
    set_bt(m, p[3], p[4], D);
    set_bt(m, p[4], p[0], S);
    m.atoms[a].anum = 7;
    m.atoms[a].charge = -1;
    true
}

pub(super) fn v4n_2(m: &mut Mol, a: usize) -> bool {
    let Some((t, path)) = find_alt(m, a, 7, 0, D, D, 1) else {
        return false;
    };
    let top = *path.last().expect("path");
    m.bonds[top].bt = S;
    m.atoms[a].charge = 0;
    m.atoms[t].charge = -1;
    true
}

pub(super) fn v5n_1(m: &mut Mol, a: usize) -> bool {
    let Some((t, path)) = find_alt(m, a, 7, 1, D, D, 5) else {
        return false;
    };
    m.atoms[t].charge = 0;
    ev(m, t);
    flip_path(m, &path);
    m.atoms[a].charge = 1;
    true
}

pub(super) fn v5n_2(m: &mut Mol, a: usize) -> bool {
    let Some((t, mut path)) = find_alt(m, a, 7, -1, T, S, 2) else {
        return false;
    };
    let b = path.pop().expect("path");
    m.bonds[b].bt = S;
    let other = m.bonds[b].other(a);
    m.atoms[other].charge = -1;
    let b2 = *path.last().expect("path");
    m.bonds[b2].bt = D;
    m.atoms[t].charge = 0;
    ev(m, t);
    ev(m, a);
    true
}

pub(super) fn v5n_3(m: &mut Mol, a: usize) -> bool {
    let Some((t, path)) = find_alt(m, a, 7, 0, D, D, 1) else {
        return false;
    };
    if find_alt(m, a, 8, 0, D, D, 1).is_none() {
        m.atoms[t].charge = -1;
        ev(m, t);
        let top = *path.last().expect("path");
        m.bonds[top].bt = S;
        m.atoms[a].charge = 1;
        ev(m, a);
    }
    true
}

pub(super) fn v5n_4(m: &mut Mol, a: usize) -> bool {
    let mut found: Vec<(usize, usize)> = Vec::new();
    for &b in &m.atom_bonds[a] {
        let nbr = m.bonds[b].other(a);
        if m.atoms[nbr].anum == 14 && m.atoms[nbr].charge == -1 && m.bonds[b].bt == D {
            if found.len() >= 2 {
                return false;
            }
            found.push((nbr, b));
        }
    }
    if found.len() != 2 {
        return false;
    }
    for (nbr, b) in found {
        m.atoms[nbr].charge = 0;
        m.bonds[b].bt = S;
    }
    true
}

pub(super) fn v5n_5(m: &mut Mol, a: usize, anum: u32) -> bool {
    // RDKit shares one visited set between the two searches.
    let mut visited = HashSet::new();
    let mut path_u = Vec::new();
    let mut path_c = Vec::new();
    let unch = find_alternating_bonds(
        m,
        a,
        anum,
        0,
        Some(D),
        D,
        0,
        7,
        None,
        &mut path_u,
        &mut visited,
    );
    let chg = find_alternating_bonds(
        m,
        a,
        anum,
        1,
        Some(D),
        D,
        0,
        7,
        None,
        &mut path_c,
        &mut visited,
    );
    if unch.is_none() && chg.is_none() {
        return false;
    }
    let path = if unch.is_none() { path_c } else { path_u };
    if let (Some(_), Some(c)) = (unch, chg) {
        m.atoms[c].charge = 0;
        m.atoms[c].num_explicit_hs = 0;
    }
    m.atoms[a].charge = 1;
    flip_path(m, &path);
    match (unch, chg) {
        (Some(u), Some(_)) => m.atoms[u].num_explicit_hs = 1,
        (Some(u), None) => m.atoms[u].charge = -1,
        (None, Some(c)) => m.atoms[c].charge = 0,
        (None, None) => {}
    }
    if let Some(c) = chg {
        ev(m, c);
    }
    if let Some(u) = unch {
        ev(m, u);
    }
    true
}

pub(super) fn v5n_6(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 7 || m.atoms[a].charge != 0 || ev(m, a) != 5 {
        return false;
    }
    m.atoms[a].anum = 50;
    let mt = substruct_matches(
        m,
        &[6, 6, 50, 6, 6, 7, 6],
        &[
            (0, 1, Some(S)),
            (1, 2, Some(D)),
            (2, 3, Some(D)),
            (3, 4, None),
            (4, 5, Some(S)),
            (5, 0, Some(D)),
            (2, 6, Some(S)),
        ],
    );
    if mt.len() != 1 {
        m.atoms[a].anum = 7;
        return false;
    }
    let p = &mt[0];
    set_bt(m, p[0], p[1], D);
    set_bt(m, p[1], p[2], S);
    set_bt(m, p[4], p[5], D);
    set_bt(m, p[5], p[0], S);
    m.atoms[a].anum = 7;
    m.atoms[a].charge = 1;
    true
}

pub(super) fn v5n_7(m: &mut Mol, a: usize) -> bool {
    let Some((t, path)) = find_alt(m, a, 8, 0, D, D, 5) else {
        return false;
    };
    if m.atoms[a].anum != 7 || m.atoms[a].charge != 0 || ev(m, a) != 5 {
        return false;
    }
    m.atoms[a].anum = 50;
    let mt = substruct_matches(
        m,
        &[6, 6, 50, 7, 6, 8, 6],
        &[
            (0, 1, None),
            (1, 2, Some(D)),
            (2, 3, Some(D)),
            (3, 4, Some(S)),
            (4, 5, Some(S)),
            (5, 0, Some(S)),
            (2, 6, Some(S)),
        ],
    );
    if mt.len() != 1 {
        m.atoms[a].anum = 7;
        return false;
    }
    let p = &mt[0];
    set_bt(m, p[1], p[2], S);
    flip_path(m, &path);
    m.atoms[t].charge = -1;
    m.atoms[a].anum = 7;
    true
}

pub(super) fn v5n_8(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 7 || m.atoms[a].charge != 0 || ev(m, a) != 5 {
        return false;
    }
    m.atoms[a].anum = 50;
    let mt = substruct_matches(
        m,
        &[6, 7, 6, 7, 7, 50],
        &[
            (0, 1, Some(S)),
            (1, 2, Some(D)),
            (2, 3, Some(S)),
            (3, 4, Some(D)),
            (4, 0, Some(S)),
            (5, 0, Some(D)),
        ],
    );
    if mt.len() != 1 {
        m.atoms[a].anum = 7;
        return false;
    }
    let p = &mt[0];
    set_bt(m, p[1], p[2], S);
    set_bt(m, p[2], p[3], D);
    set_bt(m, p[3], p[4], S);
    set_bt(m, p[4], p[0], D);
    set_bt(m, p[5], p[0], S);
    m.atoms[p[1]].charge = -1;
    m.atoms[a].anum = 7;
    m.atoms[a].charge = 1;
    true
}

pub(super) fn v5n_9(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 7 || m.atoms[a].charge != 0 || ev(m, a) != 5 {
        return false;
    }
    m.atoms[a].anum = 50;
    let mt = substruct_matches(
        m,
        &[6, 7, 7, 6, 6, 50],
        &[
            (0, 1, Some(S)),
            (1, 2, Some(D)),
            (2, 3, Some(S)),
            (3, 4, Some(D)),
            (4, 0, Some(S)),
            (5, 0, Some(D)),
        ],
    );
    if mt.len() != 1 {
        m.atoms[a].anum = 7;
        return false;
    }
    let p = &mt[0];
    set_bt(m, p[0], p[1], D);
    set_bt(m, p[1], p[2], S);
    set_bt(m, p[5], p[0], S);
    m.atoms[p[2]].charge = -1;
    m.atoms[a].anum = 7;
    m.atoms[a].charge = 1;
    true
}

pub(super) fn v5n_a(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 7 || m.atoms[a].charge != 0 || ev(m, a) != 5 {
        return false;
    }
    let matches = substruct_matches(m, &[7, 7], &[(0, 1, Some(D))]);
    if matches.is_empty() {
        return false;
    }
    let mut best: Option<Vec<usize>> = None;
    for mt in matches {
        if mt[0] == a || mt[1] == a {
            continue;
        }
        m.atoms[mt[0]].anum = 50;
        m.atoms[mt[1]].anum = 50;
        if let Some((_, path)) = find_alt(m, a, 50, 0, D, D, 9)
            && best.as_ref().is_none_or(|b| path.len() < b.len())
        {
            best = Some(path);
        }
        m.atoms[mt[0]].anum = 7;
        m.atoms[mt[1]].anum = 7;
    }
    match best {
        Some(path) if !path.is_empty() => {
            flip_path(m, &path);
            m.atoms[a].charge = 1;
            ev(m, a);
            true
        }
        _ => false,
    }
}

pub(super) fn v5n_b(m: &mut Mol, a: usize) -> bool {
    let Some((t, path)) = find_alt(m, a, 6, 0, D, D, 1) else {
        return false;
    };
    m.atoms[t].charge = -1;
    ev(m, t);
    let top = *path.last().expect("path");
    m.bonds[top].bt = S;
    m.atoms[a].charge = 1;
    ev(m, a);
    true
}

pub(super) fn v7s_1(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 16 || m.atoms[a].charge != -1 || ev(m, a) != 7 {
        return false;
    }
    let (mut n_c, mut n_o) = (0, 0);
    let mut last_o: Option<usize> = None;
    for &b in &m.atom_bonds[a] {
        let o = m.bonds[b].other(a);
        match m.atoms[o].anum {
            8 => {
                if m.bonds[b].bt != D {
                    n_o = 100;
                    break;
                }
                last_o = Some(o);
                n_o += 1;
            }
            6 => {
                if m.bonds[b].bt != S {
                    n_c = 100;
                    break;
                }
                n_c += 1;
            }
            _ => {
                n_c = 100;
                break;
            }
        }
    }
    match last_o {
        Some(o) if n_c == 1 || n_o == 3 => {
            set_bt(m, o, a, S);
            m.atoms[o].charge = -1;
            m.atoms[a].charge = 0;
            ev(m, o);
            ev(m, a);
            true
        }
        _ => false,
    }
}

pub(super) fn v7s_2(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 16 || m.atoms[a].charge != -1 || ev(m, a) != 7 {
        return false;
    }
    let Some((_, path)) = find_alt(m, a, 7, 0, D, T, 3) else {
        return false;
    };
    for &b in path.iter().rev() {
        m.bonds[b].bt = match m.bonds[b].bt {
            S => D,
            D => S,
            T => D,
            other => other,
        };
    }
    m.atoms[a].charge = 0;
    ev(m, a);
    true
}

pub(super) fn v7s_3(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 16 || m.atoms[a].charge != -1 || ev(m, a) != 7 {
        return false;
    }
    let Some((t, path)) = find_alt(m, a, 7, 0, D, D, 1) else {
        return false;
    };
    let top = *path.last().expect("path");
    m.bonds[top].bt = S;
    m.atoms[t].charge = -1;
    m.atoms[a].charge = 0;
    ev(m, a);
    true
}

pub(super) fn v8s_1(m: &mut Mol, a: usize) -> bool {
    if m.atoms[a].anum != 16 || m.atoms[a].charge != -1 || ev(m, a) != 7 {
        return false;
    }
    let Some((t, path)) = find_alt(m, a, 7, 0, D, D, 9) else {
        return false;
    };
    flip_path(m, &path);
    m.atoms[t].charge = -1;
    ev(m, t);
    m.atoms[t].num_explicit_hs = 0;
    m.atoms[a].charge = 0;
    ev(m, a);
    true
}

pub(super) fn v8cl_1(m: &mut Mol, a: usize) -> bool {
    if ev(m, a) != 8 || m.atoms[a].charge != -1 {
        return false;
    }
    if !m.nbrs(a).all(|o| m.atoms[o].anum == 8) {
        return false;
    }
    m.atoms[a].charge = 3;
    for b in m.atom_bonds[a].clone() {
        if m.bonds[b].bt == D {
            m.bonds[b].bt = S;
            let o = m.bonds[b].other(a);
            m.atoms[o].charge = -1;
            ev(m, o);
        }
    }
    ev(m, a);
    true
}

pub(super) fn v5cl_1(m: &mut Mol, a: usize) -> bool {
    if ev(m, a) != 6 || m.atoms[a].charge != 1 {
        return false;
    }
    let Some((t, path)) = find_alt(m, a, 8, -1, S, S, 1) else {
        return false;
    };
    let top = *path.last().expect("path");
    m.bonds[top].bt = D;
    m.atoms[a].charge = 0;
    m.atoms[t].charge = 0;
    ev(m, a);
    true
}

pub(super) fn v3cl_1(m: &mut Mol, a: usize) -> bool {
    if ev(m, a) != 3 || m.atoms[a].charge != 0 {
        return false;
    }
    let Some((_, path)) = find_alt(m, a, 16, 0, T, T, 1) else {
        return false;
    };
    let top = *path.last().expect("path");
    m.bonds[top].bt = S;
    ev(m, a);
    true
}

/// `cleanUp` of RDKit's InChI reader (not `MolOps::cleanUp`).
pub(super) fn inchi_clean_up(m: &mut Mol) {
    for a in 0..m.atoms.len() {
        match m.atoms[a].anum {
            7 => cleanup_nitrogen(m, a),
            17 => cleanup_chlorine(m, a),
            16 => cleanup_sulfur(m, a),
            35 => cleanup_bromine(m, a),
            _ => {}
        }
    }
}

pub(super) fn cleanup_nitrogen(m: &mut Mol, a: usize) {
    if ev(m, a) == 4 {
        if !v4n_1(m, a) && m.atoms[a].charge == -1 {
            v4n_2(m, a);
        }
        return;
    }
    if m.atoms[a].charge != 0 {
        return;
    }
    let arom = m.atoms[a].aromatic;
    m.atoms[a].aromatic = false;
    if ev(m, a) == 5 {
        let _ = v5n_6(m, a)
            || v5n_7(m, a)
            || v5n_8(m, a)
            || v5n_9(m, a)
            || v5n_a(m, a)
            || v5n_1(m, a)
            || v5n_2(m, a)
            || v5n_3(m, a)
            || v5n_4(m, a)
            || v5n_5(m, a, 8)
            || v5n_5(m, a, 16)
            || v5n_5(m, a, 9)
            || v5n_5(m, a, 17)
            || v5n_b(m, a);
    }
    if arom {
        m.atoms[a].aromatic = true;
    }
}

pub(super) fn cleanup_chlorine(m: &mut Mol, a: usize) {
    if ev(m, a) == 8 && v8cl_1(m, a) {
        return;
    }
    if ev(m, a) == 5 && v5cl_1(m, a) {
        return;
    }
    if ev(m, a) == 3 {
        v3cl_1(m, a);
    }
}

pub(super) fn cleanup_sulfur(m: &mut Mol, a: usize) {
    match ev(m, a) {
        7 if !(v7s_1(m, a) || v7s_2(m, a) || v7s_3(m, a)) => v8s_1(m, a),
        8 => v8s_1(m, a),
        _ => false,
    };
}

pub(super) fn cleanup_bromine(m: &mut Mol, a: usize) {
    if ev(m, a) != 3 || m.atoms[a].charge != 0 || m.degree(a) != 1 {
        return;
    }
    let b = m.atom_bonds[a][0];
    let other = m.bonds[b].other(a);
    if m.atoms[other].anum == 34 {
        m.bonds[b].bt = S;
    }
}
