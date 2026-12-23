//! Atom and bond primitive evaluation.

use super::*;

pub(super) fn eval_atom_query(q: &AtomQuery, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    if ctx.config.use_chirality {
        // Defer exact @/@@ parity until the mapping is complete.
        return crate::match_chirality::candidate_query_result(q, |primitive| {
            eval_atom_primitive(primitive, idx, ctx)
        })
        .unwrap_or(true);
    }
    match q {
        AtomQuery::Primitive(p) => eval_atom_primitive(p, idx, ctx),
        AtomQuery::And(a, b) => eval_atom_query(a, idx, ctx) && eval_atom_query(b, idx, ctx),
        AtomQuery::Or(a, b) => eval_atom_query(a, idx, ctx) || eval_atom_query(b, idx, ctx),
        AtomQuery::Not(a) => !eval_atom_query(a, idx, ctx),
    }
}

pub(crate) fn effective_atomic_number(atom: &chematic_core::Atom) -> u8 {
    // A target `*` carries a placeholder element but has atomic number zero.
    if atom.wildcard {
        0
    } else {
        atom.element.atomic_number()
    }
}

pub(super) fn eval_atom_primitive(p: &AtomPrimitive, idx: AtomIdx, ctx: &EvalCtx<'_>) -> bool {
    let atom = ctx.mol.atom(idx);
    match p {
        AtomPrimitive::AtomicNum(n) => effective_atomic_number(atom) == *n,
        AtomPrimitive::Symbol(s) => !atom.wildcard && atom.element.symbol() == s.as_str(),
        AtomPrimitive::Aromatic(a) => atom.aromatic == *a,
        AtomPrimitive::Charge(c) => atom.charge == *c,
        AtomPrimitive::HCount(h) => eval_hcount(idx, ctx, *h),
        AtomPrimitive::ImplicitHCount(h) => implicit_hcount(ctx.mol, idx) == *h,
        AtomPrimitive::Degree(d) => ctx.mol.neighbors(idx).count() as u8 == *d,
        AtomPrimitive::RingMembership(r) => ctx.in_any_ring(idx) == *r,
        AtomPrimitive::RingSize(n) => ctx
            .rings()
            .rings()
            .iter()
            .any(|ring| ring.len() == *n as usize && ring.contains(&idx)),
        AtomPrimitive::MinRingSize(n) => ctx.min_ring_size(idx) == Some(*n),
        AtomPrimitive::Wildcard => true,
        AtomPrimitive::Recursive(sub_query) => has_match_anchored(sub_query, idx, ctx),
        AtomPrimitive::Valence(v) => eval_valence(idx, ctx, *v),
        AtomPrimitive::RingBondCount(x) => eval_ring_bond_count(idx, ctx, *x),
        AtomPrimitive::TotalConnectivity(x) => {
            ctx.mol.neighbors(idx).count() as u8 + implicit_hcount(ctx.mol, idx) == *x
        }
        AtomPrimitive::RingCount(0) => !ctx.in_any_ring(idx),
        AtomPrimitive::RingCount(n) => ctx.ring_count(idx) == *n,
        AtomPrimitive::Hybridization(h) => eval_hybridization(idx, ctx, *h),
        // An unlabelled atom has isotope 0, as in RDKit (`[0C]` matches it).
        AtomPrimitive::Isotope(mass) => {
            !ctx.config.use_isotopes || ctx.mol.atom(idx).isotope.unwrap_or(0) == *mass
        }
        AtomPrimitive::Chirality(kind) => eval_chirality(idx, ctx, *kind),
        AtomPrimitive::HeteroNeighborCount(n) => {
            hetero_neighbor_count(ctx.mol, idx, false) == usize::from(*n)
        }
        AtomPrimitive::AliphaticHeteroNeighborCount(n) => {
            hetero_neighbor_count(ctx.mol, idx, true) == usize::from(*n)
        }
        AtomPrimitive::HeavyDegree(n) => {
            crate::match_vf2::smarts_heavy_degree(ctx.mol, idx) == usize::from(*n)
        }
    }
}

/// Heteroatom neighbours (not C, not H) of `idx`, only non-aromatic ones
/// when `aliphatic_only` — RDKit's `z` / `Z` SMARTS extensions.
pub(crate) fn hetero_neighbor_count(
    mol: &chematic_core::Molecule,
    idx: AtomIdx,
    aliphatic_only: bool,
) -> usize {
    mol.neighbors(idx)
        .filter(|(nb, _)| {
            let a = mol.atom(*nb);
            let hetero = !a.wildcard && !matches!(a.element.atomic_number(), 1 | 6);
            let counted = !aliphatic_only || !a.aromatic;
            hetero && counted
        })
        .count()
}

/// Total H count (explicit H neighbors + implicit H) for HCount primitive.
pub(super) fn eval_hcount(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    smarts_total_hcount(ctx.mol, idx) == h
}

pub(crate) fn smarts_total_hcount(mol: &Molecule, idx: AtomIdx) -> u8 {
    let explicit_h = mol
        .neighbors(idx)
        .filter(|(nb, _)| mol.atom(*nb).element.atomic_number() == 1)
        .count() as u8;
    let atom = mol.atom(idx);
    let bracket_h = if atom.wildcard {
        atom.hydrogen_count.unwrap_or(0)
    } else {
        implicit_hcount(mol, idx)
    };
    explicit_h + bracket_h
}

/// Total valence (bond order sum + implicit H) for Valence primitive.
pub(super) fn eval_valence(idx: AtomIdx, ctx: &EvalCtx<'_>, v: u8) -> bool {
    smarts_total_valence(ctx.mol, idx) == v
}

/// Daylight/RDKit total valence: bond orders of the Kekulé form plus all
/// hydrogens, so benzene carbon is `v4` and pyrrole nitrogen `v3`. When the
/// aromatic system cannot be kekulized, use RDKit-style aromatic valence.
pub(crate) fn total_valence(mol: &Molecule, idx: AtomIdx) -> u8 {
    total_valence_with(mol, idx, false)
}

/// [`total_valence`] as SMARTS `v` reads it (`Atom::getTotalValence`):
/// a dative bond counts for its acceptor only (`getValenceContrib`).
pub(crate) fn smarts_total_valence(mol: &Molecule, idx: AtomIdx) -> u8 {
    total_valence_with(mol, idx, true)
}

pub(super) fn total_valence_with(mol: &Molecule, idx: AtomIdx, dative_acceptor_only: bool) -> u8 {
    let has_aromatic = mol
        .neighbors(idx)
        .any(|(_, bid)| mol.bond(bid).order == BondOrder::Aromatic);
    let kekule = has_aromatic.then(|| {
        mol.derived(
            chematic_core::derived_cache::DerivedSlot::KekuleOrders,
            || chematic_core::kekulize(mol).ok(),
        )
    });
    if kekule.as_ref().is_some_and(|orders| orders.is_none()) {
        return aromatic_valence_without_kekule(mol, idx, dative_acceptor_only);
    }
    let bond_sum: u8 = mol
        .neighbors(idx)
        .map(|(_, bid)| {
            let order = mol.bond(bid).order;
            if dative_acceptor_only && order == BondOrder::Dative {
                return u8::from(mol.bond(bid).atom1 != idx);
            }
            let order = match (&kekule, order) {
                (Some(k), BondOrder::Aromatic) => k
                    .as_ref()
                    .as_ref()
                    .and_then(|map| map.get(&bid).copied())
                    .unwrap_or(order),
                _ => order,
            };
            bond_order_int(order)
        })
        .sum();
    bond_sum + implicit_hcount(mol, idx)
}

/// Compute aromatic valence in half-bond units when whole-molecule Kekulé
/// assignment fails. Explicit bracket H participates in RDKit's aromatic
/// allowed-valence adjustment; implicit H is added after that adjustment.
pub(super) fn aromatic_valence_without_kekule(
    mol: &Molecule,
    idx: AtomIdx,
    dative_acceptor_only: bool,
) -> u8 {
    let atom = mol.atom(idx);
    let total_h = u32::from(implicit_hcount(mol, idx));
    let explicit_h = u32::from(atom.hydrogen_count.unwrap_or(0)).min(total_h);
    let mut accum = explicit_h * 2;
    let mut minimum = accum;
    for (_, bid) in mol.neighbors(idx) {
        let bond = mol.bond(bid);
        let units = if dative_acceptor_only && bond.order == BondOrder::Dative {
            u32::from(bond.atom1 != idx) * 2
        } else if bond.order == BondOrder::Aromatic {
            3
        } else {
            u32::from(bond_order_int(bond.order)) * 2
        };
        accum += units;
        minimum += if bond.order == BondOrder::Aromatic {
            2
        } else {
            units
        };
    }
    let z = if atom.wildcard {
        0
    } else {
        atom.element.atomic_number()
    };
    let original_valences = crate::hybridization::rdkit_valence_list(z);
    let effective_z = if original_valences.is_some() {
        (i32::from(z) - i32::from(atom.charge)).clamp(0, 118) as u8
    } else {
        z
    };
    if atom.aromatic
        && let Some(valences) = crate::hybridization::rdkit_valence_list(effective_z)
        && let Some(&first) = valences.first()
        && first >= 0
        && accum > first as u32 * 2
    {
        let allowed = valences
            .iter()
            .copied()
            .take_while(|&v| v >= 0 && v as u32 * 2 <= accum)
            .last()
            .unwrap_or(first) as u32;
        if minimum <= allowed * 2 && accum <= allowed * 2 + 3 {
            accum = allowed * 2;
        }
    }
    (accum.div_ceil(2) + total_h.saturating_sub(explicit_h)).min(u32::from(u8::MAX)) as u8
}

/// Ring bond count: bonds where both endpoints share at least one SSSR ring.
pub(super) fn eval_ring_bond_count(idx: AtomIdx, ctx: &EvalCtx<'_>, x: u8) -> bool {
    let count = ctx
        .mol
        .neighbors(idx)
        .filter(|(nb, _)| {
            ctx.rings()
                .rings()
                .iter()
                .any(|ring| ring.contains(&idx) && ring.contains(nb))
        })
        .count() as u8;
    count == x
}

/// Inferred hybridization: aromatic→sp2, triple→sp, double→sp2, else→sp3.
/// RDKit's hybridization (`^n`), see [`crate::hybridization`].
pub(super) fn eval_hybridization(idx: AtomIdx, ctx: &EvalCtx<'_>, h: u8) -> bool {
    let lazy = ctx
        .hybridization_lazy
        .get_or_init(|| crate::hybridization::lazy_facts(ctx.mol));
    crate::hybridization::hybridization_from(ctx.mol, lazy, idx) == Some(h)
}

pub(super) fn eval_chirality(idx: AtomIdx, ctx: &EvalCtx<'_>, _kind: u8) -> bool {
    use chematic_core::Chirality;
    !ctx.config.use_chirality || ctx.mol.atom(idx).chirality != Chirality::None
}

// ---------------------------------------------------------------------------
// Bond query evaluation
// ---------------------------------------------------------------------------

pub(super) fn eval_bond_query(
    q: &BondQuery,
    order: BondOrder,
    a: AtomIdx,
    b: AtomIdx,
    forward: bool,
    ctx: &EvalCtx<'_>,
) -> bool {
    match q {
        BondQuery::Primitive(p) => eval_bond_primitive(p, order, a, b, forward, ctx),
        BondQuery::And(x, y) => {
            eval_bond_query(x, order, a, b, forward, ctx)
                && eval_bond_query(y, order, a, b, forward, ctx)
        }
        BondQuery::Or(x, y) => {
            eval_bond_query(x, order, a, b, forward, ctx)
                || eval_bond_query(y, order, a, b, forward, ctx)
        }
        BondQuery::Not(x) => !eval_bond_query(x, order, a, b, forward, ctx),
        // Unspecified bond (`CC` in SMARTS): Daylight/RDKit semantics are
        // "single or aromatic", not "any" — `C#C` or `N=N` must not match `CC`/`NN`.
        BondQuery::Any => matches!(
            order,
            BondOrder::Single
                | BondOrder::Up
                | BondOrder::Down
                | BondOrder::Aromatic
                | BondOrder::QuerySingleOrAromatic
        ),
    }
}

/// Convert a `BondOrder` to its integer contribution for valence-style sums.
///
/// Stereo bonds (Up/Down) are treated as single. Aromatic bonds are counted
/// as 1 (SMARTS valence convention).
pub(super) fn bond_order_int(order: BondOrder) -> u8 {
    match order {
        BondOrder::Zero => 0,
        BondOrder::Single
        | BondOrder::Up
        | BondOrder::Down
        | BondOrder::Aromatic
        | BondOrder::Dative
        | BondOrder::QueryAny
        | BondOrder::QuerySingleOrDouble
        | BondOrder::QuerySingleOrAromatic
        | BondOrder::QueryDoubleOrAromatic => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}

pub(super) fn eval_bond_primitive(
    p: &BondPrimitive,
    order: BondOrder,
    a: AtomIdx,
    b: AtomIdx,
    forward: bool,
    ctx: &EvalCtx<'_>,
) -> bool {
    eval_bond_order_primitive(p, order, forward).unwrap_or_else(|| {
        // `@`: a bond is a "ring bond" if both its endpoints share at least one
        // common ring. A dative bond never is: ring perception skips it
        // (as RDKit's does), even when both ends lie on other rings.
        order != BondOrder::Dative
            && ctx
                .rings()
                .rings()
                .iter()
                .any(|ring| ring.contains(&a) && ring.contains(&b))
    })
}
