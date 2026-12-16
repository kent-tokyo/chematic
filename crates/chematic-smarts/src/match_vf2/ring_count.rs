//! Ring counts behind `[R<n>]`.
//!
//! RDKit 2026.09 counts `[R<n>]` over its ring list, which is the set of
//! relevant cycles (the union of all minimum cycle bases), not one SSSR. The
//! two agree on most molecules; they differ where a ring has several
//! equally small alternatives, e.g. a macrocycle bridging two fused
//! systems, where an SSSR keeps one alternative and RDKit counts all.
//! `[R0]` and plain `[R]` / `[!R]` only ask about ring membership, which is the
//! same under both lists, so they keep the cheaper SSSR path.

use chematic_core::AtomIdx;

use super::EvalCtx;

/// Relevant-cycle enumeration cap. Past it (cage-like graphs with a huge
/// number of equivalent cycles) the count falls back to the SSSR.
const MAX_RELEVANT_CYCLES: usize = 4096;

impl EvalCtx<'_> {
    /// Number of rings containing `idx`, for `[R<n>]`.
    pub(super) fn ring_count(&self, idx: AtomIdx) -> u8 {
        let counts = self.ring_counts.get_or_init(|| {
            match chematic_perception::relevant_cycle_counts(self.mol, MAX_RELEVANT_CYCLES) {
                Ok(counts) => counts.into_iter().map(saturate).collect(),
                Err(_) => {
                    let mut counts = vec![0u8; self.mol.atom_count()];
                    for ring in self.rings().rings() {
                        for atom in ring {
                            let slot = &mut counts[atom.0 as usize];
                            *slot = slot.saturating_add(1);
                        }
                    }
                    counts
                }
            }
        });
        counts.get(idx.0 as usize).copied().unwrap_or(0)
    }
}

fn saturate(count: usize) -> u8 {
    u8::try_from(count).unwrap_or(u8::MAX)
}
