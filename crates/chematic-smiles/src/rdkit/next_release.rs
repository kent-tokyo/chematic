//! Opt-in behaviour of the next RDKit release (2027.03, unreleased).
//!
//! The RDKit-compatible ports in this module track the latest RDKit release
//! (2026.09). RDKit's development branch has already merged behaviour
//! changes for 2027.03; [`RdkitRelease::Rdkit2027_03Preview`] applies them so
//! callers can adopt them before that release ships. Each change is pinned
//! to the RDKit source commit that introduced it:
//!
//! * `cleanupChirality` keeps tetrahedral tags on three-coordinate sp2
//!   sulfonium / selenonium centers (RDKit commit 96606885, RDKit PR 9950),
//!   so `C[s@+]1cccc1C` and `C[s@@+]1cccc1C` stay distinct.
//! * Canonical ranking orders a chiral ring neighbour's bonds by the current
//!   ranks when it compares ring-stereo parities (RDKit commit 8a0c3378,
//!   RDKit PR 9877), so canonical SMILES of ring stereo round-trip.
//!
//! The selection is scoped to one call: it never leaks into other calls or
//! threads.

use std::cell::Cell;

use chematic_core::Molecule;

use crate::rdkit::{RdkitSmilesError, RdkitSmilesParams};

/// Which RDKit release an RDKit-compatible port reproduces.
#[non_exhaustive]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Hash)]
pub enum RdkitRelease {
    /// The latest RDKit release (2026.09), the default of every
    /// `rdkit_*` function.
    #[default]
    Rdkit2026_09,
    /// RDKit's development branch ahead of 2027.03 (source commit
    /// 96606885). Its behaviour may still change before the release.
    Rdkit2027_03Preview,
}

thread_local! {
    static ACTIVE: Cell<RdkitRelease> = const { Cell::new(RdkitRelease::Rdkit2026_09) };
}

/// The release the current call reproduces.
pub(crate) fn active_release() -> RdkitRelease {
    ACTIVE.with(Cell::get)
}

/// Whether the current call reproduces RDKit 2027.03 behaviour.
pub(crate) fn rdkit_2027_03() -> bool {
    active_release() == RdkitRelease::Rdkit2027_03Preview
}

struct Restore(RdkitRelease);

impl Drop for Restore {
    fn drop(&mut self) {
        ACTIVE.with(|cell| cell.set(self.0));
    }
}

/// Run `f` reproducing `release`, restoring the previous selection
/// afterwards (also when `f` panics).
pub fn with_rdkit_release<T>(release: RdkitRelease, f: impl FnOnce() -> T) -> T {
    let _restore = Restore(ACTIVE.with(|cell| cell.replace(release)));
    let next = release == RdkitRelease::Rdkit2027_03Preview;
    chematic_perception::with_rdkit_ring_stereo_current_ranks(next, f)
}

/// [`rdkit_smiles`](crate::rdkit::rdkit_smiles) as `release` writes it.
///
/// ```
/// use chematic_smiles::rdkit::{RdkitRelease, RdkitSmilesParams, rdkit_smiles_for_release};
/// let mol = chematic_smiles::parse("C[s@+]1cccc1C").unwrap();
/// let params = RdkitSmilesParams::default();
/// let current = rdkit_smiles_for_release(&mol, &params, RdkitRelease::Rdkit2026_09).unwrap();
/// let next = rdkit_smiles_for_release(&mol, &params, RdkitRelease::Rdkit2027_03Preview).unwrap();
/// assert_eq!(current, "Cc1ccc[s+]1C");
/// assert!(next.contains("[s@") );
/// ```
pub fn rdkit_smiles_for_release(
    mol: &Molecule,
    params: &RdkitSmilesParams,
    release: RdkitRelease,
) -> Result<String, RdkitSmilesError> {
    with_rdkit_release(release, || crate::rdkit::rdkit_smiles(mol, params))
}

/// [`rdkit_canonical_smiles`](crate::rdkit::rdkit_canonical_smiles) as `release`
/// writes it.
pub fn rdkit_canonical_smiles_for_release(
    mol: &Molecule,
    release: RdkitRelease,
) -> Result<String, RdkitSmilesError> {
    rdkit_smiles_for_release(mol, &RdkitSmilesParams::default(), release)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn next(smiles: &str) -> String {
        let mol = crate::parse(smiles).unwrap();
        rdkit_canonical_smiles_for_release(&mol, RdkitRelease::Rdkit2027_03Preview).unwrap()
    }

    fn current(smiles: &str) -> String {
        let mol = crate::parse(smiles).unwrap();
        crate::rdkit::rdkit_canonical_smiles(&mol).unwrap()
    }

    #[test]
    fn default_release_is_unchanged() {
        assert_eq!(active_release(), RdkitRelease::Rdkit2026_09);
        assert_eq!(current("C[s@+]1cccc1C"), "Cc1ccc[s+]1C");
        assert_eq!(current("C[se@+]1cccc1C"), "Cc1ccc[se+]1C");
    }

    // RDKit catch_chirality.cpp, "Github #9848" (RDKit PR 9950).
    #[test]
    fn sp2_sulfonium_and_selenonium_keep_their_tags() {
        for (cw, ccw) in [
            ("C[s@+]1cccc1C", "C[s@@+]1cccc1C"),
            ("C[se@+]1cccc1C", "C[se@@+]1cccc1C"),
        ] {
            let (a, b) = (next(cw), next(ccw));
            assert_ne!(a, b);
            assert!(a.contains('@') && b.contains('@'), "{a} {b}");
            // SMILES round trip.
            assert_eq!(next(&a), a);
            assert_eq!(next(&b), b);
        }
        // Symmetric neighbours: not a stereocenter.
        assert_eq!(next("C[s@+]1cccc1"), "C[s+]1cccc1");
        // sp2 carbon still loses an invalid tag.
        assert!(!next("C[C@](F)=C").contains('@'));
        // The selection does not leak out of the call.
        assert_eq!(active_release(), RdkitRelease::Rdkit2026_09);
    }

    #[test]
    fn selection_is_restored_after_panic() {
        let result = std::panic::catch_unwind(|| {
            with_rdkit_release(RdkitRelease::Rdkit2027_03Preview, || panic!("boom"))
        });
        assert!(result.is_err());
        assert_eq!(active_release(), RdkitRelease::Rdkit2026_09);
    }
}

#[cfg(test)]
mod ring_stereo_tests {
    use super::*;

    fn canon(smiles: &str, release: RdkitRelease) -> String {
        let mol = crate::parse(smiles).unwrap();
        rdkit_canonical_smiles_for_release(&mol, release).unwrap()
    }

    // RDKit catch_canon.cpp, Github #7759 cases that RDKit PR 9877 makes
    // round-trip stable.
    const CASES: &[&str] = &[
        "[CH]1C[C@H]2C[C@H](C2)[C@]12CC2",
        "[CH]1O[C@H]2C[C@H](C2)[C@]12CC2",
        "[CH]1O[C@H]2CN(C2)[C@]12CC2",
        "[CH]1[C@H]2C[C@H](C2)[C@]12CCC2",
        "[CH]1[C@H]2C[C@H](C2)[C@@]12COC2",
        "O=C1[C]2C[C@H](C2)[C@@]12CC2",
        "O=C1[C@H]2C[C](C2)[C@@]12CC2",
        "[O][C@]12C[C@H](C1)[C@@]1(CC1)C2",
        "[CH2][C@]12C[C@H](C1)[C@]1(CC1)C2",
        "[CH2][C@]12C[C@H](C1)[C@@]1(CC1)O2",
        "[CH2][C@]1(C)[C@H]2[C@@H]3[C@@H](C)[C@H]2[C@@H]31",
        "[CH2][C@]1(C)[C@H]2[C@@H]3[C@H](O)[C@H]2[C@@H]31",
        "C[C@H]1[C@@H]2[C@@H]3[C@H]1[C@H]2[C@@]31[CH]C1",
        "O[C@H]1[C@@H]2[C@@H]3[C@H]1[C@H]2[C@@]31[CH]C1",
        "[O][C@H]1[C@@H]2[C@@H]3[C@H]1[C@H]2[C@]31CN1",
    ];

    #[test]
    fn github_7759_cases_round_trip_with_the_preview() {
        let mut unstable_current = 0;
        for &smiles in CASES {
            let next = canon(smiles, RdkitRelease::Rdkit2027_03Preview);
            let again = canon(&next, RdkitRelease::Rdkit2027_03Preview);
            assert_eq!(again, next, "{smiles}");
            let cur = canon(smiles, RdkitRelease::Rdkit2026_09);
            if canon(&cur, RdkitRelease::Rdkit2026_09) != cur {
                unstable_current += 1;
            }
        }
        eprintln!("2026.09 unstable: {unstable_current}/{}", CASES.len());
    }
}
