use std::collections::HashSet;

use chematic_core::{AtomIdx, StereoGroup, StereoGroupKind};

use super::CxSmiles;

/// Bare digit token: continuation of a multi-value field split at a comma.
pub(super) fn is_digit_token(field: &str) -> bool {
    !field.is_empty() && field.trim().chars().all(|c| c.is_ascii_digit())
}

/// Install enhanced stereo groups, dropping atoms marked unknown by wavy bonds.
pub(super) fn apply_cx_stereo_groups(
    out: &mut CxSmiles,
    groups: Vec<(StereoGroupKind, Vec<AtomIdx>)>,
    unknown_centers: &HashSet<AtomIdx>,
) {
    let groups: Vec<StereoGroup> = groups
        .into_iter()
        .map(|(kind, mut atoms)| {
            atoms.retain(|atom| !unknown_centers.contains(atom));
            (kind, atoms)
        })
        .filter(|(_, atoms)| !atoms.is_empty())
        .map(|(kind, atoms)| StereoGroup::new(kind, atoms))
        .collect();
    if !groups.is_empty() {
        out.mol.set_stereo_groups(groups);
    }
}
