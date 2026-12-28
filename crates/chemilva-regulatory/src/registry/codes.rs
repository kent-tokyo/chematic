use super::{Law, Positions};
use std::collections::HashMap;
pub(super) type CodeIndex = HashMap<(Law, String, String), Positions>;
/// Search namespaces are specific identifiers, not arbitrary source flags.
pub(super) const NAMESPACES: &[&str] = &[
    "ec_number",
    "index_number",
    "ke_number",
    "inventory_id",
    "accession_number",
    "pmn_number",
    "serial_number",
    "entry_number",
];
pub(super) fn index(
    codes: &std::collections::BTreeMap<String, String>,
    law: Law,
    position: (usize, usize),
    out: &mut CodeIndex,
) {
    for (key, value) in codes {
        if !NAMESPACES.contains(&key.as_str()) {
            continue;
        }
        let mut values: Vec<_> = value
            .split('|')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .collect();
        values.sort_unstable();
        values.dedup();
        for v in values {
            out.entry((law, key.clone(), v.into()))
                .or_default()
                .push(position);
        }
    }
}
