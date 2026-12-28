use crate::MatchKind;

/// Folds width, case, spaces and hyphens so that the same wording compares equal.
pub(crate) fn fold(text: &str) -> String {
    text.chars()
        .map(|c| match c {
            '\u{ff01}'..='\u{ff5e}' => char::from_u32(c as u32 - 0xfee0).unwrap_or(c),
            _ => c,
        })
        .filter(|c| !c.is_whitespace() && !matches!(c, '-' | '‐' | '―' | '−'))
        .flat_map(char::to_lowercase)
        .collect()
}

/// The whole description and, when it is a name followed only by its synonym
/// ("塩化水素（塩酸）"), each of the two.
fn variants(description: &str) -> Vec<String> {
    // Statistical lines are numbered "1 ...", "2 ...".
    let text = match description.split_once(' ') {
        Some((n, rest)) if !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) => rest,
        _ => description,
    };
    let folded = fold(text);
    let synonym = folded
        .strip_suffix(')')
        .and_then(|s| s.split_once('('))
        .filter(|(head, inner)| !head.is_empty() && !inner.contains(['(', ')']))
        .map(|(head, inner)| [head.to_owned(), inner.to_owned()]);
    let mut result: Vec<String> = synonym.into_iter().flatten().collect();
    result.push(folded);
    result
}

/// `query` must already be folded.
pub(crate) fn rank(query: &str, description: &str) -> Option<MatchKind> {
    let variants = variants(description);
    if variants.iter().any(|v| v == query) {
        Some(MatchKind::Exact)
    } else if variants.iter().any(|v| v.starts_with(query)) {
        Some(MatchKind::Prefix)
    } else {
        variants
            .iter()
            .any(|v| v.contains(query))
            .then_some(MatchKind::Contains)
    }
}
