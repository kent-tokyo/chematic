use crate::ClassificationState;

/// Conservative normalization of a published category string. Unknown syntax
/// survives as Unrecognized instead of becoming "not classified".
pub fn normalize(raw: &str) -> (ClassificationState, Vec<String>) {
    let value: String = raw
        .trim()
        .chars()
        .map(|c| {
            if ('０'..='９').contains(&c) {
                char::from_u32(c as u32 - 0xFEE0).unwrap_or(c)
            } else {
                c
            }
        })
        .collect();
    let state = match value.as_str() {
        "" | "-" => ClassificationState::NotProvided,
        "分類できない" => ClassificationState::InsufficientData,
        "区分に該当しない（分類対象外）" | "分類対象外" => {
            ClassificationState::OutOfScope
        }
        "区分に該当しない" | "区分外" => ClassificationState::NotClassified,
        _ => ClassificationState::Unrecognized,
    };
    if state != ClassificationState::Unrecognized {
        return (state, Vec::new());
    }
    let category_prefix = value
        .strip_prefix("区分")
        .and_then(|s| s.chars().next())
        .is_some_and(|n| matches!(n, '1'..='5'));
    let mut categories = Vec::new();
    for (i, _) in value.match_indices("区分") {
        let rest = &value[i + "区分".len()..];
        let mut chars = rest.chars();
        if let Some(n @ '1'..='5') = chars.next() {
            let mut category = n.to_string();
            let next = match chars.next() {
                Some(letter @ ('A'..='C')) => {
                    category.push(letter);
                    chars.next()
                }
                Some('0'..='9') => continue,
                other => other,
            };
            if next.is_some_and(|c| c.is_ascii_alphanumeric() || c == '.') {
                continue;
            }
            if !categories.contains(&category) {
                categories.push(category);
            }
        }
    }
    let named_categories = [
        "タイプA",
        "タイプB",
        "タイプC",
        "タイプD",
        "タイプE",
        "タイプF",
        "タイプG",
        "圧縮ガス",
        "液化ガス",
        "低圧液化ガス",
        "高圧液化ガス",
        "深冷液化ガス",
        "溶解ガス",
        "化学的に不安定なガスA",
        "化学的に不安定なガスB",
        "不安定爆発物",
        "等級1.1",
        "等級1.2",
        "等級1.3",
        "等級1.4",
        "等級1.5",
        "等級1.6",
        "授乳に対するまたは授乳を介した影響に関する追加区分",
    ];
    if (category_prefix && !categories.is_empty()) || named_categories.contains(&value.as_str()) {
        if categories.is_empty() {
            categories.push(value);
        }
        (ClassificationState::Classified, categories)
    } else {
        (ClassificationState::Unrecognized, Vec::new())
    }
}
