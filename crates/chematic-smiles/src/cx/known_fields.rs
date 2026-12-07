use super::{is_atom_bond_pair, split_cx, split_cx_fields, stereo_group_field, wedge_field};

/// Refuse CX fields that the checked normalizer cannot represent.
/// This only checks field names and continuations; callers must also validate
/// coordinates, indices, groups and other supported field contents.
pub fn cx_validate_known_fields(input: &str) -> Result<(), &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(());
    };
    let mut text = cx.trim_start();
    if let Some(body) = text.strip_prefix('(') {
        let end = body.find(')').ok_or("unterminated CX coordinates")?;
        text = &body[end + 1..];
        if !text.is_empty() {
            text = text
                .strip_prefix(',')
                .ok_or("invalid CX coordinate separator")?;
        }
    }
    let mut continuation = None;
    for field in split_cx_fields(text) {
        if field.is_empty() {
            continue;
        }
        if wedge_field(&field).is_some() || field.starts_with("C:") {
            continuation = Some('p');
        } else if stereo_group_field(&field).is_some() {
            continuation = Some('n');
        } else if field.starts_with("w:") {
            continuation = Some('w');
        } else if field.starts_with("Z:") {
            continuation = Some('n');
        } else if field.starts_with('$') && field.ends_with('$')
            || field.starts_with("atomProp:")
            || is_radical_field(&field)
        {
            continuation = None;
        } else if continuation == Some('p') && is_atom_bond_pair(&field)
            || continuation == Some('w') && (is_atom_bond_pair(&field) || digits(&field))
            || continuation == Some('n') && digits(&field)
        {
            continue;
        } else {
            return Err("unsupported or unrecognized CX field");
        }
    }
    Ok(())
}

fn is_radical_field(text: &str) -> bool {
    text.strip_prefix('^')
        .and_then(|rest| rest.split_once(':'))
        .is_some_and(|(class, atom)| {
            matches!(class, "1" | "2" | "3" | "4" | "5" | "6" | "7") && digits(atom)
        })
}

fn digits(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_unknown_fields_and_unhandled_radical_continuations() {
        for s in [
            "CC |Sg:n:0,1:foo|",
            "CC |$a;b$,m:0:1|",
            "CC |^1:0,1|",
            "CC |4|",
            "CC |^9:0|",
        ] {
            assert!(cx_validate_known_fields(s).is_err(), "{s}");
        }
    }

    #[test]
    fn accepts_supported_fields_and_coordinates() {
        for s in [
            "CC",
            "CC |(0,0,0;1,0,0),$a;b$,$_AV:x;y$|",
            "CC |w:0.0,wU:1.0|",
            "CC |^1:0,atomProp:0.k.v|",
            "C[C@H](O)[C@H](F)Cl |&1:1,3|",
        ] {
            assert!(cx_validate_known_fields(s).is_ok(), "{s}");
        }
    }
}
