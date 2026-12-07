use super::{atom_values, split_cx, split_cx_fields, split_unescaped, splitn_unescaped};

/// Validate CX labels, atom-property entries and radical atom indices.
/// Call this alongside the checks for other supported CX field classes.
pub fn cx_validate_atom_metadata(input: &str, atom_count: usize) -> Result<(), &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(());
    };
    let mut radicals = vec![false; atom_count];
    for field in split_cx_fields(cx) {
        if field.starts_with('$') && field.ends_with('$') && !field.starts_with("$_AV:") {
            let labels = atom_values::decode_cx_fragments(&field[1..field.len() - 1], true, true)
                .map_err(|_| "invalid CX label entity")?;
            if labels.len() > atom_count {
                return Err("CX label count exceeds atom count");
            }
        } else if let Some(props) = field.strip_prefix("atomProp:") {
            for prop in split_unescaped(props, ':') {
                let parts = splitn_unescaped(prop, '.', 3);
                if parts.len() != 3 || parts[1].is_empty() {
                    return Err("invalid CX atom property");
                }
                let index = parts[0]
                    .parse::<usize>()
                    .map_err(|_| "invalid CX atom property index")?;
                if index >= atom_count {
                    return Err("invalid CX atom property index");
                }
                for value in &parts[1..] {
                    atom_values::decode_cx_fragments(value, false, true)
                        .map_err(|_| "invalid CX atom property entity")?;
                }
            }
        } else if let Some(radical) = field.strip_prefix('^') {
            let (_, atom) = radical.split_once(':').ok_or("invalid CX radical")?;
            let index = atom
                .parse::<usize>()
                .map_err(|_| "invalid CX radical atom")?;
            if index >= atom_count || radicals[index] {
                return Err("duplicate or invalid CX radical atom");
            }
            radicals[index] = true;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refuses_discarded_or_invalid_atom_metadata() {
        for s in [
            "CO |$a;b;c$|",
            "CO |$a&#999999999;;O$|",
            "CO |atomProp:2.key.value|",
            "CO |atomProp:0.key|",
            "CO |atomProp:0..v|",
            "CO |atomProp:0.k.&#0;|",
            "CO |^1:2|",
            "CO |^1:0,^2:0|",
        ] {
            assert!(cx_validate_atom_metadata(s, 2).is_err(), "{s}");
        }
    }

    #[test]
    fn accepts_numeric_entities_and_separate_atom_values() {
        for s in [
            "CO |$a&#59;b;O$,atomProp:0.k&#46;ey.v&#58;al,$_AV:x;y$,^1:1|",
            "CO |$;O$,atomProp:0.key.value:1.key.other|",
        ] {
            assert!(cx_validate_atom_metadata(s, 2).is_ok(), "{s}");
        }
    }
}
