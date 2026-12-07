use super::*;

/// Decode RDKit CX atom-value blocks in input atom order.
/// Empty entries leave an atom's value unchanged across repeated blocks.
/// Invalid numeric entities or more values than atoms are rejected.
pub fn cx_atom_values(
    input: &str,
    atom_count: usize,
) -> Result<Option<Vec<Option<String>>>, &'static str> {
    let (_, Some(cx)) = split_cx(input) else {
        return Ok(None);
    };
    let mut values: Option<Vec<Option<String>>> = None;
    for field in split_cx_fields(cx) {
        let Some(body) = field
            .strip_prefix("$_AV:")
            .and_then(|s| s.strip_suffix('$'))
        else {
            continue;
        };
        let decoded = decode_value_list(body)?;
        if decoded.len() > atom_count {
            return Err("CX atom value count exceeds atom count");
        }
        let values = values.get_or_insert_with(|| vec![None; atom_count]);
        for (index, value) in decoded.into_iter().enumerate() {
            if !value.is_empty() {
                values[index] = Some(value);
            }
        }
    }
    Ok(values)
}

fn decode_value_list(body: &str) -> Result<Vec<String>, &'static str> {
    decode_cx_fragments(body, true, false)
}

/// Decode numeric CX entities and optionally split atom lists and legacy escapes.
pub(super) fn decode_cx_fragments(
    body: &str,
    split_atoms: bool,
    legacy_escape: bool,
) -> Result<Vec<String>, &'static str> {
    let mut values = vec![String::new()];
    let mut chars = body.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch == '\\' && legacy_escape {
            values
                .last_mut()
                .expect("list is nonempty")
                .push(chars.next().unwrap_or('\\'));
        } else if ch == ';' && split_atoms {
            values.push(String::new());
        } else if ch == '&' && chars.peek() == Some(&'#') {
            chars.next();
            let mut digits = String::new();
            let mut closed = false;
            for ch in chars.by_ref() {
                if ch == ';' {
                    closed = true;
                    break;
                }
                if !ch.is_ascii_digit() {
                    return Err("invalid CX atom value entity");
                }
                digits.push(ch);
            }
            let scalar = digits
                .parse::<u32>()
                .map_err(|_| "invalid CX atom value entity")?;
            let decoded = char::from_u32(scalar).ok_or("invalid CX atom value entity")?;
            if !closed || decoded == '\0' {
                return Err("invalid CX atom value entity");
            }
            values.last_mut().expect("list is nonempty").push(decoded);
        } else {
            values.last_mut().expect("list is nonempty").push(ch);
        }
    }
    Ok(values)
}

pub(super) fn encode_cx_atom_value(value: &str) -> String {
    let mut output = String::new();
    for ch in value.chars() {
        if matches!(ch, '&' | ';' | ',' | '$' | '|' | '\\' | '.' | ':') {
            output.push_str(&format!("&#{};", ch as u32));
        } else {
            output.push(ch);
        }
    }
    output
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn values_are_distinct_from_labels_and_round_trip_entities() {
        let input = "CO |$C1;O2$,$_AV:a&#59;b;x&#58;y$|";
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        let values = cx_atom_values(input, cx.mol.atom_count()).unwrap().unwrap();
        assert_eq!(values, [Some("a;b".into()), Some("x:y".into())]);
        assert_eq!(cx.atom_labels, [Some("C1".into()), Some("O2".into())]);
        let output =
            write_cxsmiles_with_atom_values(&cx, &origins, None, &[], Some(&values)).unwrap();
        assert_eq!(cx_atom_values(&output, 2).unwrap().unwrap(), values);
        assert_eq!(parse_cxsmiles(&output).unwrap().atom_labels, cx.atom_labels);
    }

    #[test]
    fn label_and_property_entities_preserve_atom_values() {
        let input = "CO |$a&#59;b;O$,atomProp:0.k&#46;ey.v&#58;al,$_AV:x;y$|";
        let (cx, origins) = parse_cxsmiles_with_wavy_origins(input).unwrap();
        assert_eq!(cx.atom_labels, [Some("a;b".into()), Some("O".into())]);
        assert_eq!(cx.atom_props[0].key, "k.ey");
        assert_eq!(cx.atom_props[0].value, "v:al");
        let values = cx_atom_values(input, 2).unwrap().unwrap();
        let output =
            write_cxsmiles_with_atom_values(&cx, &origins, None, &[], Some(&values)).unwrap();
        let parsed = parse_cxsmiles(&output).unwrap();
        assert_eq!(parsed.atom_labels, cx.atom_labels);
        assert_eq!(parsed.atom_props, cx.atom_props);
        assert_eq!(cx_atom_values(&output, 2).unwrap().unwrap(), values);
    }

    #[test]
    fn repeated_values_and_invalid_entities() {
        let values = cx_atom_values("CO |$_AV:a;b$,$_AV:c;$|", 2)
            .unwrap()
            .unwrap();
        assert_eq!(values, [Some("c".into()), Some("b".into())]);
        assert!(cx_atom_values("CO |$_AV:a;b;c$|", 2).is_err());
        assert!(cx_atom_values("C |$_AV:&#999999999;$|", 1).is_err());
        assert!(cx_atom_values("C |$_AV:&#0;$|", 1).is_err());
    }

    #[test]
    fn values_follow_atom_order_and_reject_conflicting_properties() {
        use chematic_core::{Atom, Element, MoleculeBuilder};
        let mut builder = MoleculeBuilder::new();
        let c = builder.add_atom(Atom::new(Element::C));
        let o = builder.add_atom(Atom::new(Element::O));
        let f = builder.add_atom(Atom::new(Element::F));
        let n = builder.add_atom(Atom::new(Element::N));
        builder.add_bond(c, n, BondOrder::Single).unwrap();
        builder.add_bond(c, f, BondOrder::Single).unwrap();
        builder.add_bond(c, o, BondOrder::Single).unwrap();
        let mut cx = CxSmiles::new(builder.build());
        let values = vec![Some("C".into()), Some("O".into()), None, Some("N".into())];
        let (_, order) = write_with_atom_order(&cx.mol);
        assert_ne!(order, vec![c, o, f, n]);
        let output = write_cxsmiles_with_atom_values(&cx, &[], None, &[], Some(&values)).unwrap();
        let after = cx_atom_values(&output, 4).unwrap().unwrap();
        for (i, atom) in order.iter().enumerate() {
            assert_eq!(after[i], values[atom.0 as usize]);
        }
        cx.atom_props.push(CxAtomProp {
            atom: c,
            key: "molFileValue".into(),
            value: "x".into(),
        });
        assert!(write_cxsmiles_with_atom_values(&cx, &[], None, &[], Some(&values)).is_err());
    }
}
