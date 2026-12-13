//! Element symbols as CTfile writers spell them, read the way RDKit reads them.

use chematic_core::Element;

/// The element of an atom-block symbol: the exact symbol, `D` and `T` for
/// hydrogen, or a symbol in the wrong letter case (`BR`, `cl`), as RDKit's
/// MOL reader accepts them.
pub(crate) fn lenient_element(symbol: &str) -> Option<Element> {
    if let Some(element) = Element::from_symbol(symbol) {
        return Some(element);
    }
    if hydrogen_isotope(symbol).is_some() {
        return Some(Element::H);
    }
    let mut chars = symbol.chars();
    let first = chars.next()?;
    if !first.is_ascii_alphabetic() || !chars.clone().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    let normalized: String = std::iter::once(first.to_ascii_uppercase())
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&normalized)
}

pub(crate) fn leading_label_element(label: &str) -> Option<Element> {
    let letters: String = label
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect();
    let mut chars = letters.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    Element::from_symbol(&symbol)
}

/// The mass number a `D` (2) or `T` (3) symbol stands for.
pub(crate) fn hydrogen_isotope(symbol: &str) -> Option<u16> {
    match symbol {
        "D" => Some(2),
        "T" => Some(3),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_symbols_rdkit_reads() {
        assert_eq!(lenient_element("BR"), Some(Element::BR));
        assert_eq!(lenient_element("cl"), Some(Element::CL));
        assert_eq!(lenient_element("D"), Some(Element::H));
        assert_eq!(lenient_element("T"), Some(Element::H));
        assert_eq!(lenient_element("L"), None);
        assert_eq!(lenient_element("C,N"), None);
        assert_eq!(hydrogen_isotope("T"), Some(3));
    }
}
