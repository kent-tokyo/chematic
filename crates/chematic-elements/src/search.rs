//! Periodic-table block classification and property filters.
use crate::{Element, group, period, properties};

/// Periodic-table block under the La/Ac group-3 layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Block {
    S,
    P,
    D,
    F,
}

/// Return the block in a table with La and Ac in group 3, Ce–Lu and
/// Th–Lr in the f block, and He in the s block. This is a layout convention;
/// it does not assign the orbital occupied by the last added electron.
pub fn block(element: Element) -> Block {
    let z = element.atomic_number();
    if (58..=71).contains(&z) || (90..=103).contains(&z) {
        return Block::F;
    }
    if z == 2 || matches!(group(element), Some(1 | 2)) {
        return Block::S;
    }
    if matches!(group(element), Some(13..=18)) {
        return Block::P;
    }
    Block::D
}

/// Optional exact filters. All specified conditions must match. Category is
/// the PubChem snapshot label, compared case-insensitively. Missing numeric
/// properties do not match a specified lower bound.
#[derive(Debug, Default, Clone, Copy)]
pub struct ElementFilter<'a> {
    pub period: Option<u8>,
    pub group: Option<u8>,
    pub block: Option<Block>,
    pub category: Option<&'a str>,
    pub min_electronegativity: Option<f64>,
}

/// Enumerate matching elements in atomic-number order. Invalid periods,
/// groups, and non-finite lower bounds match no elements.
pub fn search(filter: &ElementFilter<'_>) -> Vec<Element> {
    if filter.period.is_some_and(|v| !(1..=7).contains(&v))
        || filter.group.is_some_and(|v| !(1..=18).contains(&v))
        || filter.min_electronegativity.is_some_and(|v| !v.is_finite())
    {
        return Vec::new();
    }
    (1..=118)
        .filter_map(Element::from_atomic_number)
        .filter(|&element| {
            let p = properties(element);
            filter.period.is_none_or(|v| period(element) == v)
                && filter.group.is_none_or(|v| group(element) == Some(v))
                && filter.block.is_none_or(|v| block(element) == v)
                && filter
                    .category
                    .is_none_or(|v| p.category.eq_ignore_ascii_case(v))
                && filter
                    .min_electronegativity
                    .is_none_or(|v| p.electronegativity.is_some_and(|n| n >= v))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn layout_boundaries_are_explicit() {
        for (e, expected) in [
            (Element::H, Block::S),
            (Element::HE, Block::S),
            (Element::FE, Block::D),
            (Element::LA, Block::D),
            (Element::CE, Block::F),
            (Element::LU, Block::F),
            (Element::HF, Block::D),
            (Element::AC, Block::D),
            (Element::TH, Block::F),
            (Element::LR, Block::F),
            (Element::RF, Block::D),
            (Element::OG, Block::P),
        ] {
            assert_eq!(block(e), expected);
        }
        for e in (1..=118).filter_map(Element::from_atomic_number) {
            assert!(matches!(
                block(e),
                Block::S | Block::P | Block::D | Block::F
            ));
        }
    }
    #[test]
    fn combined_filters_handle_missing_and_invalid_values() {
        let halogens = search(&ElementFilter {
            group: Some(17),
            min_electronegativity: Some(3.0),
            ..Default::default()
        });
        assert_eq!(halogens, vec![Element::F, Element::CL]);
        assert_eq!(
            search(&ElementFilter {
                period: Some(2),
                block: Some(Block::P),
                ..Default::default()
            }),
            vec![
                Element::B,
                Element::C,
                Element::N,
                Element::O,
                Element::F,
                Element::NE
            ]
        );
        assert_eq!(
            search(&ElementFilter {
                category: Some("noble GAS"),
                period: Some(1),
                ..Default::default()
            }),
            vec![Element::HE]
        );
        assert!(
            search(&ElementFilter {
                min_electronegativity: Some(f64::NAN),
                ..Default::default()
            })
            .is_empty()
        );
        assert!(
            search(&ElementFilter {
                group: Some(19),
                ..Default::default()
            })
            .is_empty()
        );
        assert_eq!(search(&ElementFilter::default()).len(), 118);
    }
}
