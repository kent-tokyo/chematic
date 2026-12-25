//! Reading atomic-number primitives and product query atoms.

use super::*;

/// Expand simple atomic-number SMARTS atoms into SMILES-compatible variants.
///
/// Reaction application uses the SMILES parser for template construction, while
/// the SMARTS parser already accepts query atoms such as `[#7:2]`. This helper
/// is the explicit compatibility boundary between those representations. The
/// atom map is retained verbatim and the returned order is deterministic.
///
/// The supported forms are `[#number]`, `[#number:map]`, and the common
/// explicit-hydrogen forms `[#number;H<n>]` / `[#number;H<n>:map]` (one digit).
/// Any other reactant-side primitive (`[#6;X4:1]`) is left in place for the
/// SMARTS template parser; on the product side it is an explicit error rather
/// than a silent change of semantics.
///
/// Reactant-side atoms (every part before the last `>`) are queries: each
/// primitive expands to its aliphatic form and, where chemically valid, its
/// aromatic form (`[#7:2]` becomes `[N:2]` and `[n:2]`), and the variants
/// enumerate every combination. A string without `>` is treated as a
/// reactant-side pattern.
///
/// Product-side atoms (the last part) are literals, not queries (issue #679):
///
/// * an unmapped primitive becomes one aliphatic atom with implicit
///   hydrogens — organic-subset symbols are written bare (`[#6](=[#8])[#6]`
///   becomes `C(=O)C`), others in brackets (`[#14]` becomes `[Si]`), and
///   `;H1` keeps its explicit hydrogen (`[#6;H1]` becomes `[CH]`);
/// * a mapped primitive keeps the aromaticity of the matched reactant atom:
///   when the reactant side spells the same map as an atomic-number primitive
///   the two share one choice per variant (`[#7:1]>>[#7:1]C` becomes
///   `[N:1]>>[N:1]C` and `[n:1]>>[n:1]C`); otherwise it follows the case of
///   the reactant-side atom with that map, or is aliphatic when there is none.
pub fn expand_atomic_number_primitives(s: &str) -> Result<Vec<String>, RxnError> {
    let s = &normalize_product_query_atoms(s)?;
    expand_atomic_number_primitives_normalized(s, false)
}

/// [`expand_atomic_number_primitives`] for the RDKit 2026.03.6 profile: no
/// enumeration. The reactant primitives stay SMARTS (`[#6:1]` matches
/// aliphatic and aromatic carbon) and a product primitive is aliphatic, as
/// in RDKit, whose product atom takes the template's aromaticity and whose
/// sanitize then perceives aromaticity again (`[#6:1]1[#6:2]…[#6:6]1>>…O`
/// on benzene gives RDKit's cyclohexanol).
pub(crate) fn expand_atomic_number_primitives_rdkit(s: &str) -> Result<Vec<String>, RxnError> {
    let s = &normalize_product_query_atoms_reading(s, true)?;
    expand_atomic_number_primitives_normalized(s, true)
}

pub fn normalize_product_query_atoms(s: &str) -> Result<String, RxnError> {
    normalize_product_query_atoms_reading(s, false)
}

/// [`normalize_product_query_atoms`]; with `rdkit_reading`, an `a`/`A`
/// primitive beside no element symbol is query-only, as RDKit builds a
/// `[#6;a:1]` product atom aliphatic (only an aromatic symbol, `[c:1]`, makes
/// it aromatic).
pub(crate) fn normalize_product_query_atoms_reading(
    s: &str,
    rdkit_reading: bool,
) -> Result<String, RxnError> {
    // Product side = text after the last top-level `>` (none: nothing to do).
    let Some(product_start) = reaction_separators(s).last().map(|i| i + 1) else {
        return Ok(s.to_string());
    };
    let mut out = String::with_capacity(s.len());
    out.push_str(&s[..product_start]);
    let mut rest = &s[product_start..];
    while let Some(open) = rest.find('[') {
        out.push_str(&rest[..open]);
        // The matching `]`, skipping brackets nested in a recursive `$()`.
        let mut depth = 0usize;
        let mut close = None;
        for (i, b) in rest[open..].bytes().enumerate() {
            match b {
                b'[' => depth += 1,
                b']' => {
                    depth -= 1;
                    if depth == 0 {
                        close = Some(open + i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(close) = close else {
            out.push_str(&rest[open..]);
            return Ok(out);
        };
        let atom = &rest[open..=close];
        rest = &rest[close + 1..];
        out.push_str(&product_atom_spec(atom, rdkit_reading)?);
    }
    out.push_str(rest);
    Ok(out)
}

#[derive(Default)]
pub(super) struct ProductAtomFields {
    symbol: Option<String>,
    atomic_number: Option<u8>,
    aromatic: Option<bool>,
    isotope: Option<u16>,
    chirality: Option<u8>,
    hcount: Option<u8>,
    charge: Option<i8>,
}

pub(super) fn product_query_conjuncts<'q>(
    query: &'q chematic_smarts::AtomQuery,
    out: &mut Vec<&'q chematic_smarts::AtomQuery>,
) {
    match query {
        chematic_smarts::AtomQuery::And(left, right) => {
            product_query_conjuncts(left, out);
            product_query_conjuncts(right, out);
        }
        other => out.push(other),
    }
}

pub(super) fn set_product_field<T: PartialEq>(slot: &mut Option<T>, value: T) -> bool {
    let conflict = slot.as_ref().is_some_and(|current| *current != value);
    *slot = Some(value);
    conflict
}

pub(super) fn first_product_primitive<T: Copy>(
    query: &chematic_smarts::AtomQuery,
    pick: &impl Fn(&chematic_smarts::AtomPrimitive) -> Option<T>,
) -> Option<T> {
    use chematic_smarts::AtomQuery;
    match query {
        AtomQuery::Primitive(primitive) => pick(primitive),
        AtomQuery::And(left, right) | AtomQuery::Or(left, right) => {
            first_product_primitive(left, pick).or_else(|| first_product_primitive(right, pick))
        }
        AtomQuery::Not(_) => None,
    }
}

impl ProductAtomFields {
    fn from_query(query: &chematic_smarts::AtomQuery) -> Option<Self> {
        use chematic_smarts::{AtomPrimitive, AtomQuery};

        let mut fields = Self::default();
        let mut parts = Vec::new();
        product_query_conjuncts(query, &mut parts);
        let mut conflict = false;
        for part in parts {
            let AtomQuery::Primitive(primitive) = part else {
                continue;
            };
            conflict |= match primitive {
                AtomPrimitive::Symbol(value) => {
                    set_product_field(&mut fields.symbol, value.clone())
                }
                AtomPrimitive::AtomicNum(value) => {
                    set_product_field(&mut fields.atomic_number, *value)
                }
                AtomPrimitive::Aromatic(value) => set_product_field(&mut fields.aromatic, *value),
                AtomPrimitive::Isotope(value) => set_product_field(&mut fields.isotope, *value),
                AtomPrimitive::Chirality(value) => set_product_field(&mut fields.chirality, *value),
                AtomPrimitive::HCount(value) => set_product_field(&mut fields.hcount, *value),
                AtomPrimitive::Charge(value) => set_product_field(&mut fields.charge, *value),
                _ => false,
            };
        }
        (!conflict).then_some(fields)
    }

    fn fill_alternative_defaults(&mut self, query: &chematic_smarts::AtomQuery) {
        use chematic_smarts::AtomPrimitive;
        if self.hcount.is_none() {
            self.hcount = first_product_primitive(query, &|primitive| match primitive {
                AtomPrimitive::HCount(value) => Some(*value),
                _ => None,
            });
        }
        if self.charge.is_none() {
            self.charge = first_product_primitive(query, &|primitive| match primitive {
                AtomPrimitive::Charge(value) => Some(*value),
                _ => None,
            });
        }
    }

    fn element(&self) -> Option<Option<chematic_core::Element>> {
        match (&self.symbol, self.atomic_number) {
            (Some(symbol), atomic_number) => {
                let element = chematic_core::Element::from_symbol(symbol)?;
                if atomic_number.is_some_and(|number| number != element.atomic_number()) {
                    return None;
                }
                Some(Some(element))
            }
            (None, Some(number)) => Some(Some(chematic_core::Element::from_atomic_number(number)?)),
            (None, None) => Some(None),
        }
    }
}

pub(super) fn atomic_number_product_spec(
    fields: &ProductAtomFields,
    element: Option<chematic_core::Element>,
    atom_map: Option<u16>,
) -> Option<String> {
    let element = element?;
    if fields.symbol.is_some()
        || fields.aromatic.is_some()
        || fields.isotope.is_some()
        || fields.chirality.is_some()
        || fields.hcount.is_some_and(|h| h > 9)
        || fields
            .charge
            .is_some_and(|charge| !(-9..=9).contains(&charge))
    {
        return None;
    }

    let mut spec = format!("[#{}", element.atomic_number());
    if let Some(hcount) = fields.hcount {
        spec.push_str(&format!(";H{hcount}"));
    }
    match fields.charge {
        Some(charge) if charge >= 0 => spec.push_str(&format!(";+{charge}")),
        Some(charge) => spec.push_str(&format!(";-{}", -i16::from(charge))),
        None => {}
    }
    if let Some(atom_map) = atom_map {
        spec.push_str(&format!(":{atom_map}"));
    }
    spec.push(']');
    Some(spec)
}

pub(super) fn render_product_atom_spec(
    fields: &ProductAtomFields,
    element: Option<chematic_core::Element>,
    atom_map: Option<u16>,
    rdkit_reading: bool,
) -> Option<String> {
    let mut spec = String::from("[");
    if let Some(isotope) = fields.isotope {
        spec.push_str(&isotope.to_string());
    }
    match element {
        Some(element) if fields.aromatic == Some(true) => {
            spec.push_str(&element.symbol().to_ascii_lowercase());
        }
        Some(element) => spec.push_str(element.symbol()),
        None if atom_map.is_some() && fields.chirality.is_none() => spec.push('*'),
        None if rdkit_reading && fields.chirality.is_none() => spec.push('*'),
        None => return None,
    }
    match fields.chirality {
        Some(1) => spec.push('@'),
        Some(2) => spec.push_str("@@"),
        _ => {}
    }
    if let Some(hcount) = fields.hcount {
        spec.push_str(&format!("H{hcount}"));
    }
    match fields.charge {
        Some(0) => spec.push_str("+0"),
        Some(charge) if charge > 0 => spec.push_str(&format!("+{charge}")),
        Some(charge) => spec.push_str(&format!("-{}", -i16::from(charge))),
        None => {}
    }
    if let Some(atom_map) = atom_map {
        spec.push_str(&format!(":{atom_map}"));
    }
    spec.push(']');
    Some(spec)
}

/// One product bracket atom rewritten per [`normalize_product_query_atoms`].
pub(super) fn product_atom_spec(atom: &str, rdkit_reading: bool) -> Result<String, RxnError> {
    // SMILES-valid atoms are already specifications.
    if chematic_smiles::parse_template(atom).is_ok() {
        return Ok(atom.to_string());
    }
    let unsupported = || RxnError::UnsupportedProductPrimitive {
        primitive: atom.to_string(),
    };
    let query = chematic_smarts::parse_smarts(atom).map_err(|_| unsupported())?;
    if query.atoms.len() != 1 {
        return Err(unsupported());
    }
    let product_atom = &query.atoms[0];
    let mut fields = ProductAtomFields::from_query(&product_atom.query).ok_or_else(unsupported)?;
    if rdkit_reading && fields.symbol.is_none() {
        fields.aromatic = None;
    }
    // An H count or charge spelled only inside a list of alternatives
    // (`[N;X3H1+0,X4H2+:1]`): RDKit applies the first one written, with a
    // warning; elements in such a list name no single element and stay
    // unapplied.
    fields.fill_alternative_defaults(&product_atom.query);
    let element = fields.element().ok_or_else(unsupported)?;

    // An atomic-number atom with unspelled aromaticity and nothing but an H
    // count, a charge and a map stays `[#n(;Hh)(;±c)(:m)]`, so the
    // atomic-number expansion picks its spelling from the reactant side (#679).
    if let Some(spec) = atomic_number_product_spec(&fields, element, product_atom.atom_map) {
        return Ok(spec);
    }
    render_product_atom_spec(&fields, element, product_atom.atom_map, rdkit_reading)
        .ok_or_else(unsupported)
}

/// One `[#n…]` bracket atom split into its parts.
pub(super) struct NumberPrimitive<'a> {
    number_text: &'a str,
    hydrogen_count: Option<u8>,
    charge: Option<i8>,
    /// `:n`, or empty.
    map_suffix: &'a str,
    /// Nothing besides an H count, a charge and a map.
    simple_suffix: bool,
}

/// Read the text inside the brackets; `inner` starts with `#`.
pub(super) fn scan_number_primitive(inner: &str) -> NumberPrimitive<'_> {
    let number_end = inner[1..]
        .bytes()
        .position(|b| !b.is_ascii_digit())
        .map(|p| p + 1)
        .unwrap_or(inner.len());
    let number_text = &inner[1..number_end];
    let suffix = &inner[number_end..];
    // Suffix: optional H count (`H`, `H2`) and charge (`+`, `++`, `-2`),
    // each optionally `;`-separated, then an optional `:map`.
    let (body, map_suffix) = match suffix.rfind(':') {
        Some(p) if p + 1 < suffix.len() && suffix[p + 1..].bytes().all(|b| b.is_ascii_digit()) => {
            (&suffix[..p], &suffix[p..])
        }
        _ => (suffix, ""),
    };
    let mut hydrogen_count: Option<u8> = None;
    let mut charge: Option<i8> = None;
    let mut simple_suffix = true;
    let mut rest = body.as_bytes();
    while !rest.is_empty() {
        if rest[0] == b';' {
            rest = &rest[1..];
            continue;
        }
        match rest[0] {
            b'H' if hydrogen_count.is_none() => {
                let digit = rest.get(1).filter(|b| b.is_ascii_digit());
                hydrogen_count = Some(digit.map_or(1, |d| d - b'0'));
                rest = &rest[1 + usize::from(digit.is_some())..];
            }
            sign @ (b'+' | b'-') if charge.is_none() => {
                let mut n: i8 = 1;
                let mut used = 1;
                if let Some(d) = rest.get(1).filter(|b| b.is_ascii_digit()) {
                    n = (d - b'0') as i8;
                    used = 2;
                } else {
                    while rest.get(used) == Some(&sign) && n < 9 {
                        n += 1;
                        used += 1;
                    }
                }
                charge = Some(if sign == b'+' { n } else { -n });
                rest = &rest[used..];
            }
            _ => {
                simple_suffix = false;
                break;
            }
        }
    }
    NumberPrimitive {
        number_text,
        hydrogen_count,
        charge,
        map_suffix,
        simple_suffix,
    }
}

/// Where a slot sits, for choosing its alternatives.
#[derive(Clone, Copy)]
pub(super) struct SlotContext<'a> {
    on_product_side: bool,
    map: Option<&'a str>,
    reactant_text: &'a str,
    single_variant: bool,
    /// No H count and no charge.
    bare: bool,
}

/// How one `[#n…]` atom can be written out.
#[derive(Clone)]
pub(super) struct Spellings {
    symbol: &'static str,
    aliphatic: String,
    aromatic: String,
    can_be_aromatic: bool,
}

pub(super) fn spell_number_primitive(
    primitive: &str,
    parts: &NumberPrimitive<'_>,
) -> Result<Spellings, RxnError> {
    let NumberPrimitive {
        number_text,
        hydrogen_count,
        charge,
        map_suffix,
        ..
    } = *parts;
    let atomic_number = number_text.parse::<u8>().ok();
    let Some(atomic_number) = atomic_number.filter(|n| (1..=118).contains(n)) else {
        return Err(RxnError::UnsupportedAtomicNumberPrimitive {
            primitive: primitive.to_string(),
        });
    };
    let Some(element) = chematic_core::Element::from_atomic_number(atomic_number) else {
        return Err(RxnError::UnsupportedAtomicNumberPrimitive {
            primitive: primitive.to_string(),
        });
    };
    let symbol = element.symbol();
    let mut hydrogen = match hydrogen_count {
        None => String::new(),
        Some(1) => "H".to_string(),
        Some(n) => format!("H{n}"),
    };
    match charge {
        Some(0) => hydrogen.push_str("+0"),
        Some(1) => hydrogen.push('+'),
        Some(-1) => hydrogen.push('-'),
        Some(c) if c > 0 => hydrogen.push_str(&format!("+{c}")),
        Some(c) => hydrogen.push_str(&format!("-{}", -i16::from(c))),
        None => {}
    }
    let can_be_aromatic = matches!(atomic_number, 5 | 6 | 7 | 8 | 15 | 16);
    let aliphatic = format!("[{symbol}{hydrogen}{map_suffix}]");
    let aromatic = format!(
        "[{}{}{}]",
        symbol.to_ascii_lowercase(),
        hydrogen,
        map_suffix
    );
    Ok(Spellings {
        symbol,
        aliphatic,
        aromatic,
        can_be_aromatic,
    })
}

/// Aromaticity spelled for a mapped reactant-side bracket atom (`[n:1]` →
/// aromatic, `[N:1]` → aliphatic); `None` when the map is absent or the
/// atom is itself an atomic-number primitive.
pub(super) fn reactant_case(reactant_text: &str, map: &str) -> Option<bool> {
    let mut rest = reactant_text;
    while let Some(open) = rest.find('[') {
        let Some(close_rel) = rest[open + 1..].find(']') else {
            break;
        };
        let inner = &rest[open + 1..open + 1 + close_rel];
        rest = &rest[open + 1 + close_rel + 1..];
        // Atom maps compare as numbers (`:01` is map 1).
        if inner.rsplit_once(':').map(|(_, m)| map_number(m)) != Some(map_number(map)) {
            continue;
        }
        let body = inner.trim_start_matches(|c: char| c.is_ascii_digit());
        match body.bytes().next() {
            Some(b'#') => return None,
            Some(c) if c.is_ascii_lowercase() => return Some(true),
            Some(c) if c.is_ascii_uppercase() => return Some(false),
            _ => return None,
        }
    }
    None
}

/// A text segment or an expansion slot. A slot holds its alternatives and the
/// index of the choice group it belongs to (mapped primitives with the same
/// map share a group).
pub(super) enum Piece {
    Text(String),
    Slot {
        options: Vec<String>,
        group: usize,
        /// The primitive as written, for a reactant-side slot.
        reactant_text: Option<String>,
    },
}

/// The reaction text cut into literal segments and expansion slots.
#[derive(Default)]
pub(super) struct Expansion {
    pieces: Vec<Piece>,
    /// Option count per group.
    groups: Vec<usize>,
    group_of_map: std::collections::HashMap<String, usize>,
    text: String,
}

impl Expansion {
    fn push_slot(&mut self, options: Vec<String>, group: usize, reactant_text: Option<String>) {
        if !self.text.is_empty() {
            self.pieces
                .push(Piece::Text(std::mem::take(&mut self.text)));
        }
        self.pieces.push(Piece::Slot {
            options,
            group,
            reactant_text,
        });
    }

    /// The alternatives to write for one `[#n…]` atom.
    fn slot_options(&self, spellings: &Spellings, context: &SlotContext<'_>) -> Vec<String> {
        const ORGANIC_SUBSET: [&str; 10] = ["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"];
        let Spellings {
            symbol,
            aliphatic,
            aromatic,
            can_be_aromatic,
        } = spellings.clone();
        let SlotContext {
            on_product_side,
            map,
            reactant_text,
            single_variant,
            bare,
        } = *context;
        if !on_product_side {
            if can_be_aromatic {
                vec![aliphatic, aromatic]
            } else {
                vec![aliphatic]
            }
        } else if let Some(map) = map {
            if self.group_of_map.contains_key(map) {
                // Shares the reactant-side choice (same option order).
                if can_be_aromatic {
                    vec![aliphatic, aromatic]
                } else {
                    vec![aliphatic]
                }
            } else {
                // RDKit's product atom takes the template's (aliphatic)
                // aromaticity even when the reactant spells `[c:1]`; only
                // the native expansion pairs them (#679).
                match reactant_case(reactant_text, map) {
                    Some(true) if can_be_aromatic && !single_variant => vec![aromatic],
                    _ => vec![aliphatic],
                }
            }
        } else if bare && ORGANIC_SUBSET.contains(&symbol) {
            vec![symbol.to_string()]
        } else {
            vec![aliphatic]
        }
    }

    /// Mapped atoms share their map's choice group; any other slot gets its own.
    fn group_for(&mut self, map: Option<&str>, on_product_side: bool, size: usize) -> usize {
        match map {
            Some(map) if !on_product_side || self.group_of_map.contains_key(map) => {
                match self.group_of_map.get(map) {
                    Some(&group) => group,
                    None => {
                        let group = self.new_group(size);
                        self.group_of_map.insert(map.to_string(), group);
                        group
                    }
                }
            }
            _ => self.new_group(size),
        }
    }

    fn new_group(&mut self, size: usize) -> usize {
        self.groups.push(size);
        self.groups.len() - 1
    }

    /// The single variant: reactant primitives as written, first option elsewhere.
    fn written_variant(&self, capacity: usize) -> String {
        let mut out = String::with_capacity(capacity);
        for piece in &self.pieces {
            match piece {
                Piece::Text(t) => out.push_str(t),
                Piece::Slot {
                    reactant_text: Some(written),
                    ..
                } => out.push_str(written),
                Piece::Slot { options, .. } => out.push_str(&options[0]),
            }
        }
        out
    }

    /// Every choice vector in lexicographic order (first group slowest).
    fn variants(&self, total: usize, capacity: usize) -> Vec<String> {
        let mut choice = vec![0usize; self.groups.len()];
        let mut variants = Vec::with_capacity(total);
        loop {
            let mut out = String::with_capacity(capacity);
            for piece in &self.pieces {
                match piece {
                    Piece::Text(t) => out.push_str(t),
                    Piece::Slot { options, group, .. } => out.push_str(&options[choice[*group]]),
                }
            }
            variants.push(out);
            let mut k = self.groups.len();
            loop {
                if k == 0 {
                    return variants;
                }
                k -= 1;
                choice[k] += 1;
                if choice[k] < self.groups[k] {
                    break;
                }
                choice[k] = 0;
            }
        }
    }
}

pub(super) fn expand_atomic_number_primitives_normalized(
    s: &str,
    single_variant: bool,
) -> Result<Vec<String>, RxnError> {
    const MAX_VARIANTS: usize = 256;

    // Split into `>`-separated parts outside brackets; the last part is the
    // product side when there is at least one `>`.
    let bytes = s.as_bytes();
    let mut part_starts = vec![0usize];
    part_starts.extend(reaction_separators(s).into_iter().map(|i| i + 1));
    let has_products = part_starts.len() > 1;
    let product_start = *part_starts.last().unwrap_or(&0);
    let reactant_text = if has_products {
        &s[..product_start]
    } else {
        ""
    };

    let mut expansion = Expansion::default();

    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] != b'[' {
            let next = s[i..].find('[').map_or(s.len(), |n| i + n);
            expansion.text.push_str(&s[i..next]);
            i = next;
            continue;
        }
        let start = i;
        let Some(end_rel) = s[i + 1..].find(']') else {
            expansion.text.push_str(&s[i..]);
            break;
        };
        let end = i + 1 + end_rel;
        let primitive = &s[start..=end];
        let inner = &s[start + 1..end];
        if !inner.starts_with('#') {
            expansion.text.push_str(primitive);
            i = end + 1;
            continue;
        }
        let parts = scan_number_primitive(inner);
        let on_product_side = has_products && start >= product_start;
        if parts.number_text.is_empty() || !parts.simple_suffix {
            if !on_product_side && !parts.number_text.is_empty() {
                // A compound reactant-side primitive (`[#6;X4:1]`) is a query
                // the SMARTS parser handles; leave it for the template parser.
                expansion.text.push_str(primitive);
                i = end + 1;
                continue;
            }
            return Err(RxnError::UnsupportedAtomicNumberPrimitive {
                primitive: primitive.to_string(),
            });
        }
        let spellings = spell_number_primitive(primitive, &parts)?;
        let NumberPrimitive {
            hydrogen_count,
            charge,
            map_suffix,
            ..
        } = parts;
        let map_key = map_suffix
            .strip_prefix(':')
            .map(|m| map_number(m).to_string());
        let map = map_key.as_deref();

        let options = expansion.slot_options(
            &spellings,
            &SlotContext {
                on_product_side,
                map,
                reactant_text,
                single_variant,
                bare: hydrogen_count.is_none() && charge.is_none(),
            },
        );
        if options.len() == 1 {
            expansion.text.push_str(&options[0]);
            i = end + 1;
            continue;
        }
        let group = expansion.group_for(map, on_product_side, options.len());
        let written = (!on_product_side).then(|| primitive.to_string());
        expansion.push_slot(options, group, written);
        i = end + 1;
    }
    if !expansion.text.is_empty() {
        let text = std::mem::take(&mut expansion.text);
        expansion.pieces.push(Piece::Text(text));
    }

    let total: usize = expansion
        .groups
        .iter()
        .try_fold(1usize, |acc, &n| {
            let next = acc.saturating_mul(n);
            (next <= MAX_VARIANTS).then_some(next)
        })
        .unwrap_or(usize::MAX);
    if total > MAX_VARIANTS || single_variant {
        // The RDKit profile, or too many combinations to enumerate
        // (BioTransformer rules spell dozens of `[#6:n]` atoms). The reactant templates are matched with
        // their SMARTS reading, where `[#6:1]` is aliphatic or aromatic
        // carbon, and a mapped product atom keeps the matched atom's
        // aromaticity, so one variant with the reactant primitives as
        // written and aliphatic product spellings gives the same products.
        return Ok(vec![expansion.written_variant(s.len())]);
    }

    Ok(expansion.variants(total, s.len()))
}
