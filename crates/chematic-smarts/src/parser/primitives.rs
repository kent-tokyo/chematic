//! Atom primitives of bracket expressions.

use super::*;

impl<'a> Parser<'a> {
    pub(super) fn parse_recursive_primitive(
        &mut self,
        pos: usize,
    ) -> Result<AtomQuery, SmartsError> {
        self.advance();
        if self.peek() != Some(b'(') {
            return Err(SmartsError::UnexpectedChar('$', pos));
        }
        self.advance();
        let start = self.pos;
        let mut depth = 1usize;
        let mut end = start;
        while end < self.src.len() {
            match self.src[end] {
                b'(' => depth += 1,
                b')' => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                _ => {}
            }
            end += 1;
        }
        if depth != 0 {
            return Err(SmartsError::UnexpectedEnd);
        }
        let inner =
            std::str::from_utf8(&self.src[start..end]).map_err(|_| SmartsError::UnexpectedEnd)?;
        if self.recursion_depth >= self.max_recursion_depth {
            return Err(SmartsError::RecursionDepthExceeded);
        }
        let inner_mol = Parser {
            src: inner.as_bytes(),
            pos: 0,
            recursion_depth: self.recursion_depth + 1,
            max_recursion_depth: self.max_recursion_depth,
            ring_counts: None,
            branch_depth: self.branch_depth + 1,
            expr_operators: 0,
            too_deep: false,
        }
        .parse()?;
        self.pos = end + 1;
        Ok(AtomQuery::Primitive(AtomPrimitive::Recursive(Box::new(
            inner_mol,
        ))))
    }

    pub(super) fn parse_charge_primitive(&mut self, sign: u8) -> Result<AtomQuery, SmartsError> {
        self.advance();
        let direction = if sign == b'+' { 1 } else { -1 };
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(charge_range(lo, hi, direction));
        }
        let magnitude = self.parse_charge_magnitude(sign);
        Ok(AtomQuery::Primitive(AtomPrimitive::Charge(
            direction * magnitude,
        )))
    }

    pub(super) fn element_follows(&self, first: char) -> bool {
        self.src
            .get(self.pos + 1)
            .copied()
            .filter(u8::is_ascii_lowercase)
            .is_some_and(|second| {
                chematic_core::Element::from_symbol(&format!("{first}{}", second as char)).is_some()
            })
    }

    pub(super) fn parse_smallest_ring_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        self.advance();
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(range_query(lo, hi, min_ring_size));
        }
        Ok(match self.parse_ring_size_number() {
            Some(n) => AtomQuery::Primitive(min_ring_size(n)),
            None => AtomQuery::Primitive(AtomPrimitive::RingMembership(true)),
        })
    }

    pub(super) fn parse_any_ring_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        self.advance();
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(AtomQuery::And(
                Box::new(AtomQuery::Primitive(AtomPrimitive::RingMembership(true))),
                Box::new(range_query(lo, hi, AtomPrimitive::RingSize)),
            ));
        }
        Ok(match self.parse_count_number() {
            Some(0) => AtomQuery::Primitive(AtomPrimitive::Wildcard),
            Some(n) => AtomQuery::Primitive(AtomPrimitive::RingSize(n)),
            None => AtomQuery::Primitive(AtomPrimitive::RingMembership(true)),
        })
    }

    pub(super) fn parse_ring_membership_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        if self.element_follows('R') {
            return self.parse_element_primitive();
        }
        self.advance();
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(range_query(lo, hi, AtomPrimitive::RingCount));
        }
        Ok(match self.parse_count_number() {
            Some(n) => AtomQuery::Primitive(AtomPrimitive::RingCount(n)),
            None => AtomQuery::Primitive(AtomPrimitive::RingMembership(true)),
        })
    }

    pub(super) fn parse_isotope_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        let mut mass: u16 = 0;
        while let Some(d) = self.peek().filter(u8::is_ascii_digit) {
            self.advance();
            mass = mass
                .checked_mul(10)
                .and_then(|value| value.checked_add((d - b'0') as u16))
                .ok_or_else(|| SmartsError::UnexpectedChar(d as char, self.pos - 1))?;
        }
        Ok(AtomQuery::Primitive(AtomPrimitive::Isotope(mass)))
    }

    pub(super) fn parse_chirality_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        self.advance();
        let kind = if self.peek() == Some(b'@') {
            self.advance();
            2u8
        } else {
            1u8
        };
        if kind == 1 {
            let rest = &self.src[self.pos..];
            if let Some(class) = [b"TH", b"AL", b"SP", b"TB", b"OH"]
                .into_iter()
                .find(|class| rest.starts_with(*class))
            {
                self.pos += 2;
                let n = self.parse_digits_u8().ok_or(SmartsError::UnexpectedEnd)?;
                let max = match class {
                    b"TH" | b"AL" => 2,
                    b"SP" => 3,
                    b"TB" => 20,
                    _ => 30,
                };
                if n == 0 || n > max {
                    return Err(SmartsError::UnexpectedChar(
                        (b'0' + n.min(9)) as char,
                        self.pos - 1,
                    ));
                }
                return Ok(AtomQuery::Primitive(AtomPrimitive::Chirality(
                    if class == b"TH" { n } else { 3 },
                )));
            }
        }
        Ok(AtomQuery::Primitive(AtomPrimitive::Chirality(kind)))
    }

    pub(super) fn parse_hybridization_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        self.advance();
        let n = self
            .parse_single_digit()
            .ok_or(SmartsError::UnexpectedEnd)?;
        if n > 5 {
            return Err(SmartsError::UnexpectedChar(
                (b'0' + n) as char,
                self.pos - 1,
            ));
        }
        Ok(AtomQuery::Primitive(AtomPrimitive::Hybridization(n)))
    }

    /// Parse one primitive expression.
    pub(super) fn parse_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        let pos = self.pos;
        match self.peek() {
            Some(b'*') => {
                self.advance();
                Ok(AtomQuery::Primitive(AtomPrimitive::Wildcard))
            }
            Some(b'$') => self.parse_recursive_primitive(pos),
            // Keep aromatic/aliphatic primitives before element parsing.
            Some(b'a') if self.src.get(self.pos + 1) == Some(&b's') => {
                self.parse_element_primitive()
            }
            Some(b'a') => {
                self.advance();
                Ok(AtomQuery::Primitive(AtomPrimitive::Aromatic(true)))
            }
            Some(b'A') => {
                if self.element_follows('A') {
                    return self.parse_element_primitive();
                }
                self.advance();
                Ok(AtomQuery::Primitive(AtomPrimitive::Aromatic(false)))
            }
            Some(b'#') => {
                self.advance();
                let n = self.parse_digits_u8().ok_or(SmartsError::UnexpectedEnd)?;
                Ok(AtomQuery::Primitive(AtomPrimitive::AtomicNum(n)))
            }
            Some(b'+') => self.parse_charge_primitive(b'+'),
            Some(b'-') => self.parse_charge_primitive(b'-'),
            Some(b'H') => {
                if self.element_follows('H') {
                    return self.parse_element_primitive();
                }
                self.advance();
                self.count_primitive(Some(1), AtomPrimitive::HCount)
            }
            Some(b'h') => {
                self.advance();
                self.neighbor_count_primitive(AtomPrimitive::ImplicitHCount)
            }
            Some(b'D') => {
                if self.element_follows('D') {
                    return self.parse_element_primitive();
                }
                self.advance();
                self.count_primitive(Some(1), AtomPrimitive::Degree)
            }
            Some(b'r') => self.parse_smallest_ring_primitive(),
            Some(b'k') => self.parse_any_ring_primitive(),
            Some(b'R') => self.parse_ring_membership_primitive(),
            Some(b'v') => {
                self.advance();
                self.count_primitive(Some(1), AtomPrimitive::Valence)
            }
            Some(b'x') => {
                self.advance();
                self.neighbor_count_primitive(AtomPrimitive::RingBondCount)
            }
            Some(b'^') => self.parse_hybridization_primitive(),
            // `X` is connectivity unless it starts xenon.
            Some(b'X') if self.src.get(self.pos + 1) != Some(&b'e') => {
                self.advance();
                self.count_primitive(Some(1), AtomPrimitive::TotalConnectivity)
            }
            Some(b'z') => {
                self.advance();
                self.neighbor_count_primitive(AtomPrimitive::HeteroNeighborCount)
            }
            Some(b'd') => {
                self.advance();
                self.count_primitive(Some(1), AtomPrimitive::HeavyDegree)
            }
            Some(b'Z')
                if !self
                    .src
                    .get(self.pos + 1)
                    .is_some_and(|c| matches!(c, b'n' | b'r')) =>
            {
                self.advance();
                self.neighbor_count_primitive(AtomPrimitive::AliphaticHeteroNeighborCount)
            }
            Some(c) if c.is_ascii_digit() => self.parse_isotope_primitive(),
            Some(b'@') => self.parse_chirality_primitive(),
            Some(c) if c.is_ascii_alphabetic() => self.parse_element_primitive(),
            Some(c) => Err(SmartsError::UnexpectedChar(c as char, pos)),
            None => Err(SmartsError::UnexpectedEnd),
        }
    }

    /// Parse an element symbol as a primitive inside a bracket atom.
    ///
    /// Uppercase (e.g. `[O]`) → aliphatic atom of that element.
    /// Lowercase (e.g. `[o]`) → aromatic atom of that element (adds `Aromatic(true)` constraint).
    pub(super) fn parse_element_primitive(&mut self) -> Result<AtomQuery, SmartsError> {
        let pos = self.pos;
        let first = self.advance().unwrap() as char;
        let aromatic = first.is_ascii_lowercase();
        let upper_first = first.to_ascii_uppercase();

        // Two-character symbols. An uppercase first letter takes the next
        // lowercase letter when they spell an element (`Cl`, `Na`). A
        // lowercase first letter spells only the aromatic `se`, `as`, `te`
        // and `si`, as in RDKit; otherwise it is the one-letter aromatic atom
        // and the next letter is the next primitive: `[ca]` is aromatic
        // carbon and aromatic (not calcium), `[nr6]` aromatic nitrogen in a
        // six-membered ring, `[cl]` an error.
        if let Some(second) = self.peek()
            && second.is_ascii_lowercase()
        {
            let candidate = format!("{upper_first}{}", second as char);
            // `Nh` is nitrogen with one implicit hydrogen, as RDKit reads it,
            // not element 113.
            if !aromatic
                && candidate != "Nh"
                && chematic_core::Element::from_symbol(&candidate).is_some()
            {
                self.advance();
                return Ok(AtomQuery::Primitive(AtomPrimitive::Symbol(candidate)));
            }
            if aromatic && matches!(candidate.as_str(), "Se" | "As" | "Te" | "Si") {
                self.advance();
                return Ok(AtomQuery::And(
                    Box::new(AtomQuery::Primitive(AtomPrimitive::Symbol(candidate))),
                    Box::new(AtomQuery::Primitive(AtomPrimitive::Aromatic(true))),
                ));
            }
        }

        // Single-character symbol. Lowercase (aromatic) is only `b c n o p s`,
        // as in Daylight and RDKit: `[i]`, `[f]` are errors, not atoms that
        // can never match.
        let sym = upper_first.to_string();
        if aromatic && !matches!(first, 'b' | 'c' | 'n' | 'o' | 'p' | 's') {
            return Err(SmartsError::UnexpectedChar(first, pos));
        }
        if chematic_core::Element::from_symbol(&sym).is_some() {
            let sym_q = AtomQuery::Primitive(AtomPrimitive::Symbol(sym));
            // Lowercase (e.g. `[o]`, `[n]`) → aromatic; uppercase (e.g. `[O]`, `[N]`) → aliphatic.
            Ok(AtomQuery::And(
                Box::new(sym_q),
                Box::new(AtomQuery::Primitive(AtomPrimitive::Aromatic(aromatic))),
            ))
        } else {
            Err(SmartsError::UnexpectedChar(first, pos))
        }
    }

    // -- digit helpers -------------------------------------------------------

    /// Parse a sequence of ASCII digits and return as `u8` (or `None` if no digits).
    pub(super) fn parse_digits_u8(&mut self) -> Option<u8> {
        if !self.peek().map(|c| c.is_ascii_digit()).unwrap_or(false) {
            return None;
        }
        let mut val: u16 = 0;
        while let Some(d) = self.peek().filter(|c| c.is_ascii_digit()) {
            self.advance();
            val = val.saturating_mul(10).saturating_add((d - b'0') as u16);
        }
        if val > 255 { None } else { Some(val as u8) }
    }

    /// Parse a single ASCII digit, if present. Returns the digit value 0–9.
    /// Parse a 1-3 digit ring size after `r`, or `None` if no digit follows.
    pub(super) fn parse_ring_size_number(&mut self) -> Option<u8> {
        let mut value: u32 = 0;
        let mut digits = 0;
        while digits < 3 {
            match self.peek() {
                Some(c @ b'0'..=b'9') => {
                    value = value * 10 + u32::from(c - b'0');
                    self.advance();
                    digits += 1;
                }
                _ => break,
            }
        }
        (digits > 0).then(|| value.min(u32::from(u8::MAX)) as u8)
    }

    /// A multi-digit count (RDKit reads `[D12]`, `[H12]`, `[+10]`), saturating
    /// at 255: no atom reaches that count, so larger values match nothing.
    pub(super) fn parse_count_number(&mut self) -> Option<u8> {
        let mut value: Option<u16> = None;
        while let Some(d) = self.peek().filter(u8::is_ascii_digit) {
            self.advance();
            let v = value.unwrap_or(0);
            value = Some(
                v.saturating_mul(10)
                    .saturating_add(u16::from(d - b'0'))
                    .min(255),
            );
        }
        value.map(|v| v as u8)
    }

    pub(super) fn parse_single_digit(&mut self) -> Option<u8> {
        match self.peek() {
            Some(d) if d.is_ascii_digit() => {
                self.advance();
                Some(d - b'0')
            }
            _ => None,
        }
    }

    /// An RDKit range `{a-b}`, `{a-}` or `{-b}` at the current position, if
    /// any: `(a, b)` with `b = None` for an open upper bound.
    pub(super) fn parse_range(&mut self) -> Result<Option<(u8, Option<u8>)>, SmartsError> {
        if self.peek() != Some(b'{') {
            return Ok(None);
        }
        let start = self.pos;
        self.advance(); // consume '{'
        let lo = self.parse_count_number();
        if self.peek() != Some(b'-') {
            return Err(SmartsError::UnexpectedChar(
                self.peek().map_or('}', char::from),
                self.pos,
            ));
        }
        self.advance(); // consume '-'
        let hi = self.parse_count_number();
        if self.peek() != Some(b'}') || (lo.is_none() && hi.is_none()) {
            return Err(SmartsError::UnexpectedChar('{', start));
        }
        self.advance(); // consume '}'
        Ok(Some((lo.unwrap_or(0), hi)))
    }

    /// A count primitive: a range, a number (multi-digit), or the bare form
    /// (`default`; an error when there is none).
    pub(super) fn count_primitive(
        &mut self,
        default: Option<u8>,
        make: fn(u8) -> AtomPrimitive,
    ) -> Result<AtomQuery, SmartsError> {
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(range_query(lo, hi, make));
        }
        let n = match self.parse_count_number() {
            Some(n) => n,
            None => default.ok_or(SmartsError::UnexpectedEnd)?,
        };
        Ok(AtomQuery::Primitive(make(n)))
    }

    /// `z`/`Z`: a range, a number, or bare (at least one neighbour).
    pub(super) fn neighbor_count_primitive(
        &mut self,
        make: fn(u8) -> AtomPrimitive,
    ) -> Result<AtomQuery, SmartsError> {
        if let Some((lo, hi)) = self.parse_range()? {
            return Ok(range_query(lo, hi, make));
        }
        Ok(match self.parse_count_number() {
            Some(n) => AtomQuery::Primitive(make(n)),
            None => AtomQuery::Not(Box::new(AtomQuery::Primitive(make(0)))),
        })
    }

    /// Magnitude of a bracket charge whose first `sign` has just been consumed:
    /// a following digit gives the magnitude (`+2`, `+0`), otherwise one plus
    /// the number of immediately repeated signs (`+` = 1, `++` = 2, `+++` = 3).
    pub(super) fn parse_charge_magnitude(&mut self, sign: u8) -> i8 {
        if let Some(n) = self.parse_count_number() {
            return n.min(i8::MAX as u8) as i8;
        }
        let mut n: i8 = 1;
        while self.peek() == Some(sign) && n < i8::MAX {
            self.advance();
            n += 1;
        }
        n
    }
}

/// Largest charge magnitude an open charge range (`+{1-}`) enumerates.
pub(super) const MAX_RANGE_CHARGE: u8 = 15;

/// A charge range `+{lo-hi}` (`sign` 1) or `-{lo-hi}` (`sign` -1); bounds
/// beyond the `i8` charge range cannot match any atom.
pub(super) fn charge_range(lo: u8, hi: Option<u8>, sign: i8) -> AtomQuery {
    let max = i8::MAX as u8;
    let hi = hi.unwrap_or(MAX_RANGE_CHARGE.max(lo)).min(max);
    if lo > max {
        return AtomQuery::Not(Box::new(AtomQuery::Primitive(AtomPrimitive::Wildcard)));
    }
    range_query(lo, Some(hi), |c| AtomPrimitive::Charge(sign * c as i8))
}

/// `rN`: smallest ring of size N; `r0` is an acyclic atom (RDKit).
pub(super) fn min_ring_size(n: u8) -> AtomPrimitive {
    if n == 0 {
        AtomPrimitive::RingMembership(false)
    } else {
        AtomPrimitive::MinRingSize(n)
    }
}

/// Desugar an RDKit range `{lo-hi}` over count primitive `make` into existing
/// primitives: `make(lo) OR … OR make(hi)`; an open upper bound is
/// `NOT (make(0) OR … OR make(lo - 1))`; an empty range matches nothing.
pub(super) fn range_query(lo: u8, hi: Option<u8>, make: impl Fn(u8) -> AtomPrimitive) -> AtomQuery {
    let any_of = |from: u8, to: u8| -> AtomQuery {
        let mut q = AtomQuery::Primitive(make(from));
        for v in from.saturating_add(1)..=to {
            q = AtomQuery::Or(Box::new(q), Box::new(AtomQuery::Primitive(make(v))));
        }
        q
    };
    let nothing = || AtomQuery::Not(Box::new(AtomQuery::Primitive(AtomPrimitive::Wildcard)));
    match hi {
        Some(hi) if lo > hi => nothing(),
        Some(hi) => any_of(lo, hi),
        None if lo == 0 => AtomQuery::Primitive(AtomPrimitive::Wildcard),
        None => AtomQuery::Not(Box::new(any_of(0, lo - 1))),
    }
}
