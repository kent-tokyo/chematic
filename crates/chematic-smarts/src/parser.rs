//! SMARTS parser: converts a SMARTS string into a `QueryMolecule`.
//!
//! ## Supported grammar (subset)
//!
//! ```text
//! smarts     := chain
//! chain      := atom chain_rest*
//! chain_rest := branch | ring_closure | bond? atom | bond? ring_closure
//! branch     := '(' bond? chain ')'
//! atom       := bracket_atom | organic_atom | '*'
//!
//! bracket_atom := '[' expr ']'
//! expr         := low_and
//! low_and      := or    (';' or)*               // lowest precedence AND
//! or           := high_and (',' high_and)*       // OR
//! high_and     := unary  ('&'? unary)*           // high-prec AND (explicit '&' or juxtaposition)
//! unary        := '!' unary | primitive
//! primitive    := '#' DIGITS                     // atomic number
//!               | 'a'                            // aromatic
//!               | 'A'                            // aliphatic
//!               | '+' DIGITS? | '-' DIGITS?      // charge
//!               | 'H' DIGIT?                     // H count (no digit = H1)
//!               | 'D' DIGIT                      // degree
//!               | 'r' DIGIT                      // ring size (exact in chematic)
//!               | 'k' DIGIT                      // exact ring size (RDKit [kN] compat — alias for [rN])
//!               | 'R'                            // in a ring
//!               | '*'                            // wildcard
//!               | element_symbol                 // 'C', 'Cl', 'n', …
//!
//! bond := '-' | '=' | '#' | ':' | '~' | '@'
//! ```
//!
//! Organic-subset shorthand:
//! - Uppercase letter → `And(Symbol("X"), Aromatic(false))` (aliphatic)
//! - Lowercase letter → `And(Symbol("X"), Aromatic(true))`  (aromatic)
//! - `*` outside brackets → `Wildcard`
//!
//! Implicit bond between two adjacent atoms = `BondQuery::Any`, which matches a
//! single or aromatic bond (Daylight/RDKit semantics; `~` is the explicit any-bond).

mod limits;
mod primitives;
mod rings;

use limits::MAX_BRANCH_DEPTH;

use std::collections::HashMap;
use std::fmt;

use crate::query::{AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryMolecule};

// ---------------------------------------------------------------------------
// Error type
// ---------------------------------------------------------------------------

/// Errors that can occur during SMARTS parsing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SmartsError {
    /// Input ended unexpectedly.
    UnexpectedEnd,
    /// An unexpected character was found at the given position.
    UnexpectedChar(char, usize),
    /// A `[` was opened but never closed.
    UnclosedBracket(usize),
    /// A `(` was opened but never closed.
    UnclosedBranch(usize),
    /// A ring closure number was used inconsistently.
    InvalidRingClosure(u8),
    /// Nesting of `$(…)`, branches or expression operators exceeds the
    /// safety limit.
    RecursionDepthExceeded,
}

impl fmt::Display for SmartsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SmartsError::UnexpectedEnd => write!(f, "unexpected end of SMARTS string"),
            SmartsError::UnexpectedChar(ch, pos) => {
                write!(f, "unexpected character {:?} at position {}", ch, pos)
            }
            SmartsError::UnclosedBracket(pos) => {
                write!(f, "unclosed '[' bracket at position {}", pos)
            }
            SmartsError::UnclosedBranch(pos) => {
                write!(f, "unclosed '(' branch at position {}", pos)
            }
            SmartsError::InvalidRingClosure(num) => {
                write!(f, "invalid ring closure number: {}", num)
            }
            SmartsError::RecursionDepthExceeded => {
                write!(f, "SMARTS nesting depth exceeded safety limit")
            }
        }
    }
}

impl std::error::Error for SmartsError {}

// ---------------------------------------------------------------------------
// Public entry point
// ---------------------------------------------------------------------------

/// Default maximum nesting depth for recursive SMARTS `$(…)` patterns.
const DEFAULT_MAX_RECURSIVE_SMARTS_DEPTH: usize = 8;
/// Absolute maximum allowed depth (safety limit).
const ABSOLUTE_MAX_RECURSIVE_SMARTS_DEPTH: usize = 16;

/// Configuration for SMARTS parsing.
#[derive(Debug, Clone)]
pub struct SmartsParserConfig {
    /// Maximum nesting depth for recursive SMARTS `$(…)` patterns.
    /// Default: 8. Max: 16 (safety limit to prevent stack overflow).
    pub max_recursion_depth: usize,
}

impl Default for SmartsParserConfig {
    fn default() -> Self {
        Self {
            max_recursion_depth: DEFAULT_MAX_RECURSIVE_SMARTS_DEPTH,
        }
    }
}

/// Parse a SMARTS pattern string into a `QueryMolecule`.
///
/// Returns `Err(SmartsError)` if the input is not a valid SMARTS pattern.
/// Uses default config (max recursion depth 8).
pub fn parse_smarts(smarts: &str) -> Result<QueryMolecule, SmartsError> {
    parse_smarts_with_config(smarts, &SmartsParserConfig::default())
}

/// Parse a SMARTS pattern string with explicit configuration.
///
/// `config.max_recursion_depth` controls the maximum nesting depth for recursive
/// SMARTS `$(…)` patterns. Clamped to [1, 16].
pub fn parse_smarts_with_config(
    smarts: &str,
    config: &SmartsParserConfig,
) -> Result<QueryMolecule, SmartsError> {
    let max_depth = config
        .max_recursion_depth
        .clamp(1, ABSOLUTE_MAX_RECURSIVE_SMARTS_DEPTH);
    let mut parser = Parser {
        src: smarts.as_bytes(),
        pos: 0,
        recursion_depth: 0,
        max_recursion_depth: max_depth,
        ring_counts: None,
        branch_depth: 0,
        expr_operators: 0,
        too_deep: false,
    };
    parser.parse()
}

/// Parse SMARTS that may use RDKit's bond ring-count query `@{n}`, `@{n-}`,
/// `@{-n}` or `@{n-m}` (next RDKit release). Each such term must be an AND
/// term of its bond expression (`C-@{2}C`, `C=;@{1-}C`) and outside
/// recursive SMARTS; under `!` or `,` it is an error. The returned query
/// has `@` (`!@` for `@{0}`, `~` for a range that includes 0) in its place,
/// and the exact counts come back per bond, to be checked after matching.
pub(crate) fn parse_smarts_with_ring_counts(
    smarts: &str,
) -> Result<(QueryMolecule, Vec<crate::cx::BondRingCount>), SmartsError> {
    let mut parser = Parser {
        src: smarts.as_bytes(),
        pos: 0,
        recursion_depth: 0,
        max_recursion_depth: DEFAULT_MAX_RECURSIVE_SMARTS_DEPTH,
        ring_counts: Some(Vec::new()),
        branch_depth: 0,
        expr_operators: 0,
        too_deep: false,
    };
    let mut mol = parser.parse()?;
    let terms = parser.ring_counts.unwrap_or_default();
    let mut counts = Vec::new();
    let mut used = vec![false; terms.len()];
    for (bond, qb) in mol.bonds.iter_mut().enumerate() {
        let mut range: Option<(u8, Option<u8>)> = None;
        let query = std::mem::replace(&mut qb.query, BondQuery::Any);
        qb.query = take_ring_count_terms(query, &terms, &mut used, &mut range)?;
        if let Some((min, max)) = range {
            counts.push(crate::cx::BondRingCount { bond, min, max });
        }
    }
    Ok((mol, counts))
}

/// One `@{...}` term: its count range and its position in the pattern.
struct RingCountTerm {
    lo: u8,
    hi: Option<u8>,
    pos: usize,
}

/// The placeholder for ring-count term `index`: `Not(Any)` wrapped in
/// `index` further `Not`s. The parser never puts the implicit bond `Any`
/// inside `Not`, so this cannot collide with a parsed query. A negated term
/// (`!@{2}`) reads as a larger index; since every index must be read exactly
/// once, that always ends in an unused or repeated index, which is an error.
fn ring_count_marker(index: usize) -> BondQuery {
    let mut q = BondQuery::Not(Box::new(BondQuery::Any));
    for _ in 0..index {
        q = BondQuery::Not(Box::new(q));
    }
    q
}

/// The term index of a [`ring_count_marker`], if `q` is one.
fn ring_count_marker_index(q: &BondQuery) -> Option<usize> {
    let mut depth = 0;
    let mut q = q;
    while let BondQuery::Not(inner) = q {
        if matches!(**inner, BondQuery::Any) {
            return Some(depth);
        }
        depth += 1;
        q = inner;
    }
    None
}

fn contains_ring_count_marker(q: &BondQuery) -> Option<usize> {
    if let Some(i) = ring_count_marker_index(q) {
        return Some(i);
    }
    match q {
        BondQuery::And(a, b) | BondQuery::Or(a, b) => {
            contains_ring_count_marker(a).or_else(|| contains_ring_count_marker(b))
        }
        BondQuery::Not(a) => contains_ring_count_marker(a),
        _ => None,
    }
}

/// Replace the ring-count markers among the AND terms of `q` by plain ring
/// queries, intersecting their ranges into `range`.
fn take_ring_count_terms(
    q: BondQuery,
    terms: &[RingCountTerm],
    used: &mut [bool],
    range: &mut Option<(u8, Option<u8>)>,
) -> Result<BondQuery, SmartsError> {
    let misuse = |i: usize| {
        let pos = terms.get(i).or(terms.last()).map_or(0, |t| t.pos);
        SmartsError::UnexpectedChar('@', pos)
    };
    if let Some(i) = ring_count_marker_index(&q) {
        if i >= terms.len() || used[i] {
            return Err(misuse(i));
        }
        used[i] = true;
        let t = &terms[i];
        let (lo, hi) = match *range {
            None => (t.lo, t.hi),
            Some((lo, hi)) => (
                lo.max(t.lo),
                match (hi, t.hi) {
                    (Some(a), Some(b)) => Some(a.min(b)),
                    (a, b) => a.or(b),
                },
            ),
        };
        *range = Some((lo, hi));
        let ring = BondQuery::Primitive(BondPrimitive::Ring);
        return Ok(match t.hi {
            Some(hi) if t.lo > hi => {
                BondQuery::Not(Box::new(BondQuery::Primitive(BondPrimitive::Any)))
            }
            Some(0) => BondQuery::Not(Box::new(ring)),
            _ if t.lo >= 1 => ring,
            _ => BondQuery::Primitive(BondPrimitive::Any),
        });
    }
    match q {
        BondQuery::And(a, b) => Ok(BondQuery::And(
            Box::new(take_ring_count_terms(*a, terms, used, range)?),
            Box::new(take_ring_count_terms(*b, terms, used, range)?),
        )),
        other => match contains_ring_count_marker(&other) {
            Some(i) => Err(misuse(i)),
            None => Ok(other),
        },
    }
}

// ---------------------------------------------------------------------------
// Parser internals
// ---------------------------------------------------------------------------

struct Parser<'a> {
    src: &'a [u8],
    pos: usize,
    /// Current recursive SMARTS `$(…)` nesting depth.
    recursion_depth: usize,
    /// Maximum allowed recursive SMARTS depth.
    max_recursion_depth: usize,
    /// `Some` when `@{...}` bond ring-count terms are accepted; collects them.
    ring_counts: Option<Vec<RingCountTerm>>,
    /// Current branch nesting depth.
    branch_depth: usize,
    /// Operators seen in the current atom or bond expression.
    expr_operators: usize,
    /// Set when a nesting or expression limit was exceeded.
    too_deep: bool,
}

impl<'a> Parser<'a> {
    // -- character helpers ---------------------------------------------------

    #[inline]
    fn peek(&self) -> Option<u8> {
        self.src.get(self.pos).copied()
    }

    #[inline]
    fn advance(&mut self) -> Option<u8> {
        let b = self.src.get(self.pos).copied();
        if b.is_some() {
            self.pos += 1;
        }
        b
    }

    // -- top-level -----------------------------------------------------------

    fn parse(&mut self) -> Result<QueryMolecule, SmartsError> {
        let parsed = self.parse_components();
        // Bond parsing returns `Option`, so a limit hit there surfaces here.
        if self.too_deep {
            return Err(SmartsError::RecursionDepthExceeded);
        }
        parsed
    }

    fn parse_components(&mut self) -> Result<QueryMolecule, SmartsError> {
        let mut mol = QueryMolecule::new();
        // Preserve ring-opening order for tetrahedral `@`/`@@` parity.
        let mut open_rings: HashMap<u8, (usize, Option<BondQuery>, usize)> = HashMap::new();
        self.parse_chain(&mut mol, None, None, &mut open_rings)?;
        // `.` separates disconnected components (e.g. RDKit QED alert
        // `F.F.F.F`): each component matches independently, atoms distinct.
        while self.peek() == Some(b'.') {
            self.advance(); // consume '.'
            let before = mol.atoms.len();
            self.parse_chain(&mut mol, None, None, &mut open_rings)?;
            if mol.atoms.len() == before {
                return Err(SmartsError::UnexpectedEnd);
            }
        }

        // Any remaining open ring closures are errors.
        if let Some((&num, _)) = open_rings.iter().next() {
            return Err(SmartsError::InvalidRingClosure(num));
        }

        // A direct SMARTS API is deliberately strict: accepting a valid
        // prefix followed by whitespace/junk silently changes a query.  UI
        // callers that want to trim an editor value must do so explicitly.
        if let Some(c) = self.peek() {
            return Err(SmartsError::UnexpectedChar(c as char, self.pos));
        }

        Ok(mol)
    }

    /// Parse one linear chain (atom sequence + branches + ring closures).
    ///
    /// `attach_to`: if `Some(idx)`, connect the first atom of this chain to
    /// atom `idx` via `attach_bond` (or implicit Any if not specified).
    fn parse_chain(
        &mut self,
        mol: &mut QueryMolecule,
        attach_to: Option<usize>,
        attach_bond: Option<BondQuery>,
        open_rings: &mut HashMap<u8, (usize, Option<BondQuery>, usize)>,
    ) -> Result<Option<usize>, SmartsError> {
        // Parse the first atom of this chain.
        let (first_atom, first_map) = match self.try_parse_atom()? {
            Some(a) => a,
            None => return Ok(attach_to),
        };

        let first_idx = mol.add_atom_with_map(first_atom, first_map);

        // Connect to the previous atom if requested.
        if let Some(prev) = attach_to {
            let bond = attach_bond.unwrap_or(BondQuery::Any);
            mol.add_bond(prev, first_idx, bond);
        }

        let mut current = first_idx;

        loop {
            match self.peek() {
                // Branch: `(` opens a new sub-chain branching from `current`.
                Some(b'(') => {
                    let branch_start = self.pos;
                    self.advance(); // consume '('
                    let branch_bond = self.try_parse_bond();
                    self.parse_branch(mol, current, branch_bond, open_rings)?;
                    match self.peek() {
                        Some(b')') => {
                            self.advance(); // consume ')'
                        }
                        _ => return Err(SmartsError::UnclosedBranch(branch_start)),
                    }
                }

                // Ring closure: single digit or `%nn`.
                Some(b'0'..=b'9') | Some(b'%') => {
                    let (ring_num, ring_bond) = self.parse_ring_closure_num(None)?;
                    self.handle_ring_closure(mol, current, ring_num, ring_bond, open_rings)?;
                }

                // End of this chain: `)`, `.`, end-of-input, or other stop character.
                None | Some(b')') | Some(b'.') => break,

                // Explicit bond or next atom.
                _ => {
                    let pending_bond = self.try_parse_bond();

                    match self.peek() {
                        // Ring closure after an explicit bond character.
                        Some(b'0'..=b'9') | Some(b'%') => {
                            let (ring_num, ring_bond) =
                                self.parse_ring_closure_num(pending_bond)?;
                            self.handle_ring_closure(
                                mol, current, ring_num, ring_bond, open_rings,
                            )?;
                        }

                        // Branch after an explicit bond character (e.g. `C=(C)C`).
                        Some(b'(') => {
                            let branch_start = self.pos;
                            self.advance(); // consume '('
                            self.parse_branch(mol, current, pending_bond, open_rings)?;
                            match self.peek() {
                                Some(b')') => {
                                    self.advance();
                                }
                                _ => return Err(SmartsError::UnclosedBranch(branch_start)),
                            }
                        }

                        // End of input — a trailing bond character is an error.
                        None | Some(b')') => {
                            if pending_bond.is_some() {
                                return Err(SmartsError::UnexpectedEnd);
                            }
                            break;
                        }

                        // Next atom in the chain.
                        _ => match self.try_parse_atom()? {
                            Some((next_atom, next_map)) => {
                                let next_idx = mol.add_atom_with_map(next_atom, next_map);
                                let bond = pending_bond.unwrap_or(BondQuery::Any);
                                mol.add_bond(current, next_idx, bond);
                                current = next_idx;
                            }
                            None => {
                                if pending_bond.is_some() {
                                    return Err(SmartsError::UnexpectedEnd);
                                }
                                break;
                            }
                        },
                    }
                }
            }
        }

        Ok(Some(current))
    }

    /// Parse a ring number and its optional, already-consumed bond query.
    fn parse_ring_closure_num(
        &mut self,
        prefix_bond: Option<BondQuery>,
    ) -> Result<(u8, Option<BondQuery>), SmartsError> {
        let ring_num = if self.peek() == Some(b'%') {
            self.advance(); // consume '%'
            let tens = self
                .advance()
                .filter(|c| c.is_ascii_digit())
                .ok_or(SmartsError::UnexpectedEnd)?
                - b'0';
            let units = self
                .advance()
                .filter(|c| c.is_ascii_digit())
                .ok_or(SmartsError::UnexpectedEnd)?
                - b'0';
            tens * 10 + units
        } else {
            // Caller peeked b'0'..=b'9', so advance() is guaranteed to return Some(digit).
            self.advance()
                .expect("ring closure digit guaranteed by caller peek")
                - b'0'
        };
        Ok((ring_num, prefix_bond))
    }

    // -- bond ----------------------------------------------------------------

    /// Try to parse a bond expression and return the corresponding `BondQuery`.
    ///
    /// Handles compound expressions used in PAINS and similar SMARTS catalogs:
    /// - `=,:` → OR(Double, Aromatic)
    /// - `-,:` → OR(Single, Aromatic)
    /// - `=!@` → AND(Double, NOT(Ring))
    /// - `-!@` → AND(Single, NOT(Ring))
    ///
    /// Grammar (simplified):
    /// ```text
    /// bond_expr  := bond_or
    /// bond_or    := bond_and (',' bond_and)*
    /// bond_and   := bond_unary ('&'? bond_unary)*
    /// bond_unary := '!' bond_token | bond_token
    /// bond_token := '-' | '=' | '#' | ':' | '~' | '@'
    /// ```
    fn try_parse_bond(&mut self) -> Option<BondQuery> {
        // Full Daylight precedence: `!` > implicit/`&` AND > `,` OR > `;` AND.
        self.expr_operators = 0;
        let first = self.try_parse_bond_or()?;
        Some(self.parse_bond_low_and_tail(first))
    }

    /// `true` when the byte after the current operator starts a bond factor.
    fn next_starts_bond_factor(&self) -> bool {
        self.src
            .get(self.pos + 1)
            .copied()
            .is_some_and(|c| self.is_bond_token_at(self.pos + 1, c) || c == b'!')
    }

    /// `bond_or (';' bond_or)*` — low-precedence AND.
    fn parse_bond_low_and_tail(&mut self, mut left: BondQuery) -> BondQuery {
        while self.peek() == Some(b';') && self.next_starts_bond_factor() {
            self.advance(); // consume ';'
            if !self.count_operator() {
                break;
            }
            match self.try_parse_bond_or() {
                Some(right) => left = BondQuery::And(Box::new(left), Box::new(right)),
                None => break,
            }
        }
        left
    }

    /// `bond_and (',' bond_and)*`.
    fn try_parse_bond_or(&mut self) -> Option<BondQuery> {
        let first = self.try_parse_bond_factor()?;
        Some(self.parse_bond_or_tail(first))
    }

    /// Parse one bond factor: `!token` or `token`.
    fn try_parse_bond_factor(&mut self) -> Option<BondQuery> {
        match self.peek()? {
            b'!' => {
                // Only treat `!` as bond negation when a bond factor follows.
                if self.next_starts_bond_factor() {
                    self.advance(); // consume '!'
                    if !self.count_operator() {
                        return None;
                    }
                    let inner = self.try_parse_bond_factor()?;
                    Some(BondQuery::Not(Box::new(inner)))
                } else {
                    None
                }
            }
            b'@' if self.ring_counts.is_some() && self.src.get(self.pos + 1) == Some(&b'{') => {
                self.advance(); // consume '@'
                Some(
                    self.try_parse_bond_ring_count()
                        .unwrap_or(BondQuery::Primitive(BondPrimitive::Ring)),
                )
            }
            c if self.is_bond_token_at(self.pos, c) => {
                let prim = self.consume_bond_prim()?;
                Some(BondQuery::Primitive(prim))
            }
            _ => None,
        }
    }

    /// The `{n}`, `{n-}`, `{-n}` or `{n-m}` suffix of a bond ring-count query
    /// `@{...}` (RDKit extension), with `@` already consumed and `{` next. On malformed
    /// input nothing is consumed and `None` is returned, so the caller falls
    /// back to a plain `@` and the stray `{` is reported by the atom parser.
    fn try_parse_bond_ring_count(&mut self) -> Option<BondQuery> {
        let start = self.pos;
        let at = start - 1;
        let fail = |p: &mut Self| {
            p.pos = start;
            None
        };
        self.advance(); // consume '{' (the caller checked it)
        let lo = self.parse_count_number();
        let (lo, hi) = match self.peek() {
            Some(b'}') => match lo {
                Some(n) => (n, Some(n)),
                None => return fail(self),
            },
            Some(b'-') => {
                self.advance(); // consume '-'
                let hi = self.parse_count_number();
                if self.peek() != Some(b'}') || (lo.is_none() && hi.is_none()) {
                    return fail(self);
                }
                (lo.unwrap_or(0), hi)
            }
            _ => return fail(self),
        };
        self.advance(); // consume '}'
        // Term `n` is encoded as `n` nested `Not`s, so the count is bounded too.
        let terms = self.ring_counts.as_mut()?;
        if terms.len() >= MAX_BRANCH_DEPTH {
            self.too_deep = true;
            return None;
        }
        terms.push(RingCountTerm { lo, hi, pos: at });
        Some(ring_count_marker(terms.len() - 1))
    }

    /// Consume a single bond primitive character (caller must verify `peek` is a bond token).
    fn consume_bond_prim(&mut self) -> Option<BondPrimitive> {
        // Dative bonds `->` / `<-` (RDKit extension).
        if self.peek() == Some(b'-') && self.src.get(self.pos + 1) == Some(&b'>') {
            self.pos += 2;
            return Some(BondPrimitive::DativeForward);
        }
        if self.peek() == Some(b'<') {
            if self.src.get(self.pos + 1) == Some(&b'-') {
                self.pos += 2;
                return Some(BondPrimitive::DativeBackward);
            }
            return None;
        }
        let prim = match self.peek()? {
            b'-' => BondPrimitive::Single,
            b'=' => BondPrimitive::Double,
            b'#' => BondPrimitive::Triple,
            b'$' => BondPrimitive::Quadruple,
            b':' => BondPrimitive::Aromatic,
            b'~' => BondPrimitive::Any,
            b'@' => BondPrimitive::Ring,
            b'/' => BondPrimitive::Up,
            b'\\' => BondPrimitive::Down,
            _ => return None,
        };
        self.advance();
        Some(prim)
    }

    #[inline]
    /// `true` when byte `c` at `pos` starts a bond primitive (`<` only as `<-`).
    fn is_bond_token_at(&self, pos: usize, c: u8) -> bool {
        match c {
            b'-' | b'=' | b'#' | b'$' | b':' | b'~' | b'@' | b'/' | b'\\' => true,
            b'<' => self.src.get(pos + 1) == Some(&b'-'),
            _ => false,
        }
    }

    /// Continue parsing bond OR after the first factor.
    fn parse_bond_or_tail(&mut self, left: BondQuery) -> BondQuery {
        // AND binds tighter than ',' (so `=@,-` is `(= & @) , -`).
        let mut acc = self.parse_bond_and_tail(left);
        // ',' → OR (only when followed by a bond token or '!')
        while self.peek() == Some(b',') && self.next_starts_bond_factor() {
            self.advance(); // consume ','
            if !self.count_operator() {
                break;
            }
            let Some(right) = self.try_parse_bond_factor() else {
                break;
            };
            let right = self.parse_bond_and_tail(right);
            acc = BondQuery::Or(Box::new(acc), Box::new(right));
        }
        acc
    }

    /// Continue parsing implicit AND after the first factor.
    ///
    /// Recognises `&!<bond>` or a bare `!<bond>` juxtaposed with the previous
    /// factor as a high-precedence AND. A trailing `&` with no operand is
    /// silently consumed (caller treats the result the same as `left`).
    fn parse_bond_and_tail(&mut self, left: BondQuery) -> BondQuery {
        // `&factor` or a directly juxtaposed factor (`=@`, `-!@`, ...) is a
        // high-precedence AND.
        let explicit = self.peek() == Some(b'&') && self.next_starts_bond_factor();
        if explicit {
            self.advance(); // consume '&'
        } else if self.peek() == Some(b'&') {
            // A trailing `&` with no operand is silently consumed.
            self.advance();
            return left;
        }
        let juxtaposed = self.peek().is_some_and(|c| {
            self.is_bond_token_at(self.pos, c) || (c == b'!' && self.next_starts_bond_factor())
        });
        if (explicit || juxtaposed)
            && self.count_operator()
            && let Some(right) = self.try_parse_bond_factor()
        {
            let and_expr = BondQuery::And(Box::new(left), Box::new(right));
            return self.parse_bond_and_tail(and_expr);
        }
        left
    }

    // -- atoms ---------------------------------------------------------------

    /// Try to parse one atom (bracket, organic shorthand, or wildcard).
    /// Returns `(AtomQuery, atom_map)` — `atom_map` is `Some(n)` only for
    /// bracket atoms with an explicit `:N` suffix.
    fn try_parse_atom(&mut self) -> Result<Option<(AtomQuery, Option<u16>)>, SmartsError> {
        match self.peek() {
            Some(b'[') => {
                let (q, map) = self.parse_bracket_atom()?;
                Ok(Some((q, map)))
            }
            Some(b'*') => {
                self.advance();
                Ok(Some((AtomQuery::Primitive(AtomPrimitive::Wildcard), None)))
            }
            // `a` — any aromatic atom (standalone shorthand, equivalent to `[a]`).
            Some(b'a') => {
                self.advance();
                Ok(Some((
                    AtomQuery::Primitive(AtomPrimitive::Aromatic(true)),
                    None,
                )))
            }
            // `A` — any aliphatic atom (standalone shorthand, equivalent to `[A]`).
            Some(b'A') => {
                self.advance();
                Ok(Some((
                    AtomQuery::Primitive(AtomPrimitive::Aromatic(false)),
                    None,
                )))
            }
            // Organic-subset atoms (uppercase aliphatic).
            Some(b'B') | Some(b'C') | Some(b'N') | Some(b'O') | Some(b'P') | Some(b'S')
            | Some(b'F') | Some(b'I') => Ok(Some((self.parse_organic_atom(false)?, None))),
            // Aromatic organic-subset atoms (lowercase, includes boron `b`).
            Some(b'b') | Some(b'c') | Some(b'n') | Some(b'o') | Some(b'p') | Some(b's') => {
                Ok(Some((self.parse_organic_atom(true)?, None)))
            }
            _ => Ok(None),
        }
    }

    /// Parse an organic-subset atom shorthand such as `C` or `c`.
    ///
    /// Uppercase → `And(Symbol("X"), Aromatic(false))`.
    /// Lowercase → `And(Symbol("X"), Aromatic(true))`.
    fn parse_organic_atom(&mut self, aromatic: bool) -> Result<AtomQuery, SmartsError> {
        let pos = self.pos;
        let first = self.advance().unwrap() as char;

        // Handle two-character symbols: Cl, Br.
        let symbol = if !aromatic {
            if first == 'C' && self.peek() == Some(b'l') {
                self.advance();
                "Cl".to_string()
            } else if first == 'B' && self.peek() == Some(b'r') {
                self.advance();
                "Br".to_string()
            } else {
                first.to_string()
            }
        } else {
            first.to_ascii_uppercase().to_string()
        };

        // Verify the symbol is a real element.
        if chematic_core::Element::from_symbol(&symbol).is_none() {
            return Err(SmartsError::UnexpectedChar(first, pos));
        }

        let sym_query = AtomQuery::Primitive(AtomPrimitive::Symbol(symbol));
        let arom_query = AtomQuery::Primitive(AtomPrimitive::Aromatic(aromatic));
        Ok(AtomQuery::And(Box::new(sym_query), Box::new(arom_query)))
    }

    /// Parse a bracket atom `[expr]`, including an optional `:N` atom map number.
    /// Returns `(AtomQuery, atom_map)`.
    fn parse_bracket_atom(&mut self) -> Result<(AtomQuery, Option<u16>), SmartsError> {
        let bracket_pos = self.pos;
        self.advance(); // consume '['

        // Daylight/OpenSMARTS exception: a bracket atom whose whole expression
        // is `H` — optionally with an isotope before it and a charge and/or
        // atom map after it (`[H]`, `[2H]`, `[H+]`, `[H:1]`) — is a hydrogen
        // *atom*, not an H-count primitive; `[*H]`, `[H1]`, `[C;H]` keep the
        // count meaning. Issue #734: SMIRKS such as `[c:1][H]>>[c:1]O` rely on
        // this reading.
        let expr = if let Some(expr) = self.try_parse_hydrogen_atom() {
            expr
        } else {
            self.parse_expr()?
        };

        // Optional atom map number: `[O;D1;H0:3]` → atom_map = Some(3).
        // The `:` is metadata only and does not affect matching.
        // A bare `:` with no following digit (e.g. `[C:]`) is an error.
        let atom_map = if self.peek() == Some(b':') {
            let colon_pos = self.pos;
            self.advance(); // consume ':'
            if self.peek().is_some_and(|c| c.is_ascii_digit()) {
                // Parse digits as u16, clamped at u16::MAX via checked arithmetic.
                let mut val: u32 = 0;
                while let Some(d) = self.peek().filter(|c| c.is_ascii_digit()) {
                    self.advance();
                    val = val.saturating_mul(10).saturating_add((d - b'0') as u32);
                }
                Some(val.min(u16::MAX as u32) as u16)
            } else {
                return Err(SmartsError::UnexpectedChar(':', colon_pos));
            }
        } else {
            None
        };

        match self.peek() {
            Some(b']') => {
                self.advance(); // consume ']'
            }
            _ => return Err(SmartsError::UnclosedBracket(bracket_pos)),
        }

        Ok((expr, atom_map))
    }

    /// `[H]`-form hydrogen atom (see `parse_bracket_atom`). Consumes the
    /// isotope, `H` and charge when the form matches, else consumes nothing.
    fn try_parse_hydrogen_atom(&mut self) -> Option<AtomQuery> {
        let mut pos = self.pos;
        let mut isotope: Option<u16> = None;
        let mut mass: u32 = 0;
        while let Some(d) = self.src.get(pos).filter(|b| b.is_ascii_digit()) {
            mass = mass.saturating_mul(10).saturating_add((d - b'0') as u32);
            isotope = Some(mass.min(u16::MAX as u32) as u16);
            pos += 1;
        }
        if self.src.get(pos) != Some(&b'H') {
            return None;
        }
        pos += 1;
        let mut charge: i8 = 0;
        if let Some(&sign @ (b'+' | b'-')) = self.src.get(pos) {
            pos += 1;
            let mut n: i8 = 1;
            if let Some(d) = self.src.get(pos).filter(|b| b.is_ascii_digit()) {
                n = (d - b'0') as i8;
                pos += 1;
            } else {
                while self.src.get(pos) == Some(&sign) && n < i8::MAX {
                    n += 1;
                    pos += 1;
                }
            }
            charge = if sign == b'+' { n } else { -n };
        }
        if !matches!(self.src.get(pos), Some(b']') | Some(b':')) {
            return None;
        }
        self.pos = pos;
        let mut expr = AtomQuery::And(
            Box::new(AtomQuery::Primitive(AtomPrimitive::Symbol("H".to_string()))),
            Box::new(AtomQuery::Primitive(AtomPrimitive::Aromatic(false))),
        );
        if let Some(mass) = isotope {
            expr = AtomQuery::And(
                Box::new(AtomQuery::Primitive(AtomPrimitive::Isotope(mass))),
                Box::new(expr),
            );
        }
        if charge != 0 {
            expr = AtomQuery::And(
                Box::new(expr),
                Box::new(AtomQuery::Primitive(AtomPrimitive::Charge(charge))),
            );
        }
        Some(expr)
    }

    // -- expression grammar (inside brackets) --------------------------------
    //
    // Precedence (lowest to highest):
    //   low_and  (';')
    //   or       (',')
    //   high_and ('&' or juxtaposition)
    //   unary    ('!')
    //   primitive

    fn parse_expr(&mut self) -> Result<AtomQuery, SmartsError> {
        self.expr_operators = 0;
        self.parse_low_and()
    }

    /// Low-precedence AND: `or (';' or)*`
    fn parse_low_and(&mut self) -> Result<AtomQuery, SmartsError> {
        let mut left = self.parse_or()?;
        while self.peek() == Some(b';') {
            self.advance(); // consume ';'
            self.operator()?;
            let right = self.parse_or()?;
            left = AtomQuery::And(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    /// OR: `high_and (',' high_and)*`
    fn parse_or(&mut self) -> Result<AtomQuery, SmartsError> {
        let mut left = self.parse_high_and()?;
        while self.peek() == Some(b',') {
            self.advance(); // consume ','
            self.operator()?;
            let right = self.parse_high_and()?;
            left = AtomQuery::Or(Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    /// High-precedence AND: `unary ('&'? unary)*`
    fn parse_high_and(&mut self) -> Result<AtomQuery, SmartsError> {
        let mut left = self.parse_unary()?;
        loop {
            // Check whether the next character could start another unary expression,
            // either with an explicit '&' or by juxtaposition.
            let explicit_and = self.peek() == Some(b'&');
            if explicit_and {
                self.advance(); // consume '&'
            }

            // Check whether there is a next primitive/unary.
            if self.can_start_primitive() {
                self.operator()?;
                let right = self.parse_unary()?;
                left = AtomQuery::And(Box::new(left), Box::new(right));
            } else if explicit_and {
                // '&' with no following operand is an error.
                return Err(SmartsError::UnexpectedEnd);
            } else {
                break;
            }
        }
        Ok(left)
    }

    /// Returns true if the current position can start a unary/primitive expression.
    fn can_start_primitive(&self) -> bool {
        match self.peek() {
            Some(b'!') => true,
            Some(b'#') => true,
            Some(b'a') | Some(b'A') => true,
            Some(b'+') | Some(b'-') => true,
            Some(b'H') => true,
            Some(b'D') => true,
            Some(b'r') => true,
            Some(b'R') => true,
            // Any-ring size `[kN]` (RDKit PR #9172) — distinct from `[rN]`'s
            // smallest-ring semantics, see the `[rN]`/`[kN]` split below.
            Some(b'k') => true,
            Some(b'*') => true,
            // Recursive SMARTS `$(...)`.
            Some(b'$') => true,
            // Valence `[vN]`, ring-bond count `[xN]`, hybridization `[^N]`.
            Some(b'v') | Some(b'x') | Some(b'^') => true,
            // Isotope mass number `[13C]`, `[2H]`.
            Some(c) if c.is_ascii_digit() => true,
            // Chirality `[@]`, `[@@]`.
            Some(b'@') => true,
            // Uppercase element symbol — check it's not a stop character.
            Some(c) if c.is_ascii_uppercase() => true,
            // Lowercase element symbol (but not 'a' already handled).
            Some(c) if c.is_ascii_lowercase() => true,
            _ => false,
        }
    }

    /// Unary: `'!' unary | primitive`
    fn parse_unary(&mut self) -> Result<AtomQuery, SmartsError> {
        if self.peek() == Some(b'!') {
            self.advance(); // consume '!'
            self.operator()?;
            let inner = if self.isotope_starts_a_unit() {
                // As in RDKit, `!13C` negates the isotope and the atom
                // together: every atom but carbon-13.
                let isotope = self.parse_primitive()?;
                AtomQuery::And(Box::new(isotope), Box::new(self.parse_primitive()?))
            } else {
                self.parse_unary()?
            };
            return Ok(AtomQuery::Not(Box::new(inner)));
        }
        self.parse_primitive()
    }

    /// True when the input is isotope digits directly followed by another
    /// primitive (not `*`, an operator or the end of the atom).
    fn isotope_starts_a_unit(&self) -> bool {
        let digits = self.src[self.pos..]
            .iter()
            .take_while(|b| b.is_ascii_digit())
            .count();
        digits > 0
            && self
                .src
                .get(self.pos + digits)
                .is_some_and(|&c| c == b'#' || c.is_ascii_alphabetic())
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests;
