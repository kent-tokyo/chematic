//! Space-group settings and their symmetry operations.
//!
//! A table of the 530 Hall-symbol settings listed in International Tables
//! for Crystallography Vol. B (Table A1.4.2.7), plus 34 common non-standard
//! settings, maps Hermann-Mauguin names, IT numbers and Hall symbols to a
//! setting. Operations are generated from the Hall symbol (S. R. Hall,
//! Acta Cryst. A37 (1981) 517-525) and closed into the full group, lattice
//! centring included. The table entries and every setting's operation set
//! were checked against gemmi 0.7.5 (see `space_group/tests.rs`).
//!
//! Lookup is fail-closed. A name that fits more than one setting (the two
//! origin choices of `P n -3`, or the hexagonal and rhombohedral axes of
//! `R -3`) is reported as [`SpaceGroupError::Ambiguous`] with every
//! candidate, so the caller decides.
//!
//! ```
//! use chematic_mol::space_group::find_space_group;
//!
//! let sg = find_space_group("P 21/c").unwrap();
//! assert_eq!(sg.number, 14);
//! assert_eq!(sg.hall, "-P 2ybc");
//! let ops: Vec<String> = sg.operations().iter().map(|op| op.to_xyz()).collect();
//! assert_eq!(ops, ["x,y,z", "-x,y+1/2,-z+1/2", "-x,-y,-z", "x,-y+1/2,z+1/2"]);
//! ```

mod table;
#[cfg(test)]
mod tests;

/// One space-group setting.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct SpaceGroup {
    /// International Tables number, 1-230.
    pub number: u16,
    /// Full Hermann-Mauguin symbol, e.g. `"P 1 21/c 1"`.
    pub hm: &'static str,
    /// Setting extension: `"1"`/`"2"` (origin choice), `"H"`/`"R"`
    /// (hexagonal/rhombohedral axes), or `""`.
    pub ext: &'static str,
    /// Hall symbol, e.g. `"-P 2ybc"`.
    pub hall: &'static str,
    /// Short Hermann-Mauguin symbol without spaces, e.g. `"P21/c"`.
    pub short_name: &'static str,
    /// Number of operations per unit cell, centring included.
    pub order: usize,
    /// `true` for the 530 settings of International Tables Vol. B.
    pub standard_setting: bool,
}

impl SpaceGroup {
    /// Hermann-Mauguin symbol with the setting extension, e.g. `"P n -3:2"`.
    pub fn xhm(&self) -> String {
        if self.ext.is_empty() {
            self.hm.to_string()
        } else {
            format!("{}:{}", self.hm, self.ext)
        }
    }

    /// The full operation list, identity first.
    pub fn operations(&self) -> Vec<SymmetryOperation> {
        hall_symbol_operations(self.hall).expect("table Hall symbols are valid")
    }
}

/// One symmetry operation `x' = rotation * x + translation`, in fractional
/// coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[non_exhaustive]
pub struct SymmetryOperation {
    /// Rotation part, rows map to x', y', z'.
    pub rotation: [[i8; 3]; 3],
    /// Translation in 1/24 units, each in `0..24`.
    pub translation_24ths: [u8; 3],
}

impl SymmetryOperation {
    const IDENTITY: SymmetryOperation = SymmetryOperation {
        rotation: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        translation_24ths: [0; 3],
    };

    /// Translation as fractions.
    pub fn translation(&self) -> [f64; 3] {
        self.translation_24ths.map(|t| f64::from(t) / 24.0)
    }

    /// Apply to a fractional coordinate (not wrapped into the cell).
    pub fn apply(&self, frac: [f64; 3]) -> [f64; 3] {
        let t = self.translation();
        let mut out = [0.0; 3];
        for (i, o) in out.iter_mut().enumerate() {
            *o = t[i]
                + (0..3)
                    .map(|j| f64::from(self.rotation[i][j]) * frac[j])
                    .sum::<f64>();
        }
        out
    }

    /// CIF-style coordinate triplet, e.g. `"-x+1/2,y+1/2,-z+1/2"`.
    pub fn to_xyz(&self) -> String {
        let mut rows = Vec::with_capacity(3);
        for i in 0..3 {
            let mut s = String::new();
            for (j, var) in ['x', 'y', 'z'].iter().enumerate() {
                match self.rotation[i][j] {
                    0 => {}
                    1 => {
                        if !s.is_empty() {
                            s.push('+');
                        }
                        s.push(*var);
                    }
                    -1 => {
                        s.push('-');
                        s.push(*var);
                    }
                    k => s.push_str(&format!("{k:+}{var}")),
                }
            }
            let t = u32::from(self.translation_24ths[i]);
            if t != 0 {
                let g = gcd(t, 24);
                s.push_str(&format!("+{}/{}", t / g, 24 / g));
            }
            if s.is_empty() {
                s.push('0');
            }
            rows.push(s);
        }
        rows.join(",")
    }

    /// `(W1, t1)(W2, t2) = (W1 W2, W1 t2 + t1)`; `None` when a rotation
    /// entry leaves `-1..=1` (never the case inside a space group).
    fn compose(&self, other: &SymmetryOperation) -> Option<SymmetryOperation> {
        let mut rotation = [[0i8; 3]; 3];
        let mut translation = [0u8; 3];
        for i in 0..3 {
            for (j, slot) in rotation[i].iter_mut().enumerate() {
                let v: i32 = (0..3)
                    .map(|k| i32::from(self.rotation[i][k]) * i32::from(other.rotation[k][j]))
                    .sum();
                if !(-1..=1).contains(&v) {
                    return None;
                }
                *slot = v as i8;
            }
            let t: i32 = i32::from(self.translation_24ths[i])
                + (0..3)
                    .map(|k| i32::from(self.rotation[i][k]) * i32::from(other.translation_24ths[k]))
                    .sum::<i32>();
            translation[i] = t.rem_euclid(24) as u8;
        }
        Some(SymmetryOperation {
            rotation,
            translation_24ths: translation,
        })
    }
}

fn gcd(a: u32, b: u32) -> u32 {
    if b == 0 { a } else { gcd(b, a % b) }
}

/// Why a lookup or a Hall symbol failed.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SpaceGroupError {
    /// No setting has this name or number.
    Unknown {
        /// The name or number as given.
        name: String,
    },
    /// More than one setting fits; the caller must pick one.
    Ambiguous {
        /// The name or number as given.
        name: String,
        /// Every fitting setting, in table order.
        candidates: Vec<&'static SpaceGroup>,
    },
    /// Two declarations of one structure name different groups.
    Conflicting {
        /// The first declaration (Hall symbol or name).
        first: String,
        /// The declaration that disagrees with it.
        second: String,
    },
    /// The Hall symbol could not be parsed.
    InvalidHallSymbol {
        /// The symbol as given.
        symbol: String,
        /// What was wrong.
        reason: String,
    },
}

impl core::fmt::Display for SpaceGroupError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Unknown { name } => write!(f, "unknown space group '{name}'"),
            Self::Ambiguous { name, candidates } => {
                let list: Vec<String> = candidates.iter().map(|c| c.xhm()).collect();
                write!(
                    f,
                    "space group '{name}' fits several settings: {}",
                    list.join(", ")
                )
            }
            Self::Conflicting { first, second } => {
                write!(f, "space group '{first}' disagrees with '{second}'")
            }
            Self::InvalidHallSymbol { symbol, reason } => {
                write!(f, "invalid Hall symbol '{symbol}': {reason}")
            }
        }
    }
}

impl std::error::Error for SpaceGroupError {}

/// Every setting in the table: the 530 standard ones first, in
/// International Tables order, then the non-standard extras.
pub fn space_groups() -> &'static [SpaceGroup] {
    table::TABLE
}

fn normalize_name(name: &str) -> String {
    let lower = name.trim().to_ascii_lowercase().replace('_', " ");
    // `P2(1)/c` -> `P21/c`
    let bytes: Vec<char> = lower.chars().collect();
    let mut out = String::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if i + 2 < bytes.len()
            && bytes[i] == '('
            && bytes[i + 1].is_ascii_digit()
            && bytes[i + 2] == ')'
            && out.chars().last().is_some_and(|c| c.is_ascii_digit())
        {
            out.push(bytes[i + 1]);
            i += 3;
            continue;
        }
        if !bytes[i].is_whitespace() {
            out.push(bytes[i]);
        }
        i += 1;
    }
    out
}

/// Hall symbols in CIFs sometimes use `_` for spaces.
fn normalize_hall(symbol: &str) -> String {
    symbol
        .replace('_', " ")
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
}

fn unique_or_error(
    name: &str,
    candidates: Vec<&'static SpaceGroup>,
) -> Result<&'static SpaceGroup, SpaceGroupError> {
    match candidates.len() {
        0 => Err(SpaceGroupError::Unknown {
            name: name.to_string(),
        }),
        1 => Ok(candidates[0]),
        _ => Err(SpaceGroupError::Ambiguous {
            name: name.to_string(),
            candidates,
        }),
    }
}

/// Find a setting by Hermann-Mauguin name: full (`"P 1 21/c 1"`), short
/// (`"P21/c"`), with a setting extension (`"P n -3:2"`, `"R -3:H"`), with
/// any spacing or case, and with subscripts in parentheses (`"P2(1)/c"`).
/// Hall symbols are not names: use [`find_space_group_by_hall`].
pub fn find_space_group(name: &str) -> Result<&'static SpaceGroup, SpaceGroupError> {
    let key = normalize_name(name);
    let candidates: Vec<&'static SpaceGroup> = table::TABLE
        .iter()
        .filter(|sg| {
            normalize_name(sg.hm) == key
                || normalize_name(sg.short_name) == key
                || normalize_name(&sg.xhm()) == key
        })
        .collect();
    unique_or_error(name, candidates)
}

/// Find the standard setting of an IT number. Fails with
/// [`SpaceGroupError::Ambiguous`] when the number has several settings in
/// the table (most numbers below 195): a number alone does not say which.
pub fn find_space_group_by_number(number: u16) -> Result<&'static SpaceGroup, SpaceGroupError> {
    let candidates: Vec<&'static SpaceGroup> = table::TABLE
        .iter()
        .filter(|sg| sg.standard_setting && sg.number == number)
        .collect();
    unique_or_error(&number.to_string(), candidates)
}

/// Find the table setting whose Hall symbol is `symbol` (spacing ignored).
/// A valid Hall symbol that is not in the table still has operations:
/// see [`hall_symbol_operations`].
pub fn find_space_group_by_hall(symbol: &str) -> Option<&'static SpaceGroup> {
    let key = normalize_hall(symbol);
    table::TABLE
        .iter()
        .find(|sg| sg.hall == key || normalize_hall(sg.hall) == key)
}

// ---------------------------------------------------------------------------
// Hall symbol parsing
// ---------------------------------------------------------------------------

type Mat = [[i8; 3]; 3];

fn rotation(n: u8, axis: char) -> Option<Mat> {
    Some(match (axis, n) {
        (_, 1) => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        ('z', 2) => [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        ('z', 3) => [[0, -1, 0], [1, -1, 0], [0, 0, 1]],
        ('z', 4) => [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        ('z', 6) => [[1, -1, 0], [1, 0, 0], [0, 0, 1]],
        ('x', 2) => [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
        ('x', 3) => [[1, 0, 0], [0, 0, -1], [0, 1, -1]],
        ('x', 4) => [[1, 0, 0], [0, 0, -1], [0, 1, 0]],
        ('x', 6) => [[1, 0, 0], [0, 1, -1], [0, 1, 0]],
        ('y', 2) => [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
        ('y', 3) => [[-1, 0, 1], [0, 1, 0], [-1, 0, 0]],
        ('y', 4) => [[0, 0, 1], [0, 1, 0], [-1, 0, 0]],
        ('y', 6) => [[0, 0, 1], [0, 1, 0], [-1, 0, 1]],
        ('*', 3) => [[0, 0, 1], [1, 0, 0], [0, 1, 0]],
        _ => return None,
    })
}

/// Two-fold rotation about a face diagonal perpendicular to `reference`.
fn diagonal_twofold(prime: char, reference: char) -> Mat {
    match (reference, prime) {
        ('x', '\'') => [[-1, 0, 0], [0, 0, -1], [0, -1, 0]],
        ('x', _) => [[-1, 0, 0], [0, 0, 1], [0, 1, 0]],
        ('y', '\'') => [[0, 0, -1], [0, -1, 0], [-1, 0, 0]],
        ('y', _) => [[0, 0, 1], [0, -1, 0], [1, 0, 0]],
        (_, '\'') => [[0, -1, 0], [-1, 0, 0], [0, 0, -1]],
        _ => [[0, 1, 0], [1, 0, 0], [0, 0, -1]],
    }
}

fn hall_error(symbol: &str, reason: impl Into<String>) -> SpaceGroupError {
    SpaceGroupError::InvalidHallSymbol {
        symbol: symbol.to_string(),
        reason: reason.into(),
    }
}

/// Parse a Hall symbol and return the full operation list (centring and
/// any origin shift applied), identity first, then in generation order.
pub fn hall_symbol_operations(symbol: &str) -> Result<Vec<SymmetryOperation>, SpaceGroupError> {
    let normalized = normalize_hall(symbol);
    let (body, shift) = split_origin_shift(symbol, &normalized)?;
    let mut tokens = body.split_whitespace();
    let lattice_token = tokens
        .next()
        .ok_or_else(|| hall_error(symbol, "empty symbol"))?;
    let (centric, lattice) = match lattice_token.strip_prefix('-') {
        Some(rest) => (true, rest),
        None => (false, lattice_token),
    };
    let centring = lattice_centring(symbol, lattice)?;
    let mut generators: Vec<SymmetryOperation> = Vec::new();
    let mut previous: Option<(u8, char)> = None;
    for (index, token) in tokens.enumerate() {
        if index >= 4 {
            return Err(hall_error(symbol, "more than four matrix symbols"));
        }
        let (op, n, axis) = matrix_symbol(symbol, token, index, previous)?;
        generators.push(op);
        previous = Some((n, axis));
    }
    if previous.is_none() {
        return Err(hall_error(symbol, "no matrix symbol"));
    }
    if let Some(v) = shift {
        // Origin shift by V: (W, t) -> (W, t + V - W V).
        for g in &mut generators {
            for i in 0..3 {
                let wv: i32 = (0..3).map(|j| i32::from(g.rotation[i][j]) * v[j]).sum();
                let t = i32::from(g.translation_24ths[i]) + v[i] - wv;
                g.translation_24ths[i] = t.rem_euclid(24) as u8;
            }
        }
    }
    // Matrix symbols first, then the inversion, then centring, so the
    // operation list reads like International Tables (and gemmi). The
    // inversion moves with the origin (t = V + V); centring does not.
    if centric {
        let mut inversion = SymmetryOperation {
            rotation: [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
            translation_24ths: [0; 3],
        };
        if let Some(v) = shift {
            inversion.translation_24ths = v.map(|t| (2 * t).rem_euclid(24) as u8);
        }
        generators.push(inversion);
    }
    generators.extend(centring.iter().map(|t| SymmetryOperation {
        translation_24ths: *t,
        ..SymmetryOperation::IDENTITY
    }));
    close_group(symbol, &generators)
}

/// Split `"P 61 2 (0 0 -1)"` into the body and the shift in 1/24 units.
fn split_origin_shift<'a>(
    symbol: &str,
    text: &'a str,
) -> Result<(&'a str, Option<[i32; 3]>), SpaceGroupError> {
    let Some(p) = text.find('(') else {
        return Ok((text, None));
    };
    let close = text
        .rfind(')')
        .filter(|&c| c > p && text[c + 1..].trim().is_empty())
        .ok_or_else(|| hall_error(symbol, "unclosed origin shift"))?;
    let parts: Vec<&str> = text[p + 1..close].split_whitespace().collect();
    if parts.len() != 3 {
        return Err(hall_error(symbol, "origin shift needs three numbers"));
    }
    let mut v = [0i32; 3];
    for (slot, part) in v.iter_mut().zip(parts) {
        let n: i32 = part
            .parse()
            .map_err(|_| hall_error(symbol, format!("bad origin shift '{part}'")))?;
        if n.abs() > 24 {
            return Err(hall_error(symbol, "origin shift out of range"));
        }
        *slot = n * 2; // twelfths -> 24ths
    }
    Ok((&text[..p], Some(v)))
}

fn lattice_centring(symbol: &str, lattice: &str) -> Result<&'static [[u8; 3]], SpaceGroupError> {
    Ok(match lattice.to_ascii_uppercase().as_str() {
        "P" => &[],
        "A" => &[[0, 12, 12]],
        "B" => &[[12, 0, 12]],
        "C" => &[[12, 12, 0]],
        "I" => &[[12, 12, 12]],
        "R" => &[[16, 8, 8], [8, 16, 16]],
        "S" => &[[8, 8, 16], [16, 16, 8]],
        "T" => &[[8, 16, 8], [16, 8, 16]],
        "F" => &[[0, 12, 12], [12, 0, 12], [12, 12, 0]],
        other => return Err(hall_error(symbol, format!("unknown lattice '{other}'"))),
    })
}

/// Default axis of the `index`-th matrix symbol (Hall 1981, Table 3).
fn default_axis(index: usize, n: u8, previous: Option<(u8, char)>) -> Option<char> {
    match (index, n, previous) {
        (0, _, _) => Some('z'),
        (1, 2, Some((2 | 4, _))) => Some('x'),
        (1, 2, Some((3 | 6, _))) => Some('\''),
        (2, 3, _) => Some('*'),
        (_, 1, _) => Some('z'),
        _ => None,
    }
}

/// One matrix symbol such as `-4bd`, `2"`, `3*` or `61`.
fn matrix_symbol(
    symbol: &str,
    token: &str,
    index: usize,
    previous: Option<(u8, char)>,
) -> Result<(SymmetryOperation, u8, char), SpaceGroupError> {
    let mut chars = token.chars().peekable();
    let improper = chars.next_if_eq(&'-').is_some();
    let n = chars
        .next()
        .and_then(|c| c.to_digit(10))
        .filter(|d| matches!(d, 1 | 2 | 3 | 4 | 6))
        .ok_or_else(|| hall_error(symbol, format!("bad rotation in '{token}'")))? as u8;
    let mut axis: Option<char> = None;
    let mut screw: Option<u8> = None;
    let mut translation = [0i32; 3];
    for c in chars {
        let add: [i32; 3] = match c {
            'x' | 'y' | 'z' | '\'' | '"' | '*' if axis.is_none() => {
                axis = Some(c);
                continue;
            }
            '1'..='5' if screw.is_none() => {
                screw = Some(c as u8 - b'0');
                continue;
            }
            'a' => [12, 0, 0],
            'b' => [0, 12, 0],
            'c' => [0, 0, 12],
            'n' => [12, 12, 12],
            'u' => [6, 0, 0],
            'v' => [0, 6, 0],
            'w' => [0, 0, 6],
            'd' => [6, 6, 6],
            _ => return Err(hall_error(symbol, format!("unexpected '{c}' in '{token}'"))),
        };
        (0..3).for_each(|i| translation[i] += add[i]);
    }
    let axis = match axis.or_else(|| default_axis(index, n, previous)) {
        Some(a) => a,
        None => return Err(hall_error(symbol, format!("no default axis for '{token}'"))),
    };
    let rot = if matches!(axis, '\'' | '"') {
        if n != 2 {
            return Err(hall_error(symbol, "face diagonal needs a 2-fold axis"));
        }
        let reference = previous
            .map(|(_, a)| a)
            .filter(|a| matches!(a, 'x' | 'y'))
            .unwrap_or('z');
        diagonal_twofold(axis, reference)
    } else {
        rotation(n, axis)
            .ok_or_else(|| hall_error(symbol, format!("no {n}-fold rotation about {axis}")))?
    };
    if let Some(s) = screw {
        let axis_index = match axis {
            'x' => 0,
            'y' => 1,
            'z' => 2,
            _ => return Err(hall_error(symbol, "screw needs a principal axis")),
        };
        if s >= n {
            return Err(hall_error(symbol, format!("bad screw in '{token}'")));
        }
        translation[axis_index] += 24 * i32::from(s) / i32::from(n);
    }
    let rot = if improper {
        rot.map(|r| r.map(|v| -v))
    } else {
        rot
    };
    let op = SymmetryOperation {
        rotation: rot,
        translation_24ths: translation.map(|t| t.rem_euclid(24) as u8),
    };
    Ok((op, n, axis))
}

const MAX_GROUP_ORDER: usize = 192;

fn close_group(
    symbol: &str,
    generators: &[SymmetryOperation],
) -> Result<Vec<SymmetryOperation>, SpaceGroupError> {
    let mut ops = vec![SymmetryOperation::IDENTITY];
    let mut i = 0;
    while i < ops.len() {
        for g in generators {
            let product = g
                .compose(&ops[i])
                .ok_or_else(|| hall_error(symbol, "generators do not form a space group"))?;
            if !ops.contains(&product) {
                if ops.len() == MAX_GROUP_ORDER {
                    return Err(hall_error(symbol, "generators do not form a space group"));
                }
                ops.push(product);
            }
        }
        i += 1;
    }
    Ok(ops)
}
