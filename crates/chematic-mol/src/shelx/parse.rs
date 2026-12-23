//! SHELX `.ins` / `.res` reader.

use chematic_core::Element;

use super::{ShelxAtom, ShelxCell, ShelxDocument, ShelxError, ShelxLimits, error};

/// Read a SHELX file with default limits.
pub fn parse_shelx(input: &str) -> Result<ShelxDocument, ShelxError> {
    parse_shelx_with_limits(input, &ShelxLimits::default())
}

/// SHELXL instruction names (first four characters). A card that starts
/// with one of these is an instruction, anything else with an `SFAC` number
/// and coordinates is an atom.
const INSTRUCTIONS: &[&str] = &[
    "TITL", "CELL", "ZERR", "LATT", "SYMM", "SFAC", "DISP", "UNIT", "LAUE", "REM", "MORE", "TIME",
    "END", "HKLF", "OMIT", "SHEL", "BASF", "TWIN", "EXTI", "SWAT", "HOPE", "MERG", "SPEC", "RESI",
    "MOVE", "ANIS", "AFIX", "HFIX", "FRAG", "FEND", "EXYZ", "EADP", "EQIV", "CONN", "PART", "BIND",
    "FREE", "DFIX", "DANG", "BUMP", "SAME", "SADI", "CHIV", "FLAT", "DELU", "SIMU", "DEFS", "ISOR",
    "NCSY", "SUMP", "L.S.", "CGLS", "BLOC", "DAMP", "STIR", "WGHT", "FVAR", "BOND", "CONF", "MPLA",
    "RTAB", "HTAB", "LIST", "ACTA", "SIZE", "TEMP", "WPDB", "FMAP", "GRID", "PLAN", "MOLE", "RIGU",
    "XNPD", "ABIN", "ANSC", "ANSR", "NEUT", "PRIG", "WIGL", "SPIN", "STAG", "BEDE", "LONE",
];

fn is_instruction(word: &str) -> bool {
    let upper = word.to_ascii_uppercase();
    // A word cut inside a character is no instruction.
    let key = if upper.len() > 4 {
        upper.get(..4).unwrap_or(&upper)
    } else {
        &upper[..]
    };
    INSTRUCTIONS.contains(&key)
}

fn number(token: &str, line: usize) -> Result<f64, ShelxError> {
    // SHELX allows an esd in parentheses on some cards, e.g. 7.123(2).
    let token = token.split('(').next().unwrap_or(token);
    let value: f64 = token
        .parse()
        .map_err(|_| error(line, format!("invalid number '{token}'")))?;
    if value.is_finite() {
        Ok(value)
    } else {
        Err(error(line, format!("non-finite number '{token}'")))
    }
}

/// Element symbol from an `SFAC` token (any case).
fn sfac_element(token: &str) -> Option<Element> {
    let mut chars = token.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let symbol: String = std::iter::once(first)
        .chain(chars.map(|c| c.to_ascii_lowercase()))
        .collect();
    match symbol.as_str() {
        "D" | "T" => Some(Element::H),
        _ => Element::from_symbol(&symbol),
    }
}

/// Read a SHELX file. Every physical line is kept. Malformed `CELL`,
/// `LATT`, `SFAC` or atom cards, and unknown `SFAC` elements, are refused
/// with their line number.
pub fn parse_shelx_with_limits(
    input: &str,
    limits: &ShelxLimits,
) -> Result<ShelxDocument, ShelxError> {
    if input.len() > limits.max_input_bytes {
        return Err(error(0, "input byte limit exceeded"));
    }
    let trailing_newline = input.ends_with('\n');
    let body = input.strip_suffix('\n').unwrap_or(input);
    let lines: Vec<String> = if body.is_empty() && !trailing_newline {
        Vec::new()
    } else {
        body.split('\n')
            .map(|l| l.strip_suffix('\r').unwrap_or(l).to_string())
            .collect()
    };
    let mut doc = ShelxDocument {
        lines: Vec::new(),
        trailing_newline,
        title: None,
        cell: None,
        zerr: None,
        latt: 1,
        symm: Vec::new(),
        sfac: Vec::new(),
        fvar: Vec::new(),
        atoms: Vec::new(),
        q_peaks: Vec::new(),
    };
    let (mut part, mut afix) = (0, 0);
    let mut index = 0;
    while index < lines.len() {
        let start = index + 1;
        // Join `=` continuation lines into one card.
        let mut card = strip_comment(&lines[index]).to_string();
        while card.trim_end().ends_with('=') && index + 1 < lines.len() {
            let trimmed = card.trim_end();
            card = format!(
                "{} {}",
                &trimmed[..trimmed.len() - 1],
                strip_comment(&lines[index + 1])
            );
            index += 1;
        }
        index += 1;
        if lines[start - 1].starts_with([' ', '\t']) {
            // SHELXL treats a line that starts with a blank (and is not the
            // continuation of an `=` line, joined above) as a comment.
            continue;
        }
        let words: Vec<&str> = card.split_whitespace().collect();
        let Some(&first) = words.first() else {
            continue;
        };
        if first.eq_ignore_ascii_case("END") {
            break;
        }
        if is_instruction(first) {
            instruction(&mut doc, &words, &card, start, &mut part, &mut afix)?;
            continue;
        }
        let atom = atom(&words, start, part, afix)?;
        let is_q = first.len() > 1
            && first.as_bytes()[0].eq_ignore_ascii_case(&b'Q')
            && first[1..].bytes().all(|b| b.is_ascii_digit());
        if is_q {
            doc.q_peaks.push(atom);
        } else {
            if doc.atoms.len() >= limits.max_atoms {
                return Err(error(start, "atom limit exceeded"));
            }
            doc.atoms.push(atom);
        }
    }
    doc.lines = lines;
    Ok(doc)
}

/// Text before a `!` comment.
fn strip_comment(line: &str) -> &str {
    line.split('!').next().unwrap_or("")
}

fn instruction(
    doc: &mut ShelxDocument,
    words: &[&str],
    card: &str,
    line: usize,
    part: &mut i32,
    afix: &mut i32,
) -> Result<(), ShelxError> {
    let keyword = words[0].to_ascii_uppercase();
    let numbers = |from: usize| -> Result<Vec<f64>, ShelxError> {
        words[from..].iter().map(|t| number(t, line)).collect()
    };
    let integer = |name: &str| -> Result<i32, ShelxError> {
        let token = words.get(1).copied().unwrap_or("0");
        let value = number(token, line)?;
        if value.fract() != 0.0 {
            return Err(error(line, format!("{name} needs an integer")));
        }
        Ok(value as i32)
    };
    match keyword.as_str() {
        "TITL" => {
            let text = card.trim_start();
            doc.title = Some(text.get(4..).unwrap_or("").trim().to_string());
        }
        "CELL" => {
            let values = numbers(1)?;
            let [wavelength, a, b, c, alpha, beta, gamma]: [f64; 7] = values
                .try_into()
                .map_err(|_| error(line, "CELL needs a wavelength and six parameters"))?;
            doc.cell = Some(ShelxCell {
                wavelength,
                parameters: [a, b, c, alpha, beta, gamma],
            });
        }
        "ZERR" => doc.zerr = Some(numbers(1)?),
        "LATT" => {
            let latt = integer("LATT")?;
            if latt == 0 || latt.abs() > 7 {
                return Err(error(line, "LATT must be ±1..±7"));
            }
            doc.latt = latt;
        }
        "SYMM" => doc.symm.push(card.trim_start()[4..].trim().to_string()),
        "SFAC" => sfac(doc, words, line)?,
        "FVAR" => doc.fvar.extend(numbers(1)?),
        "PART" => *part = integer("PART")?,
        "AFIX" => *afix = integer("AFIX")?,
        _ => {}
    }
    Ok(())
}

/// `SFAC El El …` (short form) or `SFAC El a1 b1 … c f' f" mu r wt`
/// (long form: one element followed by at least ten numbers).
fn sfac(doc: &mut ShelxDocument, words: &[&str], line: usize) -> Result<(), ShelxError> {
    let rest = &words[1..];
    let long_form = rest.len() >= 11 && rest[1..].iter().all(|t| number(t, line).is_ok());
    let symbols = if long_form { &rest[..1] } else { rest };
    for token in symbols {
        let element = sfac_element(token)
            .ok_or_else(|| error(line, format!("SFAC element '{token}' is unknown")))?;
        doc.sfac.push(element);
    }
    Ok(())
}

fn atom(words: &[&str], line: usize, part: i32, afix: i32) -> Result<ShelxAtom, ShelxError> {
    if words.len() < 5 {
        return Err(error(
            line,
            format!(
                "'{}' is neither an instruction nor an atom (name sfac x y z …)",
                words[0]
            ),
        ));
    }
    let sfac = words[1].parse::<usize>().map_err(|_| {
        error(
            line,
            format!("atom {} has an invalid SFAC number", words[0]),
        )
    })?;
    let values: Vec<f64> = words[2..]
        .iter()
        .map(|t| number(t, line))
        .collect::<Result<_, _>>()?;
    if values.len() > 3 + 1 + 6 {
        return Err(error(
            line,
            format!("atom {} has too many numbers", words[0]),
        ));
    }
    Ok(ShelxAtom {
        name: words[0].to_string(),
        sfac,
        coded_xyz: [values[0], values[1], values[2]],
        coded_occupancy: values.get(3).copied().unwrap_or(11.0),
        u: values.get(4..).map(<[f64]>::to_vec).unwrap_or_default(),
        part,
        afix,
        line,
    })
}
