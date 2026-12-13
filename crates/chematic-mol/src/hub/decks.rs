//! Hub readers and writers for quantum-chemistry input decks: GAMESS
//! (`inp`, `gamin`), GAMESS-UK (`gukin`), MOPAC internal coordinates
//! (`mopin`), and writers for Molpro (`mp`), MPQC (`mpqcin`), ADF (`adf`)
//! ACES II (`acesin`) and ZINDO (`zin`). Every deck states the structure's charge and
//! multiplicity, so an ion or a radical is set up as itself.

use std::fmt::Write as _;

use chematic_core::Element;

use super::graph::{elements, positions};
use super::read::element_from_label;
use super::write_extra::zmatrix_rows;
use super::write_more::{charge_multiplicity, first_line};
use super::{HubOptions, HubStructure};

const BOHR: f64 = 0.529_177_210_903;

type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "inp" => write_gamess,
        "gukin" => write_gukin,
        "mopin" => write_mopin,
        "mp" => write_molpro,
        "mpqcin" => write_mpqc,
        "adf" => write_adf,
        "acesin" => write_aces,
        "zin" => write_zindo,
        _ => return super::simple::writer(id),
    })
}

/// `None` when `id` is not one of these formats.
pub(super) fn read(id: &str, text: &str) -> Option<Result<Vec<HubStructure>, String>> {
    Some(
        match id {
            "inp" => read_gamess(text),
            "gukin" => read_gukin(text),
            "mopin" => read_mopin(text),
            _ => return super::cmlr::read(id, text),
        }
        .map(|s| vec![s]),
    )
}

fn title_or(s: &HubStructure, default: &str) -> String {
    let t = first_line(&s.title);
    if t.is_empty() { default.into() } else { t }
}

fn atoms(s: &HubStructure) -> Result<Vec<(Element, [f64; 3])>, String> {
    Ok(elements(s)?
        .into_iter()
        .zip(positions(s)?.iter().copied())
        .collect())
}

fn number(t: &str) -> Option<f64> {
    crate::numeric_token::parse_fortran_float(t).ok()
}

// ---------------------------------------------------------------- GAMESS

fn write_gamess(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let scf = if mult > 1 { " SCFTYP=UHF" } else { "" };
    let mut out = format!(
        " $CONTRL COORD=UNIQUE UNITS=ANGS ICHARG={charge} MULT={mult}{scf} $END\n\n $DATA\n{}\nC1\n",
        title_or(s, "chematic")
    );
    for (e, p) in atoms(s)? {
        let _ = writeln!(
            out,
            "{:<4} {:5.1} {:15.10} {:15.10} {:15.10}",
            e.symbol(),
            f64::from(e.atomic_number()),
            p[0],
            p[1],
            p[2]
        );
    }
    out.push_str(" $END\n");
    Ok(out)
}

/// `KEY=value` of a GAMESS `$GROUP`, case-insensitive.
fn group_value<'a>(group: &'a str, key: &str) -> Option<&'a str> {
    group.split_whitespace().find_map(|t| {
        let (k, v) = t.split_once('=')?;
        k.eq_ignore_ascii_case(key).then_some(v)
    })
}

/// The text of `$NAME ... $END` (without the markers).
fn gamess_group<'a>(text: &'a str, name: &str) -> Option<&'a str> {
    let upper = text.to_ascii_uppercase();
    let start = upper.find(&format!("${name}"))? + name.len() + 1;
    let end = upper[start..].find("$END")? + start;
    Some(&text[start..end])
}

fn read_gamess(text: &str) -> Result<HubStructure, String> {
    let contrl = gamess_group(text, "CONTRL").unwrap_or("");
    let coord = group_value(contrl, "COORD").unwrap_or("UNIQUE");
    if !["UNIQUE", "CART"]
        .iter()
        .any(|c| c.eq_ignore_ascii_case(coord))
    {
        return Err(format!("GAMESS: COORD={coord} is not Cartesian"));
    }
    let k = match group_value(contrl, "UNITS") {
        Some(u) if u.eq_ignore_ascii_case("BOHR") => BOHR,
        _ => 1.0,
    };
    let data = gamess_group(text, "DATA").ok_or("GAMESS: no $DATA group")?;
    let mut lines = data.lines().skip(1);
    let title = lines.next().unwrap_or("").trim().to_string();
    let symmetry = lines.next().unwrap_or("").trim();
    if !symmetry.eq_ignore_ascii_case("C1") {
        return Err(format!(
            "GAMESS: point group {symmetry:?}: only C1 $DATA lists every atom"
        ));
    }
    let mut el = Vec::new();
    let mut pos = Vec::new();
    for l in lines {
        let f: Vec<&str> = l.split_whitespace().collect();
        // Atom rows: name, nuclear charge, x, y, z; basis lines in between
        // do not have four numbers after a name.
        let Some(v) = f
            .get(1..5)
            .and_then(|n| n.iter().map(|t| number(t)).collect::<Option<Vec<f64>>>())
        else {
            continue;
        };
        let e = Element::from_atomic_number(v[0].round() as u8)
            .or_else(|| element_from_label(f[0]))
            .ok_or_else(|| format!("GAMESS: atom {:?} names no element", f[0]))?;
        el.push(e);
        pos.push([v[1] * k, v[2] * k, v[3] * k]);
    }
    if el.is_empty() {
        return Err("GAMESS: $DATA has no atoms".into());
    }
    let mut s = HubStructure::from_atoms(&el, pos, &title);
    s.charge = group_value(contrl, "ICHARG").and_then(|v| v.parse().ok());
    s.multiplicity = group_value(contrl, "MULT").and_then(|v| v.parse().ok());
    Ok(s)
}

// ---------------------------------------------------------------- GAMESS-UK

fn write_gukin(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let mut out = format!(
        "title\n{}\n\ncharge {charge}\nmult {mult}\n\ngeometry angstrom\n",
        title_or(s, "chematic")
    );
    for (e, p) in atoms(s)? {
        let _ = writeln!(
            out,
            "{:15.8} {:15.8} {:15.8} {:3}   {}",
            p[0],
            p[1],
            p[2],
            e.atomic_number(),
            e.symbol()
        );
    }
    out.push_str("end\n\nbasis 6-31G\n\nruntype scf\n\nenter\n");
    Ok(out)
}

fn read_gukin(text: &str) -> Result<HubStructure, String> {
    let lines: Vec<&str> = text.lines().collect();
    let directive = |name: &str| {
        lines.iter().find_map(|l| {
            let mut f = l.split_whitespace();
            f.next()
                .filter(|k| k.eq_ignore_ascii_case(name))
                .and_then(|_| f.next())
        })
    };
    let start = lines
        .iter()
        .position(|l| {
            l.split_whitespace()
                .next()
                .is_some_and(|k| k.eq_ignore_ascii_case("geometry"))
        })
        .ok_or("GAMESS-UK: no geometry block (z-matrix input is not read)")?;
    let units = lines[start].to_ascii_lowercase();
    let k = if units.contains("angstrom") {
        1.0
    } else {
        BOHR
    };
    let mut el = Vec::new();
    let mut pos = Vec::new();
    for l in &lines[start + 1..] {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.first().is_some_and(|t| t.eq_ignore_ascii_case("end")) {
            break;
        }
        if f.len() < 4 {
            continue;
        }
        let v: Vec<f64> = f[..4]
            .iter()
            .map(|t| number(t))
            .collect::<Option<_>>()
            .ok_or_else(|| format!("GAMESS-UK: bad geometry row {l:?}"))?;
        // A nuclear charge of 0 is a dummy or ghost centre.
        if v[3] < 0.5 {
            continue;
        }
        let e = Element::from_atomic_number(v[3].round() as u8)
            .ok_or_else(|| format!("GAMESS-UK: charge {} names no element", v[3]))?;
        el.push(e);
        pos.push([v[0] * k, v[1] * k, v[2] * k]);
    }
    if el.is_empty() {
        return Err("GAMESS-UK: geometry block has no atoms".into());
    }
    let title = lines
        .iter()
        .position(|l| l.trim().eq_ignore_ascii_case("title"))
        .and_then(|i| lines.get(i + 1))
        .map_or("", |t| t.trim());
    let mut s = HubStructure::from_atoms(&el, pos, title);
    s.charge = directive("charge").and_then(|v| v.parse().ok());
    s.multiplicity = directive("mult").and_then(|v| v.parse().ok());
    Ok(s)
}

// ---------------------------------------------------------------- MOPAC

fn write_mopin(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let spin = match mult {
        1 => "",
        2 => " DOUBLET UHF",
        3 => " TRIPLET UHF",
        4 => " QUARTET UHF",
        5 => " QUINTET UHF",
        _ => " UHF",
    };
    let charge = if charge == 0 {
        String::new()
    } else {
        format!(" CHARGE={charge}")
    };
    let keywords = s.property("mopac_keywords").map_or_else(
        || format!("PUT KEYWORDS HERE{charge}{spin}"),
        str::to_string,
    );
    let mut out = format!("{}\n{}\n\n", keywords.trim(), first_line(&s.title));
    for (i, row) in zmatrix_rows(s, o)?.iter().enumerate() {
        let v = |k: usize| row.values.get(k).copied().unwrap_or(0.0);
        let r = |k: usize| row.references.get(k).map_or(0, |&j| j + 1);
        let flag = |k: usize| usize::from(i > k);
        let _ = writeln!(
            out,
            "{:<3} {:11.6} {} {:11.6} {} {:11.6} {}  {:3} {:3} {:3}",
            row.element.symbol(),
            v(0),
            flag(0),
            v(1),
            flag(1),
            v(2),
            flag(2),
            r(0),
            r(1),
            r(2)
        );
    }
    Ok(out)
}

/// MOPAC Z-matrix rows: `El r f angle f dihedral f na nb nc`. Rows give
/// their own references; the first three may leave them 0.
fn read_mopin(text: &str) -> Result<HubStructure, String> {
    let lines: Vec<&str> = text.lines().collect();
    if lines.len() < 4 {
        return Err("MOPAC: file ends before the geometry".into());
    }
    let keywords = lines[0];
    // A keyword line ending in `+` or `&` continues on the next line.
    let skip = 3 + usize::from(keywords.trim_end().ends_with(['+', '&']));
    let mut rows = Vec::new();
    for l in &lines[skip..] {
        let f: Vec<&str> = l.split_whitespace().collect();
        if f.is_empty() || f[0] == "0" {
            break;
        }
        if f.len() < 10 {
            return Err(format!("MOPAC: short Z-matrix row {l:?}"));
        }
        let i = rows.len();
        let symbol: String = f[0].chars().take_while(char::is_ascii_alphabetic).collect();
        let element = element_from_label(&symbol)
            .ok_or_else(|| format!("MOPAC: {:?} names no element", f[0]))?;
        let mut values: Vec<f64> = [1, 3, 5]
            .iter()
            .take(i.min(3))
            .map(|&k| number(f[k]))
            .collect::<Option<_>>()
            .ok_or_else(|| format!("MOPAC: bad value in {l:?}"))?;
        // MOPAC (and Open Babel) write dihedrals in [0, 360).
        if let Some(d) = values.get_mut(2) {
            *d = (*d + 180.0).rem_euclid(360.0) - 180.0;
        }
        let given: Vec<usize> = f[7..10]
            .iter()
            .map(|t| t.parse::<usize>().ok())
            .collect::<Option<_>>()
            .ok_or_else(|| format!("MOPAC: bad reference in {l:?}"))?;
        // MOPAC's defaults for the first rows: 1; 2, 1.
        let defaults = [[0, 0, 0], [1, 0, 0], [2, 1, 0]];
        let references = (0..i.min(3))
            .map(|k| match given[k] {
                0 if i < 3 => defaults[i][k] - 1,
                0 => usize::MAX,
                j => j - 1,
            })
            .collect();
        rows.push(crate::ZMatrixRow {
            element,
            references,
            values,
        });
    }
    let p = crate::zmatrix_to_cartesian(&rows).map_err(|e| format!("MOPAC: {e}"))?;
    let el: Vec<Element> = rows.iter().map(|r| r.element).collect();
    let mut s = HubStructure::from_atoms(&el, p, lines[skip - 2].trim());
    let upper = keywords.to_ascii_uppercase();
    s.charge = upper
        .split_whitespace()
        .find_map(|t| t.strip_prefix("CHARGE="))
        .and_then(|v| v.parse().ok());
    if !keywords.trim().is_empty() {
        s.properties
            .push(("mopac_keywords".into(), keywords.trim().to_string()));
    }
    Ok(s)
}

// ---------------------------------------------------------------- writers only

fn write_molpro(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let a = atoms(s)?;
    let mut out = format!(
        "*** {}\n!memory,INSERT MEMORY HERE\n!basis,INSERT BASIS SET HERE\n\ngeomtyp=xyz\ngeometry={{\n{}\nGeometry specification:\n",
        title_or(s, "chematic"),
        a.len()
    );
    for (e, p) in &a {
        let _ = writeln!(
            out,
            "  {},{:15.8},{:15.8},{:15.8}",
            e.symbol(),
            p[0],
            p[1],
            p[2]
        );
    }
    let _ = write!(
        out,
        "}}\n\nset,charge={charge}\nset,spin={}\n\n!INSERT QM METHODS HERE\n!hf\n---\n",
        mult - 1
    );
    Ok(out)
}

fn write_mpqc(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let mut out = format!("% {}\n\nmolecule:\n", title_or(s, "chematic"));
    for (e, p) in atoms(s)? {
        let _ = writeln!(
            out,
            "   {:<2} {:12.6} {:12.6} {:12.6}",
            e.symbol(),
            p[0],
            p[1],
            p[2]
        );
    }
    let _ = write!(
        out,
        "\nbasis: 6-31G*\nmethod: HF\ncharge: {charge}\nmultiplicity: {mult}\n"
    );
    Ok(out)
}

fn write_adf(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let a = atoms(s)?;
    let mut out = format!(
        "TITLE {}\n\nCHARGE {charge}  {}\n\nNumber of atoms\n {}\n\nATOMS Cartesian\n",
        title_or(s, "chematic"),
        mult - 1,
        a.len()
    );
    for (e, p) in &a {
        let _ = writeln!(
            out,
            "{:<2} {:15.8} {:15.8} {:15.8}",
            e.symbol(),
            p[0],
            p[1],
            p[2]
        );
    }
    out.push_str("End\n\nBasis\nEnd\n\nGeometry\nEnd\n\n");
    if mult > 1 {
        out.push_str("UNRESTRICTED\n\n");
    }
    Ok(out)
}

fn write_aces(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let (charge, mult) = charge_multiplicity(s, o);
    let mut out = format!("{}\n", title_or(s, "chematic"));
    for (e, p) in atoms(s)? {
        let _ = writeln!(
            out,
            "{:<2} {:15.8} {:15.8} {:15.8}",
            e.symbol(),
            p[0],
            p[1],
            p[2]
        );
    }
    let _ = write!(
        out,
        "\n*ACES2(COORD=CARTESIAN,CHARGE={charge},MULTIPLICITY={mult})\n\n"
    );
    Ok(out)
}

// ---------------------------------------------------------------- ZINDO

/// Valence electrons ZINDO counts for an element: the outer s and p
/// electrons, and the d electrons of a transition metal.
fn zindo_valence(z: u8) -> i32 {
    let z = i32::from(z);
    let (core, d_block) = match z {
        0..=2 => return z,
        3..=10 => (2, false),
        11..=18 => (10, false),
        19..=36 => (18, true),
        37..=54 => (36, true),
        55..=86 => (54, true),
        _ => (86, true),
    };
    let mut n = z - core;
    // Lanthanides/actinides fill f shells first; past them the f electrons
    // are core.
    if core >= 54 && n > 16 {
        n -= 14;
    }
    // p-block elements of the d-block rows: the full d shell is core.
    if d_block && n > 12 {
        n -= 10;
    }
    n
}

/// ZINDO INDO/S input, laid out as Open Babel writes it: Cartesian
/// coordinates in Å with atomic numbers, ROHF reference and a
/// configuration-interaction block over the frontier orbitals. The
/// electron count takes off the structure's charge and the multiplicity is
/// the structure's own (Open Babel always writes 1).
fn write_zindo(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let atoms = atoms(s)?;
    let (charge, mult) = charge_multiplicity(s, o);
    let electrons = atoms
        .iter()
        .map(|(e, _)| zindo_valence(e.atomic_number()))
        .sum::<i32>()
        - charge;
    let hydrogens = atoms.iter().filter(|(e, _)| *e == Element::H).count();
    let heavy = atoms.len() - hydrogens;
    let occupied = electrons / 2;
    // Open Babel's two layouts: a closed-shell ion as RHF, anything else
    // as ROHF with one open-shell operator.
    let rhf = charge != 0 && mult == 1;
    let mut out = format!(
        " $TITLEI\n\n   {}\n\n $END\n\n $CONTRL\n\n SCFTYP {:>10}   RUNTYP       CI   ENTTYP     COORD\n \
         UNITS        ANGS   INTTYP        1   IAPX           3\n",
        title_or(s, "chematic"),
        if rhf { "RHF" } else { "ROHF" }
    );
    if !rhf {
        let _ = write!(
            out,
            "\n NOP = 1 \n NDT = 1 \n FOP(1) = {:>3}  1.000000\n",
            electrons - 1
        );
    }
    let _ = write!(
        out,
        " NAT     {:>9}   NEL     {:>7}   MULT     {:>7}\n \
         IPRINT         -1   ITMAX       100\n\n\
         ! ***** BASIS SET AND C. I. SIZE INFORMATION ***** \n\n \
         DYNAL(1) =     0{:>5}{:>5}    0    0 1200{:>5}\n\n \
         INTFA(1) =   1.000000 1.267000  0.680000  1.000000  1.000000 \n\n\
         ! ***** OUTPUT FILE NAME ***** \n\n   ONAME =  zindo \n\n $END\n\n $DATAIN \n\n",
        atoms.len(),
        electrons,
        mult,
        hydrogens,
        heavy,
        25 + occupied
    );
    for (e, p) in &atoms {
        let _ = writeln!(
            out,
            "{:10.6}{:10.6}{:10.6}{:>5}",
            p[0],
            p[1],
            p[2],
            e.atomic_number()
        );
    }
    out.push_str(
        "\n\n\n $END \n\n $CIINPU\n\n! ***** C. I. SPECIFICATION *****\n\n    \
         2    1   25    1    0    0    0    1   10    1   10\n  -60000.0 0.0000000\n\n",
    );
    // Single excitations from the top occupied orbitals into the lowest
    // virtual ones; the window never reaches below orbital 1 (Open Babel
    // writes zero or negative orbitals for small molecules).
    let a = occupied;
    if rhf {
        let _ = writeln!(out, "{:>5}{:>5}{:>5}", 1, a, a);
        let _ = writeln!(
            out,
            "{:>5}{:>5}{:>5}{:>5}{:>5}",
            21,
            (a - 9).max(1),
            a,
            a + 1,
            a + 10
        );
    } else {
        let _ = writeln!(out, "{:>5}{:>5}{:>5}{:>5}", 1, a, a, a + 1);
        if electrons > 8 {
            let _ = writeln!(
                out,
                "{:>5}{:>5}{:>5}{:>5}{:>5}",
                21,
                (a - 8).max(1),
                a + 1,
                a + 1,
                a + 11
            );
        }
    }
    out.push_str("\n $END \n");
    Ok(out)
}
