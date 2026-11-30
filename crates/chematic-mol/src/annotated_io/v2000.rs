//! V2000 `M  S**` S-group property lines <-> [`SGroup`].

use std::collections::HashMap;
use std::fmt::Write as _;

use chematic_core::annotated::{AnnotatedMolecule, SGroup, SGroupIndexField};
use chematic_core::{AtomIdx, BondIdx};

use super::{AnnotatedIoError, Omission, push_sgroup, sgroup_error};

/// `M  SDT` columns (after `M  SDT sss `) and their V3000 keys.
const SDT_COLUMNS: [(&str, std::ops::Range<usize>); 5] = [
    ("FIELDNAME", 0..30),
    ("FIELDTYPE", 30..32),
    ("FIELDINFO", 32..52),
    ("QUERYTYPE", 52..54),
    ("QUERYOP", 54..usize::MAX),
];

/// One S-group while its V2000 lines are being collected.
struct Pending {
    number: u32,
    line: usize,
    kind: String,
    atoms: Vec<u32>,
    bonds: Vec<u32>,
    parent: Option<u32>,
    fields: Vec<(String, String)>,
    refs: Vec<SGroupIndexField>,
    data: String,
}

struct Collector {
    groups: Vec<Pending>,
    by_number: HashMap<u32, usize>,
}

impl Collector {
    fn group(&mut self, number: &str, line: usize) -> Result<&mut Pending, AnnotatedIoError> {
        let number: u32 = number
            .trim()
            .parse()
            .map_err(|_| sgroup_error(line, format!("bad S-group number {number:?}")))?;
        let slot = *self
            .by_number
            .get(&number)
            .ok_or_else(|| sgroup_error(line, format!("S-group {number} has no M  STY entry")))?;
        Ok(&mut self.groups[slot])
    }
}

fn parse_u32(token: &str, line: usize) -> Result<u32, AnnotatedIoError> {
    token
        .trim()
        .parse()
        .map_err(|_| sgroup_error(line, format!("expected an integer, found {token:?}")))
}

/// Parse every S-group of the V2000 block `input` into `doc`.
pub(super) fn read_sgroups(
    doc: &mut AnnotatedMolecule,
    input: &str,
) -> Result<(), AnnotatedIoError> {
    let lines: Vec<&str> = input.lines().collect();
    let counts = lines.get(3).copied().unwrap_or("");
    let field = |range: std::ops::Range<usize>| {
        counts
            .get(range)
            .and_then(|t| t.trim().parse::<usize>().ok())
            .unwrap_or(0)
    };
    let start = 4 + field(0..3) + field(3..6);
    let mut collector = Collector {
        groups: Vec::new(),
        by_number: HashMap::new(),
    };
    for (offset, raw) in lines.iter().enumerate().skip(start) {
        let line = raw.trim_end_matches('\r');
        if line.starts_with("M  END") {
            break;
        }
        // `M  SUB` (substitution count) is an atom query, not an S-group.
        if (line.starts_with("M  S") && !line.starts_with("M  SUB")) || line.starts_with("M  CRS") {
            read_line(&mut collector, line, offset + 1)?;
        }
    }
    finish(doc, collector)
}

fn read_line(c: &mut Collector, line: &str, line_no: usize) -> Result<(), AnnotatedIoError> {
    let code = line.get(3..6).unwrap_or("");
    let tokens: Vec<&str> = line.get(6..).unwrap_or("").split_whitespace().collect();
    match code {
        "STY" => {
            for pair in tokens.get(1..).unwrap_or(&[]).chunks(2) {
                let [number, kind] = pair else {
                    return Err(sgroup_error(line_no, "M  STY needs (number, type) pairs"));
                };
                let number = parse_u32(number, line_no)?;
                if c.by_number.insert(number, c.groups.len()).is_some() {
                    return Err(sgroup_error(line_no, format!("duplicate S-group {number}")));
                }
                c.groups.push(Pending {
                    number,
                    line: line_no,
                    kind: (*kind).to_owned(),
                    atoms: Vec::new(),
                    bonds: Vec::new(),
                    parent: None,
                    fields: Vec::new(),
                    refs: Vec::new(),
                    data: String::new(),
                });
            }
        }
        "SST" | "SLB" | "SCN" | "SBT" | "SPL" | "SNC" => read_pairs(c, code, &tokens, line_no)?,
        "SDS" => {
            for number in tokens.get(2..).unwrap_or(&[]) {
                c.group(number, line_no)?
                    .fields
                    .push(("ESTATE".into(), "E".into()));
            }
        }
        "SAL" | "SBL" | "SPA" | "CRS" => read_list(c, code, &tokens, line_no)?,
        _ => read_single(c, code, line, &tokens, line_no)?,
    }
    Ok(())
}

/// `M  XXXnn8 sss vvv ...` lines: one value per listed S-group.
fn read_pairs(
    c: &mut Collector,
    code: &str,
    tokens: &[&str],
    line_no: usize,
) -> Result<(), AnnotatedIoError> {
    for pair in tokens.get(1..).unwrap_or(&[]).chunks(2) {
        let [number, value] = pair else {
            return Err(sgroup_error(
                line_no,
                format!("M  {code} needs (number, value) pairs"),
            ));
        };
        let group = c.group(number, line_no)?;
        let value = (*value).to_owned();
        match code {
            "SST" => group.fields.push(("SUBTYPE".into(), value)),
            "SCN" => group.fields.push(("CONNECT".into(), value)),
            "SNC" => group.fields.push(("COMPNO".into(), value)),
            "SBT" if value == "1" => group.fields.push(("BRKTYP".into(), "PAREN".into())),
            "SBT" => {}
            "SLB" => group.fields.push(("EXTINDEX".into(), value)),
            _ => group.parent = Some(parse_u32(&value, line_no)?),
        }
    }
    Ok(())
}

/// `M  XXX sssn15 iii ...` member / index lists.
fn read_list(
    c: &mut Collector,
    code: &str,
    tokens: &[&str],
    line_no: usize,
) -> Result<(), AnnotatedIoError> {
    let (Some(number), Some(_count)) = (tokens.first(), tokens.get(1)) else {
        return Err(sgroup_error(
            line_no,
            format!("M  {code} needs a number and a count"),
        ));
    };
    let values = tokens[2..]
        .iter()
        .map(|t| parse_u32(t, line_no))
        .collect::<Result<Vec<_>, _>>()?;
    let group = c.group(number, line_no)?;
    match code {
        "SAL" => group.atoms.extend(values),
        "SBL" => group.bonds.extend(values),
        "SPA" => push_index(
            group,
            "PATOMS",
            atom_refs(&values, line_no)?,
            Vec::new(),
            "",
        ),
        _ => push_index(
            group,
            "XBCORR",
            Vec::new(),
            bond_refs(&values, line_no)?,
            "",
        ),
    }
    Ok(())
}

/// Append to an index field with the same key, so lists split over several
/// lines stay one field.
fn push_index(
    group: &mut Pending,
    key: &str,
    atoms: Vec<Option<AtomIdx>>,
    bonds: Vec<Option<BondIdx>>,
    text: &str,
) {
    let mergeable = text.is_empty() && matches!(key, "PATOMS" | "XBCORR");
    if mergeable && let Some(field) = group.refs.iter_mut().find(|f| f.key == key) {
        field.atoms.extend(atoms);
        field.bonds.extend(bonds);
        return;
    }
    group.refs.push(SGroupIndexField {
        key: key.to_owned(),
        atoms,
        bonds,
        text: text.to_owned(),
    });
}

fn atom_refs(values: &[u32], line: usize) -> Result<Vec<Option<AtomIdx>>, AnnotatedIoError> {
    values
        .iter()
        .map(|&v| match v {
            0 => Err(sgroup_error(line, "atom number 0")),
            v => Ok(Some(AtomIdx(v - 1))),
        })
        .collect()
}

fn bond_refs(values: &[u32], line: usize) -> Result<Vec<Option<BondIdx>>, AnnotatedIoError> {
    values
        .iter()
        .map(|&v| match v {
            0 => Err(sgroup_error(line, "bond number 0")),
            v => Ok(Some(BondIdx(v - 1))),
        })
        .collect()
}

/// `M  XXX sss ...` lines for one S-group.
fn read_single(
    c: &mut Collector,
    code: &str,
    line: &str,
    tokens: &[&str],
    line_no: usize,
) -> Result<(), AnnotatedIoError> {
    let number = line.get(7..10).unwrap_or("");
    let text = line.get(11..).unwrap_or("");
    let group = c.group(number, line_no)?;
    match code {
        "SMT" => {
            let key = if group.kind == "MUL" { "MULT" } else { "LABEL" };
            group.fields.push((key.into(), text.trim().to_owned()));
        }
        "SDI" => {
            let n: Vec<&str> = tokens.get(2..6).unwrap_or(&[]).to_vec();
            let [x1, y1, x2, y2] = n[..] else {
                return Err(sgroup_error(line_no, "M  SDI needs four coordinates"));
            };
            let [x1, y1, x2, y2] = [x1, y1, x2, y2].map(decimal);
            let value = format!("(9 {x1} {y1} 0 {x2} {y2} 0 0 0 0)");
            group.fields.push(("BRKXYZ".into(), value));
        }
        "SAP" => {
            for triple in tokens.get(2..).unwrap_or(&[]).chunks(3) {
                let atom = parse_u32(triple[0], line_no)?;
                let leaving = triple.get(1).map_or(Ok(0), |t| parse_u32(t, line_no))?;
                let id = triple.get(2).copied().unwrap_or("");
                let atoms = vec![
                    atom_refs(&[atom], line_no)?[0],
                    leaving.checked_sub(1).map(AtomIdx),
                ];
                push_index(group, "SAP", atoms, Vec::new(), id);
            }
        }
        "SBV" => {
            let (Some(bond), Some(x), Some(y)) = (tokens.get(1), tokens.get(2), tokens.get(3))
            else {
                return Err(sgroup_error(line_no, "M  SBV needs a bond and a vector"));
            };
            let bonds = bond_refs(&[parse_u32(bond, line_no)?], line_no)?;
            let (x, y) = (decimal(x), decimal(y));
            push_index(group, "CSTATE", Vec::new(), bonds, &format!("{x} {y} 0"));
        }
        "SCL" => group.fields.push(("CLASS".into(), text.trim().to_owned())),
        "SDT" => {
            // Fixed columns: name(30) type(2) units(20) query type(2) query op.
            let column = |range: std::ops::Range<usize>| {
                let end = range.end.min(text.len());
                text.get(range.start.min(end)..end)
                    .unwrap_or("")
                    .trim()
                    .to_owned()
            };
            for (key, range) in SDT_COLUMNS {
                let value = column(range.clone());
                if key == "FIELDNAME" || !value.is_empty() {
                    group.fields.push((key.into(), value));
                }
            }
        }
        "SDD" => group.fields.push(("FIELDDISP".into(), text.to_owned())),
        "SCD" => group.data.push_str(text),
        "SED" => {
            group.data.push_str(text.trim_end());
            let data = std::mem::take(&mut group.data);
            group.fields.push(("FIELDDATA".into(), data));
        }
        other => group
            .fields
            .push((format!("V2000:{other}"), text.to_owned())),
    }
    Ok(())
}

/// Fixed-width decimals in their shortest form (`-1.0000` -> `-1`), the
/// spelling V3000 lists use; text that is not a number is kept.
fn decimal(text: &str) -> String {
    text.parse::<f64>()
        .map_or_else(|_| text.to_owned(), |v| v.to_string())
}

fn finish(doc: &mut AnnotatedMolecule, c: Collector) -> Result<(), AnnotatedIoError> {
    for (index, g) in c.groups.into_iter().enumerate() {
        let parent = match g.parent {
            None => None,
            Some(p) => match c.by_number.get(&p) {
                Some(&slot) if slot < index => Some(slot),
                _ => {
                    return Err(sgroup_error(
                        g.line,
                        format!(
                            "S-group {}: parent {p} must be an earlier S-group",
                            g.number
                        ),
                    ));
                }
            },
        };
        let atoms = g
            .atoms
            .iter()
            .map(|&a| {
                a.checked_sub(1)
                    .map(AtomIdx)
                    .ok_or_else(|| sgroup_error(g.line, "atom number 0"))
            })
            .collect::<Result<_, _>>()?;
        let bonds = g
            .bonds
            .iter()
            .map(|&b| {
                b.checked_sub(1)
                    .map(BondIdx)
                    .ok_or_else(|| sgroup_error(g.line, "bond number 0"))
            })
            .collect::<Result<_, _>>()?;
        let group = SGroup {
            kind: g.kind,
            atoms,
            bonds,
            parent,
            fields: g.fields,
        };
        push_sgroup(doc, group, g.refs, g.line)?;
    }
    Ok(())
}

// ---- writing --------------------------------------------------------------

/// Insert the S-group lines of `doc` before the final `M  END` of `body`.
pub(super) fn splice_sgroups(
    body: &str,
    doc: &AnnotatedMolecule,
    omitted: &mut Vec<Omission>,
) -> String {
    let lines = sgroup_lines(doc, omitted);
    if lines.is_empty() {
        return body.to_owned();
    }
    let at = body.rfind("M  END").unwrap_or(body.len());
    let mut out = String::with_capacity(body.len() + lines.len());
    out.push_str(&body[..at]);
    out.push_str(&lines);
    out.push_str(&body[at..]);
    out
}

fn sgroup_lines(doc: &AnnotatedMolecule, omitted: &mut Vec<Omission>) -> String {
    let groups = doc.sgroups();
    let mut out = String::new();
    if groups.is_empty() {
        return out;
    }
    let numbered: Vec<(usize, String)> = groups
        .iter()
        .enumerate()
        .map(|(i, g)| (i, g.kind.clone()))
        .collect();
    pair_lines(&mut out, "STY", &numbered);
    let mut pairs: HashMap<&str, Vec<(usize, String)>> = HashMap::new();
    for (i, g) in groups.iter().enumerate() {
        for (key, value) in &g.fields {
            let code = match key.as_str() {
                "SUBTYPE" => "SST",
                "EXTINDEX" => "SLB",
                "CONNECT" => "SCN",
                "COMPNO" => "SNC",
                "BRKTYP" => "SBT",
                _ => continue,
            };
            let value = match code {
                "SBT" if value == "PAREN" => "1".to_owned(),
                "SBT" => "0".to_owned(),
                _ => value.clone(),
            };
            pairs.entry(code).or_default().push((i, value));
        }
        if let Some(p) = g.parent {
            pairs
                .entry("SPL")
                .or_default()
                .push((i, (p + 1).to_string()));
        }
    }
    for code in ["SST", "SLB", "SCN", "SPL", "SNC", "SBT"] {
        if let Some(values) = pairs.get(code) {
            pair_lines(&mut out, code, values);
        }
    }
    let expanded: Vec<usize> = groups
        .iter()
        .enumerate()
        .filter(|(_, g)| g.fields.iter().any(|(k, v)| k == "ESTATE" && v == "E"))
        .map(|(i, _)| i)
        .collect();
    for chunk in expanded.chunks(15) {
        let _ = write!(out, "M  SDS EXP{:>3}", chunk.len());
        for i in chunk {
            let _ = write!(out, " {:>3}", i + 1);
        }
        out.push('\n');
    }
    for (i, g) in groups.iter().enumerate() {
        group_lines(&mut out, doc, i, g, omitted);
    }
    out
}

fn pair_lines(out: &mut String, code: &str, values: &[(usize, String)]) {
    for chunk in values.chunks(8) {
        let _ = write!(out, "M  {code}{:>3}", chunk.len());
        for (i, v) in chunk {
            let _ = write!(out, " {:>3} {v:<3}", i + 1);
        }
        out.push('\n');
    }
}

fn list_lines(out: &mut String, code: &str, sss: usize, values: &[u32]) {
    for chunk in values.chunks(15) {
        let _ = write!(out, "M  {code} {sss:>3}{:>3}", chunk.len());
        for v in chunk {
            let _ = write!(out, " {v:>3}");
        }
        out.push('\n');
    }
}

fn group_lines(
    out: &mut String,
    doc: &AnnotatedMolecule,
    i: usize,
    g: &SGroup,
    omitted: &mut Vec<Omission>,
) {
    let sss = i + 1;
    let atoms: Vec<u32> = g.atoms.iter().map(|a| a.0 + 1).collect();
    let bonds: Vec<u32> = g.bonds.iter().map(|b| b.0 + 1).collect();
    list_lines(out, "SAL", sss, &atoms);
    list_lines(out, "SBL", sss, &bonds);
    index_lines(out, doc, i, omitted);
    for (key, value) in &g.fields {
        match key.as_str() {
            "SUBTYPE" | "EXTINDEX" | "CONNECT" | "COMPNO" | "BRKTYP" | "ESTATE" => {}
            "LABEL" | "MULT" => {
                let _ = writeln!(out, "M  SMT {sss:>3} {value}");
            }
            "BRKXYZ" => match bracket(value).filter(|xy| xy.iter().all(|&v| fits_f10_4(v))) {
                Some([x1, y1, x2, y2]) => {
                    let _ = writeln!(
                        out,
                        "M  SDI {sss:>3}  4{x1:>10.4}{y1:>10.4}{x2:>10.4}{y2:>10.4}"
                    );
                }
                None => omitted.push(Omission::SGroupField {
                    sgroup: i,
                    key: key.clone(),
                }),
            },
            "CLASS" => {
                let _ = writeln!(out, "M  SCL {sss:>3} {value}");
            }
            "FIELDNAME" => {
                let get = |key: &str| {
                    g.fields
                        .iter()
                        .find(|(k, _)| k == key)
                        .map_or("", |(_, v)| v.as_str())
                };
                let line = format!(
                    "M  SDT {sss:>3} {value:<30}{:<2}{:<20}{:<2}{}",
                    get("FIELDTYPE"),
                    get("FIELDINFO"),
                    get("QUERYTYPE"),
                    get("QUERYOP")
                );
                let _ = writeln!(out, "{}", line.trim_end());
            }
            "FIELDTYPE" | "FIELDINFO" | "QUERYTYPE" | "QUERYOP" => {}
            "FIELDDISP" => {
                let _ = writeln!(out, "M  SDD {sss:>3} {value}");
            }
            "FIELDDATA" => data_lines(out, sss, value),
            other => match other.strip_prefix("V2000:") {
                Some(code) if code.len() == 3 => {
                    let _ = writeln!(out, "M  {code} {sss:>3} {value}");
                }
                _ => omitted.push(Omission::SGroupField {
                    sgroup: i,
                    key: key.clone(),
                }),
            },
        }
    }
}

/// `SAP`, `PATOMS`, `CSTATE` and `XBCORR` index fields of S-group `i`.
fn index_lines(out: &mut String, doc: &AnnotatedMolecule, i: usize, omitted: &mut Vec<Omission>) {
    let sss = i + 1;
    for f in doc.sgroup_index_fields(i) {
        match f.key.as_str() {
            "SAP" => match f.atoms.first().copied().flatten() {
                Some(atom) => {
                    let leaving = f.atoms.get(1).copied().flatten().map_or(0, |a| a.0 + 1);
                    let _ = writeln!(
                        out,
                        "M  SAP {sss:>3}  1 {:>3} {leaving:>3} {:<2}",
                        atom.0 + 1,
                        f.text
                    );
                }
                None => super::note(
                    omitted,
                    Omission::RemovedReference {
                        sgroup: i,
                        key: "SAP".into(),
                    },
                ),
            },
            "PATOMS" => {
                super::note_removed_entries(omitted, i, &f.key, &f.atoms);
                let atoms: Vec<u32> = f.atoms.iter().flatten().map(|a| a.0 + 1).collect();
                list_lines(out, "SPA", sss, &atoms);
            }
            "XBCORR" => {
                let pairs = surviving_pairs(&f.bonds);
                if pairs.len() * 2 != f.bonds.len() {
                    super::note(
                        omitted,
                        Omission::RemovedReference {
                            sgroup: i,
                            key: "XBCORR".into(),
                        },
                    );
                }
                list_lines(out, "CRS", sss, &pairs.concat());
            }
            "CSTATE" => match (f.bonds.first().copied().flatten(), vector_xy(&f.text)) {
                (Some(bond), Some((x, y))) => {
                    let _ = writeln!(out, "M  SBV {sss:>3} {:>3} {x:>9.4} {y:>9.4}", bond.0 + 1);
                }
                (None, _) => super::note(
                    omitted,
                    Omission::RemovedReference {
                        sgroup: i,
                        key: "CSTATE".into(),
                    },
                ),
                (Some(_), None) => omitted.push(Omission::SGroupField {
                    sgroup: i,
                    key: f.key.clone(),
                }),
            },
            _ => omitted.push(Omission::SGroupField {
                sgroup: i,
                key: f.key.clone(),
            }),
        }
    }
}

/// 1-based bond pairs whose two bonds both survive.
pub(super) fn surviving_pairs(bonds: &[Option<BondIdx>]) -> Vec<[u32; 2]> {
    bonds
        .chunks(2)
        .filter_map(|pair| match pair {
            [Some(a), Some(b)] => Some([a.0 + 1, b.0 + 1]),
            _ => None,
        })
        .collect()
}

fn vector_xy(text: &str) -> Option<(f64, f64)> {
    let mut it = text.split_whitespace().map(str::parse::<f64>);
    Some((it.next()?.ok()?, it.next()?.ok()?))
}

/// The two 2D bracket end points of a V3000 `BRKXYZ=(9 ...)` value.
/// Whether `v` fits a V2000 `F10.4` column, so that the `M  SDI` line keeps
/// its fixed layout.
/// A value the `M  SDI` F10.4 columns can hold *and* the reader can split:
/// readers tokenize on whitespace, so a value filling all ten columns would
/// glue onto its neighbour. Keep one leading space.
fn fits_f10_4(v: f64) -> bool {
    v.is_finite() && format!("{v:.4}").len() <= 9
}

fn bracket(value: &str) -> Option<[f64; 4]> {
    let inner = value.strip_prefix('(')?.strip_suffix(')')?;
    let v: Vec<f64> = inner
        .split_whitespace()
        .map(str::parse)
        .collect::<Result<_, _>>()
        .ok()?;
    let [count, x1, y1, _, x2, y2, _, _, _, _] = v[..] else {
        return None;
    };
    (count == 9.0).then_some([x1, y1, x2, y2])
}

/// `M  SCD` continuation chunks and the final `M  SED` line (69 characters
/// each).
fn data_lines(out: &mut String, sss: usize, data: &str) {
    let chars: Vec<char> = data.chars().collect();
    let chunks: Vec<String> = chars.chunks(69).map(|c| c.iter().collect()).collect();
    let last = chunks.len().saturating_sub(1);
    if chunks.is_empty() {
        let _ = writeln!(out, "M  SED {sss:>3} ");
    }
    for (k, chunk) in chunks.iter().enumerate() {
        let code = if k == last { "SED" } else { "SCD" };
        let _ = writeln!(out, "M  {code} {sss:>3} {chunk}");
    }
}
