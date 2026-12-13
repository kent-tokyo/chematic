//! Bounded structural diagnostics for MOL2 before graph projection.
//!
//! This audit does not construct a molecule, interpret opaque sections, or
//! establish chemical correctness. Line numbers are one-based; zero denotes
//! an absent required section. Multiple molecules are flagged, not split.
use super::{Mol2Error, Mol2ParseLimits};
use std::collections::HashSet;

/// Source-level problems which can make graph projection ambiguous or lossy.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mol2AuditKind {
    MissingMolecule,
    MultipleMolecules,
    MissingAtomSection,
    DuplicateAtomSection,
    DuplicateBondSection,
    InvalidCounts,
    AtomCountMismatch,
    BondCountMismatch,
    ShortAtomRow,
    InvalidAtomId,
    DuplicateAtomId,
    InvalidCoordinate,
    NonFiniteCoordinate,
    InvalidSubstructureId,
    InvalidPartialCharge,
    NonFinitePartialCharge,
    ShortBondRow,
    InvalidBondId,
    DuplicateBondId,
    InvalidBondEndpoint,
    MissingBondAtom,
    SelfBond,
    DuplicateBond,
    UnknownBondType,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mol2AuditIssue {
    pub line: usize,
    pub kind: Mol2AuditKind,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Mol2AuditReport {
    pub atom_rows: usize,
    pub bond_rows: usize,
    pub issues: Vec<Mol2AuditIssue>,
}

fn bound(resource: &'static str, actual: usize, limit: usize) -> Result<(), Mol2Error> {
    if actual > limit {
        Err(Mol2Error::ResourceLimit {
            resource,
            actual,
            limit,
        })
    } else {
        Ok(())
    }
}

fn issue(
    issues: &mut Vec<Mol2AuditIssue>,
    max_issues: usize,
    line: usize,
    kind: Mol2AuditKind,
) -> Result<(), Mol2Error> {
    bound("audit issues", issues.len().saturating_add(1), max_issues)?;
    issues.push(Mol2AuditIssue { line, kind });
    Ok(())
}

fn check_input_bounds(input: &str, limits: &Mol2ParseLimits) -> Result<(), Mol2Error> {
    bound("input bytes", input.len(), limits.max_input_bytes)?;
    let mut lines = 0usize;
    let mut sections = 0usize;
    for line in input.lines() {
        lines += 1;
        bound("lines", lines, limits.max_lines)?;
        bound("line bytes", line.len(), limits.max_line_bytes)?;
        let text = line.trim();
        if text
            .get(..9)
            .is_some_and(|prefix| prefix.eq_ignore_ascii_case("@<TRIPOS>"))
        {
            sections += 1;
            bound("sections", sections, limits.max_sections)?;
        }
    }
    Ok(())
}

fn audit_atom_row(
    text: &str,
    line_no: usize,
    issues: &mut Vec<Mol2AuditIssue>,
    max_issues: usize,
    atom_ids: &mut HashSet<u32>,
) -> Result<(), Mol2Error> {
    use Mol2AuditKind as K;
    let fields: Vec<_> = text.split_whitespace().take(9).collect();
    if fields.len() < 6 {
        issue(issues, max_issues, line_no, K::ShortAtomRow)?;
        return Ok(());
    }
    match fields[0].parse::<u32>() {
        Ok(id) if id > 0 => {
            if !atom_ids.insert(id) {
                issue(issues, max_issues, line_no, K::DuplicateAtomId)?;
            }
        }
        _ => issue(issues, max_issues, line_no, K::InvalidAtomId)?,
    }
    for value in &fields[2..5] {
        match value.parse::<f64>() {
            Err(_) => issue(issues, max_issues, line_no, K::InvalidCoordinate)?,
            Ok(v) if !v.is_finite() => issue(issues, max_issues, line_no, K::NonFiniteCoordinate)?,
            _ => (),
        }
    }
    if fields
        .get(6)
        .is_some_and(|value| value.parse::<u32>().is_err())
    {
        issue(issues, max_issues, line_no, K::InvalidSubstructureId)?;
    }
    if let Some(value) = fields.get(8) {
        match value.parse::<f64>() {
            Err(_) => issue(issues, max_issues, line_no, K::InvalidPartialCharge)?,
            Ok(v) if !v.is_finite() => {
                issue(issues, max_issues, line_no, K::NonFinitePartialCharge)?
            }
            _ => (),
        }
    }
    Ok(())
}

fn audit_bond_row(
    text: &str,
    line_no: usize,
    issues: &mut Vec<Mol2AuditIssue>,
    max_issues: usize,
    bond_ids: &mut HashSet<u32>,
    bond_pairs: &mut HashSet<(u32, u32)>,
    endpoints: &mut Vec<(usize, u32, u32)>,
) -> Result<(), Mol2Error> {
    use Mol2AuditKind as K;
    let fields: Vec<_> = text.split_whitespace().take(4).collect();
    if fields.len() < 4 {
        issue(issues, max_issues, line_no, K::ShortBondRow)?;
        return Ok(());
    }
    match fields[0].parse::<u32>() {
        Ok(id) if id > 0 => {
            if !bond_ids.insert(id) {
                issue(issues, max_issues, line_no, K::DuplicateBondId)?;
            }
        }
        _ => issue(issues, max_issues, line_no, K::InvalidBondId)?,
    }
    let pair = fields[1]
        .parse::<u32>()
        .ok()
        .zip(fields[2].parse::<u32>().ok());
    match pair {
        Some((a, b)) if a > 0 && b > 0 => {
            if a == b {
                issue(issues, max_issues, line_no, K::SelfBond)?;
            }
            let pair = (a.min(b), a.max(b));
            if !bond_pairs.insert(pair) {
                issue(issues, max_issues, line_no, K::DuplicateBond)?;
            }
            endpoints.push((line_no, a, b));
        }
        _ => issue(issues, max_issues, line_no, K::InvalidBondEndpoint)?,
    }
    if !matches!(
        fields[3],
        "1" | "1.5" | "2" | "3" | "4" | "am" | "ar" | "un" | "du" | "nc"
    ) {
        issue(issues, max_issues, line_no, K::UnknownBondType)?;
    }
    Ok(())
}

#[derive(Default)]
struct AuditSections {
    molecules: usize,
    atoms: usize,
    bonds: usize,
}

impl AuditSections {
    fn record(
        &mut self,
        section: &str,
        line: usize,
        issues: &mut Vec<Mol2AuditIssue>,
        max_issues: usize,
    ) -> Result<bool, Mol2Error> {
        use Mol2AuditKind as K;
        let is_molecule = section.eq_ignore_ascii_case("MOLECULE");
        let (count, kind) = if is_molecule {
            (&mut self.molecules, K::MultipleMolecules)
        } else if section.eq_ignore_ascii_case("ATOM") {
            (&mut self.atoms, K::DuplicateAtomSection)
        } else if section.eq_ignore_ascii_case("BOND") {
            (&mut self.bonds, K::DuplicateBondSection)
        } else {
            return Ok(false);
        };
        *count += 1;
        if *count > 1 {
            issue(issues, max_issues, line, kind)?;
        }
        Ok(is_molecule)
    }
}

fn check_summary(
    sections: &AuditSections,
    (atom_rows, bond_rows): (usize, usize),
    declared: Option<(usize, usize)>,
    count_line: Option<usize>,
    issues: &mut Vec<Mol2AuditIssue>,
    max_issues: usize,
) -> Result<(), Mol2Error> {
    use Mol2AuditKind as K;
    if sections.molecules == 0 {
        issue(issues, max_issues, 0, K::MissingMolecule)?;
    }
    if sections.atoms == 0 {
        issue(issues, max_issues, 0, K::MissingAtomSection)?;
    }
    if sections.molecules > 0 && count_line.is_none() {
        issue(issues, max_issues, 0, K::InvalidCounts)?;
    }
    if let Some((atoms, bonds)) = declared {
        if atoms != atom_rows {
            issue(
                issues,
                max_issues,
                count_line.unwrap_or(0),
                K::AtomCountMismatch,
            )?;
        }
        if bonds != bond_rows {
            issue(
                issues,
                max_issues,
                count_line.unwrap_or(0),
                K::BondCountMismatch,
            )?;
        }
    }
    Ok(())
}

/// Inspect one in-memory source without silently changing it.
///
/// Each row and section is subject to `limits`. `max_issues` bounds the
/// diagnostic vector; exceeding any limit returns an error, not a partial
/// report. The audit only covers the listed syntax/identity checks and is not
/// a replacement for the MOL2 parser or checked conversion.
pub fn audit_mol2(
    input: &str,
    limits: &Mol2ParseLimits,
    max_issues: usize,
) -> Result<Mol2AuditReport, Mol2Error> {
    use Mol2AuditKind as K;
    check_input_bounds(input, limits)?;
    let mut issues = Vec::new();
    let mut sections = AuditSections::default();
    let mut atom_rows = 0usize;
    let mut bond_rows = 0usize;
    let mut count_line = None;
    let mut declared = None;
    let mut after_molecule = 0usize;
    let mut section = "";
    let mut atom_ids = HashSet::new();
    let mut bond_ids = HashSet::new();
    let mut bond_pairs = HashSet::new();
    let mut endpoints = Vec::new();
    for (index, line) in input.lines().enumerate() {
        let line_no = index + 1;
        let text = line.trim();
        if text
            .get(..9)
            .is_some_and(|prefix| prefix.eq_ignore_ascii_case("@<TRIPOS>"))
        {
            section = &text[9..];
            if sections.record(section, line_no, &mut issues, max_issues)? {
                after_molecule = 0;
            }
            continue;
        }
        if section.eq_ignore_ascii_case("MOLECULE") {
            after_molecule += 1;
            if sections.molecules == 1 && after_molecule == 2 {
                count_line = Some(line_no);
                let mut fields = text.split_whitespace();
                declared = fields
                    .next()
                    .and_then(|s| s.parse::<usize>().ok())
                    .zip(fields.next().and_then(|s| s.parse::<usize>().ok()));
                if declared.is_none() {
                    issue(&mut issues, max_issues, line_no, K::InvalidCounts)?;
                }
            }
            continue;
        }
        if text.is_empty() || text.starts_with('#') {
            continue;
        }
        if section.eq_ignore_ascii_case("ATOM") {
            atom_rows += 1;
            bound("atom records", atom_rows, limits.max_atoms)?;
            audit_atom_row(text, line_no, &mut issues, max_issues, &mut atom_ids)?;
        } else if section.eq_ignore_ascii_case("BOND") {
            bond_rows += 1;
            bound("bond records", bond_rows, limits.max_bonds)?;
            audit_bond_row(
                text,
                line_no,
                &mut issues,
                max_issues,
                &mut bond_ids,
                &mut bond_pairs,
                &mut endpoints,
            )?;
        }
    }
    check_summary(
        &sections,
        (atom_rows, bond_rows),
        declared,
        count_line,
        &mut issues,
        max_issues,
    )?;
    for (line, a, b) in endpoints {
        if !atom_ids.contains(&a) || !atom_ids.contains(&b) {
            issue(&mut issues, max_issues, line, K::MissingBondAtom)?;
        }
    }
    Ok(Mol2AuditReport {
        atom_rows,
        bond_rows,
        issues,
    })
}
