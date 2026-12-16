//! Does a chiral SMARTS match a molecule whose stereo is not fully given?
//!
//! A molecule with unassigned stereocentres or double bonds stands for
//! several stereoisomers. [`stereo_determination`] enumerates them as RDKit's
//! `EnumerateStereoisomers` does (`onlyUnassigned=True, unique=True`, see
//! [`chematic_smiles::rdkit_stereoisomer_smiles`]), matches the query against
//! each with `use_chirality` on, and answers whether the result is decided
//! by the input:
//!
//! - [`StereoDetermination::AllMatch`] / [`StereoDetermination::NoneMatch`]:
//!   every stereoisomer gives the same answer, so the missing stereo does
//!   not matter for this query.
//! - [`StereoDetermination::SomeMatch`]: the answer depends on the missing
//!   stereo. The report gives one matching and one non-matching isomer, the
//!   explanation of the miss, and the input atoms where that explanation
//!   puts the blocking stereo condition: the centres to look up in the
//!   source data.
//! - [`StereoDetermination::Undetermined`]: the isomers were not all checked
//!   (more than the limit, or a molecule the enumeration does not model);
//!   no answer is claimed.

use std::fmt::Write as _;

use chematic_core::Molecule;

use chematic_smarts::{
    ExplainConfig, SubstructureExplanation, explain_substructure_perceived, parse_smarts,
};

fn json_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// Whether the query's answer is fixed by the input.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StereoDetermination {
    /// Every stereoisomer matches.
    AllMatch,
    /// Some stereoisomers match and some do not.
    SomeMatch,
    /// No stereoisomer matches.
    NoneMatch,
    /// Not every stereoisomer was checked.
    Undetermined,
}

impl StereoDetermination {
    /// Lower-case name used in reports.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::AllMatch => "all_match",
            Self::SomeMatch => "some_match",
            Self::NoneMatch => "none_match",
            Self::Undetermined => "undetermined",
        }
    }
}

/// Options for [`stereo_determination`].
#[derive(Debug, Clone)]
pub struct StereoDeterminationConfig {
    /// Limits of the explanation of the non-matching isomer and matching
    /// options; `use_chirality` is always on.
    pub explain: ExplainConfig,
    /// Most stereoisomers checked (default 1024). With more flip
    /// combinations the result is [`StereoDetermination::Undetermined`].
    pub max_isomers: usize,
}

impl Default for StereoDeterminationConfig {
    fn default() -> Self {
        Self {
            explain: ExplainConfig::default(),
            max_isomers: 1024,
        }
    }
}

/// Result of [`stereo_determination`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct StereoDeterminationReport {
    /// The answer.
    pub determination: StereoDetermination,
    /// The query as given.
    pub query_smarts: String,
    /// Unassigned stereo elements (centres and double bonds) RDKit flips;
    /// `None` when they could not be counted.
    pub unassigned: Option<u32>,
    /// Stereoisomers checked.
    pub isomers: usize,
    /// Of those, how many match.
    pub matching: usize,
    /// A matching stereoisomer (RDKit SMILES; the first in sorted order).
    pub matching_example: Option<String>,
    /// A non-matching stereoisomer (RDKit SMILES; the first in sorted order).
    pub non_matching_example: Option<String>,
    /// Why the query misses [`Self::non_matching_example`] (only for
    /// [`StereoDetermination::SomeMatch`]).
    pub non_matching_explanation: Option<SubstructureExplanation>,
    /// Input atoms where that explanation puts the failing conditions (the
    /// atoms of a failing bond included); empty when they could not be
    /// mapped back to the input (for example explicit hydrogen atoms).
    pub deciding_atoms: Vec<usize>,
    /// Why the result is [`StereoDetermination::Undetermined`].
    pub reason: Option<String>,
}

fn chiral(config: &ExplainConfig) -> ExplainConfig {
    let mut c = config.clone();
    c.match_config.use_chirality = true;
    c
}

/// Input atom for each isomer atom, matched by RDKit canonical rank
/// without chirality (the isomer has the input's constitution).
fn back_to_input(input: &Molecule, isomer: &Molecule) -> Option<Vec<usize>> {
    if input.atom_count() != isomer.atom_count() {
        return None;
    }
    let mut params = chematic_smiles::RdkitRankParams::default();
    params.include_chirality = false;
    let a = chematic_smiles::rdkit_canonical_rank_atoms(input, &params).ok()?;
    let b = chematic_smiles::rdkit_canonical_rank_atoms(isomer, &params).ok()?;
    let mut by_rank = vec![usize::MAX; a.len()];
    for (i, r) in a.iter().enumerate() {
        *by_rank.get_mut(*r as usize)? = i;
    }
    let map: Option<Vec<usize>> = b
        .iter()
        .map(|r| by_rank.get(*r as usize).copied())
        .collect();
    map.filter(|m| !m.contains(&usize::MAX))
}

/// Does `smarts` (matched with `use_chirality`) match every, some or none
/// of the stereoisomers `mol` stands for?
pub fn stereo_determination(
    smarts: &str,
    mol: &Molecule,
    config: &StereoDeterminationConfig,
) -> Result<StereoDeterminationReport, chematic_smarts::SmartsError> {
    let query = parse_smarts(smarts)?;
    let explain = chiral(&config.explain);
    let mut report = StereoDeterminationReport {
        determination: StereoDetermination::Undetermined,
        query_smarts: smarts.to_string(),
        unassigned: None,
        isomers: 0,
        matching: 0,
        matching_example: None,
        non_matching_example: None,
        non_matching_explanation: None,
        deciding_atoms: Vec::new(),
        reason: None,
    };
    let count = match chematic_smiles::rdkit_stereoisomer_count(mol) {
        Ok(n) => n,
        Err(e) => {
            report.reason = Some(format!("stereoisomers not enumerated: {e}"));
            return Ok(report);
        }
    };
    report.unassigned = Some(count.trailing_zeros());
    if count > config.max_isomers as u128 {
        report.reason = Some(format!(
            "{count} stereoisomer combinations exceed the limit of {}",
            config.max_isomers
        ));
        return Ok(report);
    }
    let smiles = match chematic_smiles::rdkit_stereoisomer_smiles(mol, config.max_isomers) {
        Ok(s) => s,
        Err(e) => {
            report.reason = Some(format!("stereoisomers not enumerated: {e}"));
            return Ok(report);
        }
    };
    let mut non_matching = None;
    for s in &smiles {
        let Ok(isomer) = chematic_smiles::parse(s) else {
            report.reason = Some(format!("stereoisomer {s} could not be read back"));
            report.isomers = 0;
            report.matching = 0;
            return Ok(report);
        };
        report.isomers += 1;
        if chematic_smarts::has_match_perceived(&query, &isomer, &explain.match_config) {
            report.matching += 1;
            report.matching_example.get_or_insert_with(|| s.clone());
        } else if non_matching.is_none() {
            report.non_matching_example = Some(s.clone());
            non_matching = Some(isomer);
        }
    }
    report.determination = match (report.matching, report.isomers) {
        (0, _) => StereoDetermination::NoneMatch,
        (m, n) if m == n => StereoDetermination::AllMatch,
        _ => StereoDetermination::SomeMatch,
    };
    if report.determination == StereoDetermination::SomeMatch
        && let Some(isomer) = non_matching
    {
        let mut why = explain_substructure_perceived(&query, &isomer, &explain);
        why.query_smarts = Some(smarts.to_string());
        if let Some(map) = back_to_input(mol, &isomer) {
            let h = why.highlight();
            let bond_atoms = h.failed_bonds.iter().flat_map(|b| {
                let bond = isomer.bond(chematic_core::BondIdx(*b as u32));
                [bond.atom1.0 as usize, bond.atom2.0 as usize]
            });
            let mut atoms: Vec<usize> = h
                .failed_atoms
                .iter()
                .copied()
                .chain(bond_atoms)
                .filter_map(|a| map.get(a).copied())
                .collect();
            atoms.sort_unstable();
            atoms.dedup();
            report.deciding_atoms = atoms;
        }
        report.non_matching_explanation = Some(why);
    }
    Ok(report)
}

impl StereoDeterminationReport {
    /// Plain-text summary.
    pub fn summary(&self) -> String {
        let mut out = String::new();
        let n = self.isomers;
        match self.determination {
            StereoDetermination::Undetermined => {
                let _ = writeln!(
                    out,
                    "Undetermined: {}.",
                    self.reason
                        .as_deref()
                        .unwrap_or("stereoisomers not checked")
                );
            }
            StereoDetermination::AllMatch => {
                let _ = writeln!(
                    out,
                    "All {n} stereoisomer{} match {}: the missing stereo does not change the result.",
                    if n == 1 { "" } else { "s" },
                    self.query_smarts
                );
            }
            StereoDetermination::NoneMatch => {
                let _ = writeln!(
                    out,
                    "None of the {n} stereoisomer{} matches {}: the missing stereo does not change the result.",
                    if n == 1 { "" } else { "s" },
                    self.query_smarts
                );
            }
            StereoDetermination::SomeMatch => {
                let _ = writeln!(
                    out,
                    "{} of {n} stereoisomers match {}: the result depends on the missing stereo.",
                    self.matching, self.query_smarts
                );
                if let Some(s) = &self.matching_example {
                    let _ = writeln!(out, "Matches: {s}");
                }
                if let Some(s) = &self.non_matching_example {
                    let _ = writeln!(out, "Does not match: {s}");
                }
                if !self.deciding_atoms.is_empty() {
                    let atoms: Vec<String> =
                        self.deciding_atoms.iter().map(usize::to_string).collect();
                    let _ = writeln!(
                        out,
                        "Stereo to check in the input: atom {}",
                        atoms.join(", ")
                    );
                }
            }
        }
        out
    }

    /// The report as a JSON object (`summary` included).
    pub fn to_json(&self) -> String {
        let opt = |s: Option<&str>| s.map_or_else(|| "null".to_string(), json_str);
        let atoms: Vec<String> = self.deciding_atoms.iter().map(usize::to_string).collect();
        let mut out = String::new();
        let _ = write!(
            out,
            "{{\"determination\":{},\"query_smarts\":{},\"unassigned\":{},\"isomers\":{},\"matching\":{},\"matching_example\":{},\"non_matching_example\":{},\"non_matching_explanation\":{},\"deciding_atoms\":[{}],\"reason\":{},\"summary\":{}}}",
            json_str(self.determination.as_str()),
            json_str(&self.query_smarts),
            self.unassigned
                .map_or_else(|| "null".to_string(), |n| n.to_string()),
            self.isomers,
            self.matching,
            opt(self.matching_example.as_deref()),
            opt(self.non_matching_example.as_deref()),
            self.non_matching_explanation
                .as_ref()
                .map_or_else(|| "null".to_string(), SubstructureExplanation::to_json),
            atoms.join(","),
            opt(self.reason.as_deref()),
            json_str(&self.summary())
        );
        out
    }
}

#[cfg(test)]
#[path = "smarts_stereo_tests.rs"]
mod tests;
