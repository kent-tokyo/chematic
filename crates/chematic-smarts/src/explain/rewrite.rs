//! Which molecules a SMARTS rewrite gains or loses.
//!
//! [`SmartsRewrite`] runs the old and the new query over a set of molecules
//! with the matching of [`crate::has_match_perceived`] (the language
//! bindings' `has_substructure`) and sorts every molecule into one of four
//! groups: matched by both, by neither, only by the new query (*gained*) or
//! only by the old one (*lost*). For each direction it keeps the examples
//! with the fewest heavy atoms (ties: the earlier molecule) and explains them
//! with [`super::explain_substructure_perceived`]: for a gained molecule the
//! old query's report says why the old query missed it, for a lost molecule
//! the new query's report says why the new query misses it. The query that
//! matches is explained too, so its embedding can be drawn.
//!
//! When neither direction has a molecule, the report states how many
//! molecules the two queries were compared on; that is all it claims.

use std::fmt::Write as _;

use chematic_core::Molecule;

use super::report::json_str;
use super::{ExplainConfig, SubstructureExplanation, explain_substructure_perceived};
use crate::parser::parse_smarts;
use crate::query::QueryMolecule;

/// Options for [`SmartsRewrite`] and [`compare_smarts_rewrite`].
#[derive(Debug, Clone)]
pub struct RewriteConfig {
    /// Matching options (`match_config`) and limits of the explanations.
    pub explain: ExplainConfig,
    /// Examples kept and explained per direction (default 1).
    pub max_examples: usize,
}

impl Default for RewriteConfig {
    fn default() -> Self {
        Self {
            explain: ExplainConfig::default(),
            max_examples: 1,
        }
    }
}

/// Which query matched one molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RewriteOutcome {
    /// Both queries match.
    Both,
    /// Neither query matches.
    Neither,
    /// Only the new query matches.
    Gained,
    /// Only the old query matches.
    Lost,
}

impl RewriteOutcome {
    /// Lower-case name used in reports.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Both => "both",
            Self::Neither => "neither",
            Self::Gained => "gained",
            Self::Lost => "lost",
        }
    }
}

/// One molecule that only one of the queries matches, explained.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RewriteExample {
    /// Index of the molecule in the input (0-based).
    pub index: usize,
    /// Heavy-atom count, the size the example was chosen by.
    pub heavy_atoms: usize,
    /// The old query against this molecule.
    pub old: SubstructureExplanation,
    /// The new query against this molecule.
    pub new: SubstructureExplanation,
}

/// Result of comparing two SMARTS over a set of molecules.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SmartsRewriteReport {
    /// The old query as given.
    pub old_smarts: String,
    /// The new query as given.
    pub new_smarts: String,
    /// Molecules compared.
    pub molecules: usize,
    /// Molecules both queries match.
    pub both: usize,
    /// Molecules neither query matches.
    pub neither: usize,
    /// Indices of the molecules only the new query matches.
    pub gained: Vec<usize>,
    /// Indices of the molecules only the old query matches.
    pub lost: Vec<usize>,
    /// Smallest gained molecules, explained (fewest heavy atoms first).
    pub gained_examples: Vec<RewriteExample>,
    /// Smallest lost molecules, explained (fewest heavy atoms first).
    pub lost_examples: Vec<RewriteExample>,
}

/// Incremental comparison of two SMARTS, one molecule at a time (for
/// streamed input); [`compare_smarts_rewrite`] runs it over a slice.
#[derive(Clone)]
pub struct SmartsRewrite {
    old_smarts: String,
    new_smarts: String,
    old: QueryMolecule,
    new: QueryMolecule,
    config: RewriteConfig,
    molecules: usize,
    both: usize,
    neither: usize,
    gained: Vec<usize>,
    lost: Vec<usize>,
    gained_best: Vec<(usize, usize, Molecule)>,
    lost_best: Vec<(usize, usize, Molecule)>,
}

fn heavy_atoms(mol: &Molecule) -> usize {
    mol.atoms()
        .filter(|(_, a)| a.element.atomic_number() != 1)
        .count()
}

/// Keep the `limit` smallest (heavy atoms, index) entries, in order.
fn keep_smallest(
    best: &mut Vec<(usize, usize, Molecule)>,
    limit: usize,
    index: usize,
    mol: &Molecule,
) {
    if limit == 0 {
        return;
    }
    let key = (heavy_atoms(mol), index);
    if best.len() == limit && best.last().is_some_and(|b| (b.0, b.1) <= key) {
        return;
    }
    let at = best.partition_point(|b| (b.0, b.1) <= key);
    best.insert(at, (key.0, index, mol.clone()));
    best.truncate(limit);
}

impl SmartsRewrite {
    /// Parse both queries.
    pub fn new(
        old_smarts: &str,
        new_smarts: &str,
        config: RewriteConfig,
    ) -> Result<Self, crate::SmartsError> {
        Ok(Self {
            old: parse_smarts(old_smarts)?,
            new: parse_smarts(new_smarts)?,
            old_smarts: old_smarts.to_string(),
            new_smarts: new_smarts.to_string(),
            config,
            molecules: 0,
            both: 0,
            neither: 0,
            gained: Vec::new(),
            lost: Vec::new(),
            gained_best: Vec::new(),
            lost_best: Vec::new(),
        })
    }

    /// Compare the queries on one molecule. `index` is how the report names
    /// it (its position in the caller's input; records the caller could not
    /// read are simply never added).
    pub fn add(&mut self, index: usize, mol: &Molecule) -> RewriteOutcome {
        self.molecules += 1;
        let config = &self.config.explain.match_config;
        let old = crate::has_match_perceived(&self.old, mol, config);
        let new = crate::has_match_perceived(&self.new, mol, config);
        let limit = self.config.max_examples;
        match (old, new) {
            (true, true) => {
                self.both += 1;
                RewriteOutcome::Both
            }
            (false, false) => {
                self.neither += 1;
                RewriteOutcome::Neither
            }
            (false, true) => {
                self.gained.push(index);
                keep_smallest(&mut self.gained_best, limit, index, mol);
                RewriteOutcome::Gained
            }
            (true, false) => {
                self.lost.push(index);
                keep_smallest(&mut self.lost_best, limit, index, mol);
                RewriteOutcome::Lost
            }
        }
    }

    /// Explain the kept examples and return the report.
    pub fn finish(self) -> SmartsRewriteReport {
        let explain = |best: &[(usize, usize, Molecule)]| -> Vec<RewriteExample> {
            best.iter()
                .map(|(heavy, index, mol)| {
                    let mut old =
                        explain_substructure_perceived(&self.old, mol, &self.config.explain);
                    old.query_smarts = Some(self.old_smarts.clone());
                    let mut new =
                        explain_substructure_perceived(&self.new, mol, &self.config.explain);
                    new.query_smarts = Some(self.new_smarts.clone());
                    RewriteExample {
                        index: *index,
                        heavy_atoms: *heavy,
                        old,
                        new,
                    }
                })
                .collect()
        };
        SmartsRewriteReport {
            gained_examples: explain(&self.gained_best),
            lost_examples: explain(&self.lost_best),
            old_smarts: self.old_smarts,
            new_smarts: self.new_smarts,
            molecules: self.molecules,
            both: self.both,
            neither: self.neither,
            gained: self.gained,
            lost: self.lost,
        }
    }
}

/// Compare `old_smarts` and `new_smarts` on `molecules`: which molecules the
/// rewrite gains and loses, with the smallest of each explained.
pub fn compare_smarts_rewrite(
    old_smarts: &str,
    new_smarts: &str,
    molecules: &[Molecule],
    config: &RewriteConfig,
) -> Result<SmartsRewriteReport, crate::SmartsError> {
    let mut scan = SmartsRewrite::new(old_smarts, new_smarts, config.clone())?;
    for (index, mol) in molecules.iter().enumerate() {
        scan.add(index, mol);
    }
    Ok(scan.finish())
}

impl SmartsRewriteReport {
    /// The two queries agree on every molecule compared.
    pub fn same(&self) -> bool {
        self.gained.is_empty() && self.lost.is_empty()
    }

    /// Plain-text summary: counts, then each example with the explanation
    /// of the query that misses it.
    pub fn summary(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(
            out,
            "{} -> {} on {} molecule{}",
            self.old_smarts,
            self.new_smarts,
            self.molecules,
            if self.molecules == 1 { "" } else { "s" }
        );
        if self.same() {
            let _ = writeln!(
                out,
                "Same result on all {} molecules ({} matched by both, {} by neither).",
                self.molecules, self.both, self.neither
            );
            return out;
        }
        let _ = writeln!(
            out,
            "Newly matched: {}. No longer matched: {}. Matched by both: {}. By neither: {}.",
            self.gained.len(),
            self.lost.len(),
            self.both,
            self.neither
        );
        for (label, examples, missing) in [
            ("Newly matched", &self.gained_examples, "old"),
            ("No longer matched", &self.lost_examples, "new"),
        ] {
            for e in examples {
                let _ = writeln!(
                    out,
                    "{label}: molecule {} ({} heavy atoms). Why the {missing} query misses it:",
                    e.index, e.heavy_atoms
                );
                let report = if missing == "old" { &e.old } else { &e.new };
                for line in report.summary().lines() {
                    if line.trim().is_empty() {
                        out.push('\n');
                    } else {
                        let _ = writeln!(out, "  {line}");
                    }
                }
            }
        }
        out
    }

    /// The report as a JSON object (`summary` included). Each example holds
    /// the two explanations in the JSON of
    /// [`SubstructureExplanation::to_json`].
    pub fn to_json(&self) -> String {
        let mut out = String::from("{");
        let _ = write!(
            out,
            "\"old_smarts\":{},\"new_smarts\":{},\"molecules\":{},\"same\":{},\"both\":{},\"neither\":{}",
            json_str(&self.old_smarts),
            json_str(&self.new_smarts),
            self.molecules,
            self.same(),
            self.both,
            self.neither
        );
        let list = |v: &[usize]| {
            let items: Vec<String> = v.iter().map(usize::to_string).collect();
            format!("[{}]", items.join(","))
        };
        let _ = write!(
            out,
            ",\"gained\":{},\"lost\":{}",
            list(&self.gained),
            list(&self.lost)
        );
        for (name, examples) in [
            ("gained_examples", &self.gained_examples),
            ("lost_examples", &self.lost_examples),
        ] {
            let _ = write!(out, ",\"{name}\":[");
            for (i, e) in examples.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                let _ = write!(
                    out,
                    "{{\"index\":{},\"heavy_atoms\":{},\"old\":{},\"new\":{}}}",
                    e.index,
                    e.heavy_atoms,
                    e.old.to_json(),
                    e.new.to_json()
                );
            }
            out.push(']');
        }
        let _ = write!(out, ",\"summary\":{}}}", json_str(&self.summary()));
        out
    }
}

#[cfg(test)]
#[path = "rewrite_tests.rs"]
mod tests;
