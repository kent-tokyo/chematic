//! Plain-text summary and JSON for [`SubstructureExplanation`].
//!
//! The JSON is written by hand (this crate has no serde dependency) so that
//! the Rust API, the CLI and the Python/WASM bindings all emit the same
//! document byte for byte.

use std::fmt::Write as _;

use super::{
    AtomDiagnostic, Cause, Condition, ConditionSite, ExplainStatus, SubstructureExplanation,
};

/// Atoms and bonds of the target to draw for a report.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ExplanationHighlight {
    /// Target atoms where a dropped condition failed.
    pub failed_atoms: Vec<usize>,
    /// Target bonds where a dropped condition failed.
    pub failed_bonds: Vec<usize>,
    /// The other target atoms of the embedding (or of the match).
    pub matched_atoms: Vec<usize>,
}

impl SubstructureExplanation {
    /// Atoms and bonds to highlight: for a match, the first embedding; for an
    /// explained miss, the first cause's embedding with the atoms and bonds
    /// where its dropped conditions failed.
    pub fn highlight(&self) -> ExplanationHighlight {
        let mut h = ExplanationHighlight::default();
        if let Some(first) = self.matches.first() {
            h.matched_atoms = first.clone();
        } else if let Some(cause) = self.causes.first() {
            for obs in &cause.observations {
                match obs.target_bond {
                    Some(b) => h.failed_bonds.push(b),
                    None => h.failed_atoms.extend(obs.target_atoms.iter().copied()),
                }
            }
            h.matched_atoms = cause
                .mapping
                .iter()
                .copied()
                .filter(|a| !h.failed_atoms.contains(a))
                .collect();
        }
        for v in [
            &mut h.failed_atoms,
            &mut h.failed_bonds,
            &mut h.matched_atoms,
        ] {
            v.sort_unstable();
            v.dedup();
        }
        h
    }

    /// Multi-line plain-text report.
    pub fn summary(&self) -> String {
        let mut out = String::new();
        self.write_summary(&mut out, "");
        out
    }

    fn write_summary(&self, out: &mut String, indent: &str) {
        let query = self.query_smarts.as_deref().unwrap_or("query");
        match self.status {
            ExplainStatus::Matched => {
                let _ = writeln!(
                    out,
                    "{indent}Match: {query} matches ({} embedding{} listed).",
                    self.matches.len(),
                    plural(self.matches.len())
                );
                if let Some(first) = self.matches.first() {
                    let _ = writeln!(out, "{indent}Matched target atoms: {}", join(first));
                }
                return;
            }
            ExplainStatus::Unsupported => {
                let _ = writeln!(
                    out,
                    "{indent}Unsupported: {}",
                    self.unsupported.as_deref().unwrap_or("query not supported")
                );
                return;
            }
            _ => {}
        }
        let _ = writeln!(out, "{indent}No match for {query}.");
        for diag in &self.atom_diagnostics {
            write_atom_diagnostic(out, indent, diag);
        }
        for (i, cause) in self.causes.iter().enumerate() {
            let _ = writeln!(out);
            write_cause(out, indent, i + 1, cause);
        }
        match self.status {
            ExplainStatus::Unexplained if self.query_atoms > self.target_atoms => {
                let _ = writeln!(
                    out,
                    "{indent}The query has {} atoms but the target has only {}: dropping conditions cannot make it match.",
                    self.query_atoms, self.target_atoms
                );
            }
            ExplainStatus::Unexplained => {
                let _ = writeln!(
                    out,
                    "{indent}No relaxation of up to the configured number of conditions matches."
                );
            }
            ExplainStatus::LimitExceeded => {
                let _ = writeln!(
                    out,
                    "{indent}Stopped: {} limit reached after {} searches.",
                    self.limit.map_or("search", |l| match l {
                        super::LimitReason::Attempts => "attempt",
                        super::LimitReason::VisitBudget => "visit budget",
                    }),
                    self.attempts
                );
            }
            ExplainStatus::Explained if self.limit.is_some() => {
                let _ = writeln!(
                    out,
                    "{indent}(Search for further causes stopped at a limit.)"
                );
            }
            _ => {}
        }
    }

    /// The report as a JSON object (`summary` included).
    pub fn to_json(&self) -> String {
        let mut out = String::new();
        self.write_json(&mut out, true);
        out
    }

    fn write_json(&self, out: &mut String, with_summary: bool) {
        out.push('{');
        let _ = write!(out, "\"status\":{}", json_str(self.status.as_str()));
        let _ = write!(
            out,
            ",\"query_smarts\":{}",
            json_opt(self.query_smarts.as_deref())
        );
        let _ = write!(out, ",\"query_atoms\":{}", self.query_atoms);
        let _ = write!(out, ",\"target_atoms\":{}", self.target_atoms);
        let _ = write!(out, ",\"attempts\":{}", self.attempts);
        let _ = write!(
            out,
            ",\"limit\":{}",
            json_opt(self.limit.map(super::LimitReason::as_str))
        );
        let _ = write!(
            out,
            ",\"unsupported\":{}",
            json_opt(self.unsupported.as_deref())
        );
        let _ = write!(out, ",\"matches\":{}", json_nested(&self.matches));
        out.push_str(",\"atom_diagnostics\":[");
        for (i, d) in self.atom_diagnostics.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            let _ = write!(
                out,
                "{{\"query_atom\":{},\"smarts\":{},\"terms\":[",
                d.query_atom,
                json_str(&d.smarts)
            );
            for (j, t) in d.terms.iter().enumerate() {
                if j > 0 {
                    out.push(',');
                }
                out.push_str("{\"condition\":");
                write_condition_json(out, &t.condition);
                let _ = write!(
                    out,
                    ",\"satisfied_alone\":{},\"others_satisfied\":{},\"observed\":[",
                    t.satisfied_alone, t.others_satisfied
                );
                for (k, (value, count)) in t.observed.iter().enumerate() {
                    if k > 0 {
                        out.push(',');
                    }
                    let _ = write!(out, "{{\"value\":{},\"count\":{count}}}", json_str(value));
                }
                out.push_str("]}");
            }
            out.push_str("]}");
        }
        out.push_str("],\"causes\":[");
        for (i, c) in self.causes.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            write_cause_json(out, c);
        }
        out.push(']');
        let h = self.highlight();
        let _ = write!(
            out,
            ",\"highlight\":{{\"failed_atoms\":{},\"failed_bonds\":{},\"matched_atoms\":{}}}",
            json_list(&h.failed_atoms),
            json_list(&h.failed_bonds),
            json_list(&h.matched_atoms)
        );
        if with_summary {
            let _ = write!(out, ",\"summary\":{}", json_str(&self.summary()));
        }
        out.push('}');
    }
}

fn write_atom_diagnostic(out: &mut String, indent: &str, diag: &AtomDiagnostic) {
    let _ = writeln!(
        out,
        "{indent}Query atom {} [{}] matches no target atom:",
        diag.query_atom, diag.smarts
    );
    for t in &diag.terms {
        let req = &t.condition.requirement;
        if t.satisfied_alone == 0 {
            let _ = write!(out, "{indent}  - requires {req}: no target atom has it");
        } else {
            let _ = write!(
                out,
                "{indent}  - requires {req}: {} target atom{} {} it",
                t.satisfied_alone,
                plural(t.satisfied_alone),
                if t.satisfied_alone == 1 {
                    "has"
                } else {
                    "have"
                }
            );
        }
        if t.others_satisfied > 0 && diag.terms.len() > 1 {
            let values: Vec<String> = t
                .observed
                .iter()
                .map(|(v, n)| format!("{v} x{n}"))
                .collect();
            let _ = write!(
                out,
                "; the {} atom{} meeting the other conditions {}: {}",
                t.others_satisfied,
                plural(t.others_satisfied),
                if t.others_satisfied == 1 { "is" } else { "are" },
                values.join(", ")
            );
        }
        let _ = writeln!(out, ".");
    }
}

fn site_label(c: &Condition) -> String {
    match c.site {
        ConditionSite::Atom(a) => format!("query atom {a}"),
        ConditionSite::Bond { bond, atoms } => {
            format!("query bond {bond} ({}-{})", atoms.0, atoms.1)
        }
    }
}

fn write_cause(out: &mut String, indent: &str, n: usize, cause: &Cause) {
    let dropped: Vec<String> = cause
        .relaxed
        .iter()
        .map(|c| format!("{} on {}", c.requirement, site_label(c)))
        .collect();
    let _ = writeln!(
        out,
        "{indent}Cause {n}: the query matches once {} dropped: {}.",
        if cause.relaxed.len() == 1 {
            "this condition is"
        } else {
            "these conditions are"
        },
        dropped.join("; ")
    );
    for obs in &cause.observations {
        let c = &cause.relaxed[obs.condition];
        match obs.target_bond {
            Some(b) => {
                let _ = writeln!(
                    out,
                    "{indent}  {} -> target bond {b} ({}-{}): {}",
                    site_label(c),
                    obs.target_atoms[0],
                    obs.target_atoms[1],
                    obs.value
                );
            }
            None => {
                let _ = writeln!(
                    out,
                    "{indent}  {} -> target atom {}: {}",
                    site_label(c),
                    join(&obs.target_atoms),
                    obs.value
                );
            }
        }
    }
    if let Some(relaxed) = &cause.relaxed_smarts {
        let _ = writeln!(out, "{indent}  Relaxed query: {relaxed}");
    }
    let _ = writeln!(
        out,
        "{indent}  Embedding (query atom order): {}",
        join(&cause.mapping)
    );
    if let Some(alt) = &cause.alternative_smarts {
        let _ = writeln!(out, "{indent}  Matching alternative: {alt}");
        let mut atoms: Vec<usize> = cause
            .alternative_matches
            .iter()
            .flatten()
            .copied()
            .collect();
        atoms.sort_unstable();
        atoms.dedup();
        if !atoms.is_empty() {
            let _ = writeln!(out, "{indent}  Matched target atoms: {}", join(&atoms));
        }
    }
    if let Some(nested) = &cause.nested {
        let _ = writeln!(
            out,
            "{indent}  Inside the recursive pattern, rooted at target atom {}:",
            cause
                .observations
                .first()
                .map_or(String::new(), |o| join(&o.target_atoms))
        );
        let deeper = format!("{indent}    ");
        nested.write_summary(out, &deeper);
    }
}

fn write_condition_json(out: &mut String, c: &Condition) {
    match c.site {
        ConditionSite::Atom(a) => {
            let _ = write!(out, "{{\"site\":\"atom\",\"query_atom\":{a}");
        }
        ConditionSite::Bond { bond, atoms } => {
            let _ = write!(
                out,
                "{{\"site\":\"bond\",\"query_bond\":{bond},\"query_atoms\":[{},{}]",
                atoms.0, atoms.1
            );
        }
    }
    let _ = write!(
        out,
        ",\"term\":{},\"kind\":{},\"smarts\":{},\"requirement\":{}}}",
        c.term,
        json_str(c.kind.as_str()),
        json_str(&c.smarts),
        json_str(&c.requirement)
    );
}

fn write_cause_json(out: &mut String, c: &Cause) {
    out.push_str("{\"relaxed\":[");
    for (i, cond) in c.relaxed.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        write_condition_json(out, cond);
    }
    let _ = write!(
        out,
        "],\"relaxed_smarts\":{},\"mapping\":{},\"observations\":[",
        json_opt(c.relaxed_smarts.as_deref()),
        json_list(&c.mapping)
    );
    for (i, o) in c.observations.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let _ = write!(
            out,
            "{{\"condition\":{},\"target_atoms\":{},\"target_bond\":{},\"value\":{}}}",
            o.condition,
            json_list(&o.target_atoms),
            o.target_bond
                .map_or_else(|| "null".to_string(), |b| b.to_string()),
            json_str(&o.value)
        );
    }
    let _ = write!(
        out,
        "],\"alternative_smarts\":{},\"alternative_matches\":{},\"nested\":",
        json_opt(c.alternative_smarts.as_deref()),
        json_nested(&c.alternative_matches)
    );
    match &c.nested {
        Some(n) => n.write_json(out, false),
        None => out.push_str("null"),
    }
    out.push('}');
}

fn plural(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

fn join(v: &[usize]) -> String {
    v.iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

fn json_list(v: &[usize]) -> String {
    format!(
        "[{}]",
        v.iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    )
}

fn json_nested(v: &[Vec<usize>]) -> String {
    format!(
        "[{}]",
        v.iter().map(|x| json_list(x)).collect::<Vec<_>>().join(",")
    )
}

fn json_opt(s: Option<&str>) -> String {
    s.map_or_else(|| "null".to_string(), json_str)
}

/// JSON string literal with RFC 8259 escaping.
pub(crate) fn json_str(s: &str) -> String {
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
