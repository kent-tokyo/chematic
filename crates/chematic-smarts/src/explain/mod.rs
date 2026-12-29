//! Explain why a SMARTS query does not match a molecule.
//!
//! [`explain_substructure`] runs the ordinary VF2 search first. When it finds
//! no embedding, it looks for the conditions that block the match:
//!
//! 1. **Per query atom**: each atom expression is split into its top-level
//!    AND terms (`[CH3+]` is element C, aliphatic, H3, charge +1). An atom
//!    that no target atom satisfies on its own is reported with, for each
//!    term, how many target atoms satisfy that term and how many satisfy
//!    all the *other* terms, with the values those atoms have instead.
//! 2. **Relaxation search**: every term of every atom and bond is a
//!    condition. Conditions are dropped one at a time, then in pairs (up to
//!    [`ExplainConfig::max_relaxed_conditions`]), and the relaxed query is
//!    searched again. Each relaxation that matches is a [`Cause`], with the
//!    embedding it found and the values the target has where the dropped
//!    conditions applied. Only the smallest relaxations are reported.
//! 3. **Alternative**: each dropped condition is replaced by the value the
//!    target has there (`[C]` becomes `[c]`) and that query is searched
//!    again; it is reported only when it matches.
//!
//! Every relaxed or alternative query printed in a report was re-parsed from
//! the printed SMARTS and searched again; a SMARTS that could not be
//! confirmed that way is left out (`None`), never printed unverified.
//!
//! Searches run under a visit budget and an attempt limit, so a report can
//! end as [`ExplainStatus::LimitExceeded`] with the reason instead of running
//! unbounded. The ordinary matchers are not touched: explaining costs nothing
//! unless it is called.

mod observe;
mod report;
mod rewrite;
#[cfg(test)]
mod tests;

use chematic_core::Molecule;

use crate::match_vf2::{MatchConfig, for_each_embedding_until};
use crate::parser::parse_smarts;
use crate::query::{
    AtomPrimitive, AtomQuery, BondPrimitive, BondQuery, QueryAtom, QueryBond, QueryMolecule,
};
use crate::smarts_writer::{
    atom_query_to_smarts, bond_query_to_smarts, flatten_and, flatten_bond_and, query_to_smarts,
};

use observe::TargetFacts;
pub use report::ExplanationHighlight;
pub use rewrite::{
    RewriteConfig, RewriteExample, RewriteOutcome, SmartsRewrite, SmartsRewriteReport,
    compare_smarts_rewrite,
};

/// Overall result of [`explain_substructure`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExplainStatus {
    /// The query matches as written.
    Matched,
    /// No match, and at least one relaxation that matches was found.
    Explained,
    /// No match, and no relaxation within the configured size matches.
    Unexplained,
    /// The query uses a feature the explainer does not handle; see
    /// [`SubstructureExplanation::unsupported`].
    Unsupported,
    /// A search budget or the attempt limit ran out before a result; see
    /// [`SubstructureExplanation::limit`].
    LimitExceeded,
}

impl ExplainStatus {
    /// Stable lowercase name (`matched`, `explained`, `unexplained`,
    /// `unsupported`, `limit_exceeded`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Matched => "matched",
            Self::Explained => "explained",
            Self::Unexplained => "unexplained",
            Self::Unsupported => "unsupported",
            Self::LimitExceeded => "limit_exceeded",
        }
    }
}

/// What a condition constrains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ConditionKind {
    /// Element or atomic number (`C`, `#7`, `[C,N]`).
    Element,
    /// Aromatic / aliphatic (`a`, `A`, case of an organic symbol).
    Aromaticity,
    /// Bond order (`-`, `=`, `#`, `:`, implicit single-or-aromatic, dative).
    BondOrder,
    /// Hydrogen count (`H`, `h`).
    HydrogenCount,
    /// Formal charge.
    Charge,
    /// Tetrahedral chirality or directional (`/`, `\`) bonds.
    Stereo,
    /// Ring membership, ring size, ring count, ring bonds (`R`, `r`, `k`, `x`, `@`).
    Ring,
    /// Isotope (mass number).
    Isotope,
    /// Connectivity (`D`, `X`, `d`).
    Connectivity,
    /// Total valence (`v`).
    Valence,
    /// Hybridization (`^`).
    Hybridization,
    /// Heteroatom neighbour count (`z`, `Z`).
    HeteroNeighbors,
    /// Recursive SMARTS (`$(...)`).
    Recursive,
    /// A term combining several kinds (`[C,n]`, `[!#6;R]` inside one OR).
    Mixed,
}

impl ConditionKind {
    /// Stable snake_case name.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Element => "element",
            Self::Aromaticity => "aromaticity",
            Self::BondOrder => "bond_order",
            Self::HydrogenCount => "hydrogen_count",
            Self::Charge => "charge",
            Self::Stereo => "stereo",
            Self::Ring => "ring",
            Self::Isotope => "isotope",
            Self::Connectivity => "connectivity",
            Self::Valence => "valence",
            Self::Hybridization => "hybridization",
            Self::HeteroNeighbors => "hetero_neighbors",
            Self::Recursive => "recursive",
            Self::Mixed => "mixed",
        }
    }
}

/// Where a condition sits in the query.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ConditionSite {
    /// A term of query atom `n`.
    Atom(usize),
    /// A term of query bond `n` (between `atoms`).
    Bond {
        /// Query bond index.
        bond: usize,
        /// The bond's query atoms.
        atoms: (usize, usize),
    },
}

/// One AND term of a query atom or bond.
#[derive(Debug, Clone, PartialEq)]
pub struct Condition {
    /// Where the term sits.
    pub site: ConditionSite,
    /// Position of the term among the site's AND terms.
    pub term: usize,
    /// What it constrains.
    pub kind: ConditionKind,
    /// The term as SMARTS (`""` for an implicit bond).
    pub smarts: String,
    /// What the term requires, in words.
    pub requirement: String,
}

/// The value the target has where a dropped condition applied.
#[derive(Debug, Clone, PartialEq)]
pub struct Observation {
    /// Index into [`Cause::relaxed`].
    pub condition: usize,
    /// Target atoms (one for an atom term, the two ends for a bond term).
    pub target_atoms: Vec<usize>,
    /// Target bond, for a bond term.
    pub target_bond: Option<usize>,
    /// The value, in words (`aromatic`, `H2`, `double`).
    pub value: String,
}

/// A relaxation that makes the query match.
#[derive(Debug, Clone, PartialEq)]
pub struct Cause {
    /// The dropped conditions.
    pub relaxed: Vec<Condition>,
    /// The relaxed query as SMARTS, when it could be written and re-checked.
    pub relaxed_smarts: Option<String>,
    /// The embedding of the relaxed query: `mapping[q]` is the target atom
    /// of query atom `q`.
    pub mapping: Vec<usize>,
    /// The target's values where the dropped conditions applied.
    pub observations: Vec<Observation>,
    /// The query with each dropped condition replaced by the observed value,
    /// when that query matches (re-checked from this SMARTS).
    pub alternative_smarts: Option<String>,
    /// Target-atom sets the alternative matches (sorted, at most
    /// [`ExplainConfig::max_reported_matches`]).
    pub alternative_matches: Vec<Vec<usize>>,
    /// For a dropped recursive SMARTS term: why that recursive pattern does
    /// not match rooted at the target atom.
    pub nested: Option<Box<SubstructureExplanation>>,
}

/// One term of a query atom that no target atom satisfies.
#[derive(Debug, Clone, PartialEq)]
pub struct TermCensus {
    /// The term.
    pub condition: Condition,
    /// Target atoms satisfying this term alone.
    pub satisfied_alone: usize,
    /// Target atoms satisfying every *other* term of the atom.
    pub others_satisfied: usize,
    /// Values of this term's property on those atoms, with counts.
    pub observed: Vec<(String, usize)>,
}

/// A query atom that no target atom satisfies, regardless of bonds.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomDiagnostic {
    /// Query atom index.
    pub query_atom: usize,
    /// The atom expression as SMARTS.
    pub smarts: String,
    /// One entry per AND term.
    pub terms: Vec<TermCensus>,
}

/// Why the explainer stopped early.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LimitReason {
    /// [`ExplainConfig::max_attempts`] searches were run.
    Attempts,
    /// A search used up [`ExplainConfig::attempt_visit_budget`].
    VisitBudget,
}

impl LimitReason {
    /// Stable snake_case name.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Attempts => "attempts",
            Self::VisitBudget => "visit_budget",
        }
    }
}

/// Result of [`explain_substructure`].
#[derive(Debug, Clone, PartialEq)]
pub struct SubstructureExplanation {
    /// Overall status.
    pub status: ExplainStatus,
    /// The query as given.
    pub query_smarts: Option<String>,
    /// Number of query atoms.
    pub query_atoms: usize,
    /// Number of target atoms.
    pub target_atoms: usize,
    /// Embeddings when the query matches (query-atom order, at most
    /// [`ExplainConfig::max_reported_matches`]).
    pub matches: Vec<Vec<usize>>,
    /// Query atoms that no target atom satisfies.
    pub atom_diagnostics: Vec<AtomDiagnostic>,
    /// Smallest relaxations that match.
    pub causes: Vec<Cause>,
    /// Searches run.
    pub attempts: usize,
    /// Why the search stopped early, if it did. Can be set alongside
    /// [`ExplainStatus::Explained`] when larger relaxations were cut off.
    pub limit: Option<LimitReason>,
    /// Why the query is unsupported, for [`ExplainStatus::Unsupported`].
    pub unsupported: Option<String>,
}

/// Limits and matching options for [`explain_substructure`].
#[derive(Debug, Clone)]
pub struct ExplainConfig {
    /// Matching options (`use_chirality`, `use_isotopes`). `max_matches`,
    /// `uniquify` and `max_visit_budget` are ignored.
    pub match_config: MatchConfig,
    /// Largest number of conditions dropped together (1-3, default 3).
    pub max_relaxed_conditions: usize,
    /// Most searches run in one explanation, nested ones included (default 4096).
    pub max_attempts: usize,
    /// VF2 visit budget per search (default 1,000,000).
    pub attempt_visit_budget: u64,
    /// Most causes reported (default 16).
    pub max_causes: usize,
    /// Most embeddings listed per match list (default 16).
    pub max_reported_matches: usize,
    /// How deep recursive SMARTS are explained (default 2).
    pub max_recursion_depth: usize,
}

impl Default for ExplainConfig {
    fn default() -> Self {
        Self {
            match_config: MatchConfig::default(),
            max_relaxed_conditions: 3,
            max_attempts: 4096,
            attempt_visit_budget: 1_000_000,
            max_causes: 16,
            max_reported_matches: 16,
            max_recursion_depth: 2,
        }
    }
}

/// Explain whether and why `query` matches `mol`, matching `mol` exactly as
/// given (the semantics of [`crate::find_matches_with_config`]).
pub fn explain_substructure(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &ExplainConfig,
) -> SubstructureExplanation {
    let mut engine = Engine::new(mol, config);
    engine.explain(query, None, 0)
}

/// [`explain_substructure`] against the target's perceived aromaticity —
/// the semantics of [`crate::has_match_perceived`] and the language
/// bindings.
pub fn explain_substructure_perceived(
    query: &QueryMolecule,
    mol: &Molecule,
    config: &ExplainConfig,
) -> SubstructureExplanation {
    crate::perceived::with_perceived_target(mol, |target| {
        explain_substructure(query, target, config)
    })
}

/// [`explain_substructure_perceived`] from SMARTS text.
pub fn explain_smarts(
    smarts: &str,
    mol: &Molecule,
    config: &ExplainConfig,
) -> Result<SubstructureExplanation, crate::SmartsError> {
    let query = parse_smarts(smarts)?;
    let mut report = explain_substructure_perceived(&query, mol, config);
    report.query_smarts = Some(smarts.to_string());
    Ok(report)
}

impl SubstructureExplanation {
    /// A report for a query the caller cannot explain (for example a matcher
    /// mode the explainer does not model).
    pub fn unsupported(reason: impl Into<String>, query_atoms: usize, target_atoms: usize) -> Self {
        Self {
            status: ExplainStatus::Unsupported,
            query_smarts: None,
            query_atoms,
            target_atoms,
            matches: Vec::new(),
            atom_diagnostics: Vec::new(),
            causes: Vec::new(),
            attempts: 0,
            limit: None,
            unsupported: Some(reason.into()),
        }
    }
}

// ---------------------------------------------------------------------------
// Engine
// ---------------------------------------------------------------------------

enum Search {
    Found(Vec<usize>),
    NotFound,
    Exhausted,
}

/// A relaxable term with its query expression.
#[derive(Clone)]
struct Term {
    condition: Condition,
    expr: TermExpr,
}

#[derive(Clone)]
enum TermExpr {
    Atom(AtomQuery),
    Bond(BondQuery),
}

struct Engine<'a> {
    mol: &'a Molecule,
    config: &'a ExplainConfig,
    facts: TargetFacts<'a>,
    attempts: usize,
}

/// One explanation in progress (the query, its terms, the recursive root).
struct Run<'q> {
    query: &'q QueryMolecule,
    terms: &'q Terms,
    anchor: Option<usize>,
    depth: usize,
}

/// Which limits were hit.
#[derive(Default)]
struct Hits {
    attempts: bool,
    budget: bool,
}

/// Per-atom and per-bond term lists of a query.
struct Terms {
    atom_terms: Vec<Vec<AtomQuery>>,
    bond_terms: Vec<Vec<BondQuery>>,
    /// Relaxable terms, in atom-then-bond order.
    relaxable: Vec<Term>,
    /// `(site is atom, site index, term index)` per relaxable term.
    slots: Vec<(bool, usize, usize)>,
}

impl<'a> Engine<'a> {
    fn new(mol: &'a Molecule, config: &'a ExplainConfig) -> Self {
        Self {
            mol,
            config,
            facts: TargetFacts::new(mol),
            attempts: 0,
        }
    }

    fn match_config(&self) -> MatchConfig {
        MatchConfig {
            max_matches: None,
            uniquify: false,
            max_visit_budget: Some(self.config.attempt_visit_budget),
            ..self.config.match_config.clone()
        }
    }

    /// One counted search; `None` when the attempt limit is reached.
    fn search(&mut self, query: &QueryMolecule, anchor: Option<usize>) -> Option<Search> {
        if self.attempts >= self.config.max_attempts {
            return None;
        }
        self.attempts += 1;
        Some(self.search_uncounted(query, anchor))
    }

    fn search_uncounted(&self, query: &QueryMolecule, anchor: Option<usize>) -> Search {
        let mut found = None;
        let exhausted = for_each_embedding_until(query, self.mol, &self.match_config(), |m| {
            if anchor.is_some_and(|t| m.first().map(|&x| x as usize) != Some(t)) {
                return true;
            }
            found = Some(m.iter().map(|&x| x as usize).collect());
            false
        });
        match found {
            Some(m) => Search::Found(m),
            None if exhausted => Search::Exhausted,
            None => Search::NotFound,
        }
    }

    /// Distinct target-atom sets of `query` (sorted), at most the report cap.
    fn match_sets(&self, query: &QueryMolecule, anchor: Option<usize>) -> Vec<Vec<usize>> {
        let cap = self.config.max_reported_matches;
        let mut sets: Vec<Vec<usize>> = Vec::new();
        if cap == 0 {
            return sets;
        }
        for_each_embedding_until(query, self.mol, &self.match_config(), |m| {
            if anchor.is_some_and(|t| m.first().map(|&x| x as usize) != Some(t)) {
                return true;
            }
            let mut set: Vec<usize> = m.iter().map(|&x| x as usize).collect();
            set.sort_unstable();
            if !sets.contains(&set) {
                sets.push(set);
            }
            sets.len() < cap
        });
        sets.sort();
        sets
    }

    fn embeddings(&self, query: &QueryMolecule, anchor: Option<usize>) -> Vec<Vec<usize>> {
        let cap = self.config.max_reported_matches;
        let mut seen_sets: Vec<Vec<usize>> = Vec::new();
        let mut out = Vec::new();
        if cap == 0 {
            return out;
        }
        for_each_embedding_until(query, self.mol, &self.match_config(), |m| {
            if anchor.is_some_and(|t| m.first().map(|&x| x as usize) != Some(t)) {
                return true;
            }
            let mapping: Vec<usize> = m.iter().map(|&x| x as usize).collect();
            let mut set = mapping.clone();
            set.sort_unstable();
            if !seen_sets.contains(&set) {
                seen_sets.push(set);
                out.push(mapping);
            }
            out.len() < cap
        });
        out
    }

    fn explain(
        &mut self,
        query: &QueryMolecule,
        anchor: Option<usize>,
        depth: usize,
    ) -> SubstructureExplanation {
        let mut report = SubstructureExplanation {
            status: ExplainStatus::Unexplained,
            query_smarts: query_to_smarts(query).ok(),
            query_atoms: query.atoms.len(),
            target_atoms: self.mol.atom_count(),
            matches: Vec::new(),
            atom_diagnostics: Vec::new(),
            causes: Vec::new(),
            attempts: 0,
            limit: None,
            unsupported: None,
        };
        let start_attempts = self.attempts;
        let finish = |mut r: SubstructureExplanation, engine: &Self| {
            r.attempts = engine.attempts - start_attempts;
            r
        };

        if query.atoms.is_empty() {
            report.status = ExplainStatus::Unsupported;
            report.unsupported = Some("empty query".into());
            return finish(report, self);
        }

        match self.search(query, anchor) {
            None => {
                report.status = ExplainStatus::LimitExceeded;
                report.limit = Some(LimitReason::Attempts);
                return finish(report, self);
            }
            Some(Search::Found(_)) => {
                report.status = ExplainStatus::Matched;
                report.matches = self.embeddings(query, anchor);
                return finish(report, self);
            }
            Some(Search::Exhausted) => {
                report.status = ExplainStatus::LimitExceeded;
                report.limit = Some(LimitReason::VisitBudget);
                return finish(report, self);
            }
            Some(Search::NotFound) => {}
        }

        let terms = self.collect_terms(query);
        let run = Run {
            query,
            terms: &terms,
            anchor,
            depth,
        };
        let dead_atoms = self.dead_atoms(&run, &mut report);
        let mut hits = Hits::default();
        self.relax_by_size(&run, &dead_atoms, &mut report, &mut hits);
        if report.causes.is_empty() && !hits.attempts && !dead_atoms.is_empty() {
            self.relax_dead_atoms(&run, &dead_atoms, &mut report, &mut hits);
        }

        if hits.attempts {
            report.limit = Some(LimitReason::Attempts);
        } else if hits.budget {
            report.limit = Some(LimitReason::VisitBudget);
        }
        report.status = if !report.causes.is_empty() {
            ExplainStatus::Explained
        } else if report.limit.is_some() {
            ExplainStatus::LimitExceeded
        } else {
            ExplainStatus::Unexplained
        };
        finish(report, self)
    }

    /// Stage 1: query atoms with no locally satisfying target atom, with a
    /// census of their terms.
    fn dead_atoms(&self, run: &Run<'_>, report: &mut SubstructureExplanation) -> Vec<usize> {
        let mut dead = Vec::new();
        for (qa, atom_terms) in run.terms.atom_terms.iter().enumerate() {
            let anchor = run.anchor.filter(|_| qa == 0);
            if self
                .local_atoms(&fold_and(atom_terms.clone()), anchor)
                .is_empty()
            {
                dead.push(qa);
                report
                    .atom_diagnostics
                    .push(self.atom_census(run.query, qa, atom_terms, anchor));
            }
        }
        dead
    }

    /// Search one relaxation; record a cause when it matches. Returns
    /// `false` when the attempt limit stops the search.
    fn try_relaxation(
        &mut self,
        run: &Run<'_>,
        combo: &[usize],
        report: &mut SubstructureExplanation,
        hits: &mut Hits,
        scratch: &mut QueryMolecule,
    ) -> bool {
        set_sites(scratch, run.terms, combo, combo);
        let relaxed: &QueryMolecule = scratch;
        match self.search(relaxed, run.anchor) {
            None => {
                hits.attempts = true;
                return false;
            }
            Some(Search::Exhausted) => hits.budget = true,
            Some(Search::NotFound) => {}
            Some(Search::Found(mapping)) => {
                let cause = self.make_cause(run, combo, relaxed, mapping);
                report.causes.push(cause);
            }
        }
        set_sites(scratch, run.terms, combo, &[]);
        true
    }

    /// Stage 2: drop 1..=k conditions, smallest sets first. A set must
    /// touch every dead atom (no other change can revive it).
    fn relax_by_size(
        &mut self,
        run: &Run<'_>,
        dead_atoms: &[usize],
        report: &mut SubstructureExplanation,
        hits: &mut Hits,
    ) {
        let terms = run.terms;
        let n = terms.relaxable.len();
        let eligible = |combo: &[usize]| {
            dead_atoms.iter().all(|&qa| {
                combo
                    .iter()
                    .any(|&c| terms.slots[c].0 && terms.slots[c].1 == qa)
            })
        };
        let max_k = self.config.max_relaxed_conditions.clamp(1, 3);
        let mut scratch = build_query(run.query, terms, &[], &[]);
        for k in 1..=max_k.min(n) {
            let mut combo: Vec<usize> = (0..k).collect();
            loop {
                if eligible(&combo) && !self.try_relaxation(run, &combo, report, hits, &mut scratch)
                {
                    return;
                }
                if report.causes.len() >= self.config.max_causes {
                    return;
                }
                if !next_combo(&mut combo, n) {
                    break;
                }
            }
            if !report.causes.is_empty() {
                return;
            }
        }
    }

    /// Stage 3: every term of every dead atom and of the bonds touching
    /// them at once (an absent element written as an organic symbol already
    /// needs two terms per atom).
    fn relax_dead_atoms(
        &mut self,
        run: &Run<'_>,
        dead_atoms: &[usize],
        report: &mut SubstructureExplanation,
        hits: &mut Hits,
    ) {
        let combo: Vec<usize> = (0..run.terms.relaxable.len())
            .filter(|&c| match run.terms.relaxable[c].condition.site {
                ConditionSite::Atom(qa) => dead_atoms.contains(&qa),
                ConditionSite::Bond { atoms: (a, b), .. } => {
                    dead_atoms.contains(&a) || dead_atoms.contains(&b)
                }
            })
            .collect();
        if combo.len() > self.config.max_relaxed_conditions.clamp(1, 3) {
            let mut scratch = build_query(run.query, run.terms, &[], &[]);
            self.try_relaxation(run, &combo, report, hits, &mut scratch);
        }
    }

    fn collect_terms(&self, query: &QueryMolecule) -> Terms {
        let mc = &self.config.match_config;
        let mut atom_terms = Vec::with_capacity(query.atoms.len());
        let mut relaxable = Vec::new();
        let mut slots = Vec::new();
        for (qa, atom) in query.atoms.iter().enumerate() {
            let mut flat = Vec::new();
            flatten_and(&atom.query, &mut flat);
            let kept: Vec<AtomQuery> = flat
                .into_iter()
                .filter(|t| !matches!(t, AtomQuery::Primitive(AtomPrimitive::Wildcard)))
                .cloned()
                .collect();
            for (ti, term) in kept.iter().enumerate() {
                let kind = atom_kind(term);
                // Terms the matcher ignores under this configuration cannot block.
                let inert = (matches!(term, AtomQuery::Primitive(AtomPrimitive::Chirality(_)))
                    && !mc.use_chirality)
                    || (matches!(term, AtomQuery::Primitive(AtomPrimitive::Isotope(_)))
                        && !mc.use_isotopes);
                if inert {
                    continue;
                }
                relaxable.push(Term {
                    condition: Condition {
                        site: ConditionSite::Atom(qa),
                        term: ti,
                        kind,
                        smarts: atom_query_to_smarts(term).unwrap_or_else(|_| "?".into()),
                        requirement: observe::describe_atom_term(term),
                    },
                    expr: TermExpr::Atom(term.clone()),
                });
                slots.push((true, qa, ti));
            }
            atom_terms.push(kept);
        }
        let mut bond_terms = Vec::with_capacity(query.bonds.len());
        for (qb, bond) in query.bonds.iter().enumerate() {
            let mut flat = Vec::new();
            flatten_bond_and(&bond.query, &mut flat);
            let kept: Vec<BondQuery> = flat
                .into_iter()
                .filter(|t| !matches!(t, BondQuery::Primitive(BondPrimitive::Any)))
                .cloned()
                .collect();
            for (ti, term) in kept.iter().enumerate() {
                relaxable.push(Term {
                    condition: Condition {
                        site: ConditionSite::Bond {
                            bond: qb,
                            atoms: (bond.atom1, bond.atom2),
                        },
                        term: ti,
                        kind: bond_kind(term),
                        smarts: bond_query_to_smarts(term).unwrap_or_else(|_| "?".into()),
                        requirement: observe::describe_bond_term(term),
                    },
                    expr: TermExpr::Bond(term.clone()),
                });
                slots.push((false, qb, ti));
            }
            bond_terms.push(kept);
        }
        Terms {
            atom_terms,
            bond_terms,
            relaxable,
            slots,
        }
    }

    /// Target atoms satisfying a single-atom query (restricted to `anchor`).
    fn local_atoms(&self, expr: &AtomQuery, anchor: Option<usize>) -> Vec<usize> {
        let mut q = QueryMolecule::new();
        q.add_atom(expr.clone());
        let mut out = Vec::new();
        for_each_embedding_until(&q, self.mol, &self.match_config(), |m| {
            let t = m[0] as usize;
            if anchor.is_none_or(|a| a == t) {
                out.push(t);
            }
            true
        });
        out
    }

    fn atom_census(
        &self,
        query: &QueryMolecule,
        qa: usize,
        atom_terms: &[AtomQuery],
        anchor: Option<usize>,
    ) -> AtomDiagnostic {
        let mut terms = Vec::new();
        for (ti, term) in atom_terms.iter().enumerate() {
            let alone = self.local_atoms(term, anchor);
            let others: Vec<AtomQuery> = atom_terms
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != ti)
                .map(|(_, t)| t.clone())
                .collect();
            let others_atoms = self.local_atoms(&fold_and(others), anchor);
            let mut observed: Vec<(String, usize)> = Vec::new();
            for &t in &others_atoms {
                let value = self.facts.atom_value(term, t);
                match observed.iter_mut().find(|(v, _)| *v == value) {
                    Some((_, c)) => *c += 1,
                    None => observed.push((value, 1)),
                }
            }
            observed.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
            terms.push(TermCensus {
                condition: Condition {
                    site: ConditionSite::Atom(qa),
                    term: ti,
                    kind: atom_kind(term),
                    smarts: atom_query_to_smarts(term).unwrap_or_else(|_| "?".into()),
                    requirement: observe::describe_atom_term(term),
                },
                satisfied_alone: alone.len(),
                others_satisfied: others_atoms.len(),
                observed,
            });
        }
        AtomDiagnostic {
            query_atom: qa,
            smarts: atom_query_to_smarts(&query.atoms[qa].query).unwrap_or_else(|_| "?".into()),
            terms,
        }
    }

    fn make_cause(
        &mut self,
        run: &Run<'_>,
        combo: &[usize],
        relaxed: &QueryMolecule,
        mapping: Vec<usize>,
    ) -> Cause {
        let (query, terms, anchor, depth) = (run.query, run.terms, run.anchor, run.depth);
        // For a dropped recursive term, prefer an embedding whose atom there
        // can root the recursive pattern (its first atom's own conditions
        // hold), so the nested explanation looks at a plausible root.
        let mut mapping = mapping;
        if let [only] = combo
            && let (
                TermExpr::Atom(AtomQuery::Primitive(AtomPrimitive::Recursive(inner))),
                ConditionSite::Atom(qa),
            ) = (
                &terms.relaxable[*only].expr,
                terms.relaxable[*only].condition.site,
            )
            && let Some(root) = inner.atoms.first()
        {
            let roots = self.local_atoms(&root.query, None);
            if !roots.contains(&mapping[qa])
                && let Some(better) = self
                    .embeddings(relaxed, anchor)
                    .into_iter()
                    .find(|m| roots.contains(&m[qa]))
            {
                mapping = better;
            }
        }
        let mut observations = Vec::new();
        let mut replacements: Vec<(usize, Option<TermExpr>)> = Vec::new();
        for (i, &c) in combo.iter().enumerate() {
            let term = &terms.relaxable[c];
            match (&term.expr, term.condition.site) {
                (TermExpr::Atom(expr), ConditionSite::Atom(qa)) => {
                    let t = mapping[qa];
                    observations.push(Observation {
                        condition: i,
                        target_atoms: vec![t],
                        target_bond: None,
                        value: self.facts.atom_value(expr, t),
                    });
                    replacements
                        .push((c, self.facts.atom_replacement(expr, t).map(TermExpr::Atom)));
                }
                (TermExpr::Bond(expr), ConditionSite::Bond { atoms: (a, b), .. }) => {
                    let (ta, tb) = (mapping[a], mapping[b]);
                    let bond = self.facts.bond_between(ta, tb);
                    observations.push(Observation {
                        condition: i,
                        target_atoms: vec![ta, tb],
                        target_bond: bond,
                        value: bond
                            .map_or_else(|| "no bond".into(), |b| self.facts.bond_value(expr, b)),
                    });
                    replacements.push((
                        c,
                        bond.and_then(|b| self.facts.bond_replacement(expr, b))
                            .map(TermExpr::Bond),
                    ));
                }
                _ => unreachable!("term site and expression disagree"),
            }
        }

        let relaxed_smarts = self.verified_smarts(relaxed, anchor);

        // Alternative: replace each dropped term with the observed value.
        let mut alternative_smarts = None;
        let mut alternative_matches = Vec::new();
        if replacements.iter().any(|(_, r)| r.is_some()) {
            let alternative = build_query(query, terms, combo, &replacements);
            if let Some(Search::Found(_)) = self.search(&alternative, anchor) {
                alternative_smarts = self.verified_smarts(&alternative, anchor);
                if alternative_smarts.is_some() {
                    alternative_matches = self.match_sets(&alternative, anchor);
                }
            }
        }

        // A dropped recursive term: explain the recursive pattern at its root.
        let mut nested = None;
        if combo.len() == 1 && depth < self.config.max_recursion_depth {
            let term = &terms.relaxable[combo[0]];
            if let (
                TermExpr::Atom(AtomQuery::Primitive(AtomPrimitive::Recursive(inner))),
                ConditionSite::Atom(qa),
            ) = (&term.expr, term.condition.site)
            {
                let root = mapping[qa];
                let inner = (**inner).clone();
                nested = Some(Box::new(self.explain(&inner, Some(root), depth + 1)));
            }
        }

        Cause {
            relaxed: combo
                .iter()
                .map(|&c| terms.relaxable[c].condition.clone())
                .collect(),
            relaxed_smarts,
            mapping,
            observations,
            alternative_smarts,
            alternative_matches,
            nested,
        }
    }

    /// The query written as SMARTS, kept only when the re-parsed text still
    /// matches the target (rooted at `anchor` for a recursive pattern).
    fn verified_smarts(&mut self, query: &QueryMolecule, anchor: Option<usize>) -> Option<String> {
        let text = query_to_smarts(query).ok()?;
        let back = parse_smarts(&text).ok()?;
        if back.atoms.len() != query.atoms.len() || back.bonds.len() != query.bonds.len() {
            return None;
        }
        matches!(self.search(&back, anchor), Some(Search::Found(_))).then_some(text)
    }
}

/// Next k-combination of `0..n` in lexicographic order.
fn next_combo(combo: &mut [usize], n: usize) -> bool {
    let k = combo.len();
    let mut i = k;
    while i > 0 {
        i -= 1;
        if combo[i] < n - k + i {
            combo[i] += 1;
            for j in i + 1..k {
                combo[j] = combo[j - 1] + 1;
            }
            return true;
        }
    }
    false
}

fn fold_and(terms: Vec<AtomQuery>) -> AtomQuery {
    let mut iter = terms.into_iter();
    let Some(first) = iter.next() else {
        return AtomQuery::Primitive(AtomPrimitive::Wildcard);
    };
    iter.fold(first, |acc, t| AtomQuery::And(Box::new(acc), Box::new(t)))
}

fn fold_bond_and(terms: Vec<BondQuery>) -> BondQuery {
    let mut iter = terms.into_iter();
    let Some(first) = iter.next() else {
        return BondQuery::Primitive(BondPrimitive::Any);
    };
    iter.fold(first, |acc, t| BondQuery::And(Box::new(acc), Box::new(t)))
}

/// The replacement for slot `c`: `None` keeps the term, `Some(None)` removes
/// it.
fn edit_of<'a>(
    drop: &[usize],
    replacements: &'a [(usize, Option<TermExpr>)],
    c: usize,
) -> Option<Option<&'a TermExpr>> {
    drop.contains(&c).then(|| {
        replacements
            .iter()
            .find(|(rc, _)| *rc == c)
            .and_then(|(_, r)| r.as_ref())
    })
}

/// Fold the atom terms of query atom `site` with `drop` applied.
fn atom_site(
    terms: &Terms,
    site: usize,
    drop: &[usize],
    replacements: &[(usize, Option<TermExpr>)],
) -> AtomQuery {
    let mut kept = terms.atom_terms[site].clone();
    let mut removed = Vec::new();
    for (c, &(is_atom, slot_site, ti)) in terms.slots.iter().enumerate() {
        if is_atom && slot_site == site {
            match edit_of(drop, replacements, c) {
                Some(Some(TermExpr::Atom(q))) => kept[ti] = q.clone(),
                Some(_) => removed.push(ti),
                None => {}
            }
        }
    }
    if !removed.is_empty() {
        let mut ti = 0;
        kept.retain(|_| {
            ti += 1;
            !removed.contains(&(ti - 1))
        });
    }
    fold_and(kept)
}

/// Fold the bond terms of query bond `site` with `drop` applied.
fn bond_site(
    terms: &Terms,
    site: usize,
    drop: &[usize],
    replacements: &[(usize, Option<TermExpr>)],
) -> BondQuery {
    let mut kept = terms.bond_terms[site].clone();
    let mut removed = Vec::new();
    for (c, &(is_atom, slot_site, ti)) in terms.slots.iter().enumerate() {
        if !is_atom && slot_site == site {
            match edit_of(drop, replacements, c) {
                Some(Some(TermExpr::Bond(q))) => kept[ti] = q.clone(),
                Some(_) => removed.push(ti),
                None => {}
            }
        }
    }
    if !removed.is_empty() {
        let mut ti = 0;
        kept.retain(|_| {
            ti += 1;
            !removed.contains(&(ti - 1))
        });
    }
    fold_bond_and(kept)
}

/// `query` with the terms in `drop` removed, or replaced where
/// `replacements` gives a value for them.
fn build_query(
    query: &QueryMolecule,
    terms: &Terms,
    drop: &[usize],
    replacements: &[(usize, Option<TermExpr>)],
) -> QueryMolecule {
    QueryMolecule {
        atoms: query
            .atoms
            .iter()
            .enumerate()
            .map(|(qa, atom)| QueryAtom {
                query: atom_site(terms, qa, drop, replacements),
                atom_map: atom.atom_map,
            })
            .collect(),
        bonds: query
            .bonds
            .iter()
            .enumerate()
            .map(|(qb, bond)| QueryBond {
                atom1: bond.atom1,
                atom2: bond.atom2,
                query: bond_site(terms, qb, drop, replacements),
            })
            .collect(),
        adj: query.adj.clone(),
    }
}

/// Apply `drop` to the sites it touches in `scratch`, which otherwise holds
/// the query with nothing dropped. Passing `&[]` as `apply` restores them.
fn set_sites(scratch: &mut QueryMolecule, terms: &Terms, touched: &[usize], apply: &[usize]) {
    for &c in touched {
        let (is_atom, site, _) = terms.slots[c];
        if is_atom {
            scratch.atoms[site].query = atom_site(terms, site, apply, &[]);
        } else {
            scratch.bonds[site].query = bond_site(terms, site, apply, &[]);
        }
    }
}

fn primitive_kind(p: &AtomPrimitive) -> Option<ConditionKind> {
    Some(match p {
        AtomPrimitive::AtomicNum(_) | AtomPrimitive::Symbol(_) => ConditionKind::Element,
        AtomPrimitive::Aromatic(_) => ConditionKind::Aromaticity,
        AtomPrimitive::Charge(_) => ConditionKind::Charge,
        AtomPrimitive::HCount(_) | AtomPrimitive::ImplicitHCount(_) => ConditionKind::HydrogenCount,
        AtomPrimitive::Degree(_)
        | AtomPrimitive::TotalConnectivity(_)
        | AtomPrimitive::HeavyDegree(_) => ConditionKind::Connectivity,
        AtomPrimitive::RingMembership(_)
        | AtomPrimitive::RingSize(_)
        | AtomPrimitive::MinRingSize(_)
        | AtomPrimitive::RingCount(_)
        | AtomPrimitive::RingBondCount(_) => ConditionKind::Ring,
        AtomPrimitive::Isotope(_) => ConditionKind::Isotope,
        AtomPrimitive::Chirality(_) => ConditionKind::Stereo,
        AtomPrimitive::Valence(_) => ConditionKind::Valence,
        AtomPrimitive::Hybridization(_) => ConditionKind::Hybridization,
        AtomPrimitive::HeteroNeighborCount(_) | AtomPrimitive::AliphaticHeteroNeighborCount(_) => {
            ConditionKind::HeteroNeighbors
        }
        AtomPrimitive::Recursive(_) => ConditionKind::Recursive,
        AtomPrimitive::Wildcard => return None,
    })
}

fn atom_kind(q: &AtomQuery) -> ConditionKind {
    fn leaves(q: &AtomQuery, out: &mut Vec<ConditionKind>) {
        match q {
            AtomQuery::Primitive(p) => out.extend(primitive_kind(p)),
            AtomQuery::Not(a) => leaves(a, out),
            AtomQuery::And(a, b) | AtomQuery::Or(a, b) => {
                leaves(a, out);
                leaves(b, out);
            }
        }
    }
    let mut kinds = Vec::new();
    leaves(q, &mut kinds);
    // An element list written with organic symbols (`[Cl,Br,I]`, `[c,n]`)
    // carries aromaticity flags with each element: it is an element term.
    if kinds.contains(&ConditionKind::Element) {
        kinds.retain(|k| *k != ConditionKind::Aromaticity);
    }
    match kinds.split_first() {
        Some((first, rest)) if rest.iter().all(|k| k == first) => *first,
        _ => ConditionKind::Mixed,
    }
}

fn bond_kind(q: &BondQuery) -> ConditionKind {
    fn leaves(q: &BondQuery, out: &mut Vec<ConditionKind>) {
        match q {
            BondQuery::Any => out.push(ConditionKind::BondOrder),
            BondQuery::Primitive(p) => out.push(match p {
                BondPrimitive::Ring => ConditionKind::Ring,
                BondPrimitive::Up | BondPrimitive::Down => ConditionKind::Stereo,
                _ => ConditionKind::BondOrder,
            }),
            BondQuery::Not(a) => leaves(a, out),
            BondQuery::And(a, b) | BondQuery::Or(a, b) => {
                leaves(a, out);
                leaves(b, out);
            }
        }
    }
    let mut kinds = Vec::new();
    leaves(q, &mut kinds);
    match kinds.split_first() {
        Some((first, rest)) if rest.iter().all(|k| k == first) => *first,
        _ => ConditionKind::Mixed,
    }
}
