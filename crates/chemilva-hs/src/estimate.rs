use crate::substances::{Substance, Substances, is_valid_cas};
use crate::{
    Candidate, Code, Composition, Evidence, EvidenceKind, IntendedUse, Level, MatchKind, National,
    Product, State, Status, Suggestion, Table,
};
use chemilva_core::Error;

const NOTE_1: &str = "chapter 29 note 1 / chapter 28 note 1";

/// Proposes candidates for one chemically defined substance.
#[derive(Debug, Clone)]
pub struct Estimator {
    table: Table,
    substances: Substances,
}

fn note(detail: impl Into<String>) -> Evidence {
    Evidence {
        kind: EvidenceKind::ChapterNote,
        detail: detail.into(),
    }
}

impl Estimator {
    pub fn new(table: Table) -> Result<Self, Error> {
        Ok(Self {
            table,
            substances: Substances::bundled()?,
        })
    }

    pub fn suggest(&self, product: &Product) -> Result<Suggestion, Error> {
        if product.direction != self.table.dataset().direction {
            return Err(Error("product and table trade directions differ".into()));
        }
        let cas = product
            .cas
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty());
        if let Some(cas) = cas.filter(|c| !is_valid_cas(c)) {
            return Err(Error(format!("invalid CAS registry number: {cas}")));
        }
        let name = product
            .name
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty());
        let smiles = product
            .smiles
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty());
        let mut result = Suggestion {
            status: Status::Unknown,
            candidates: Vec::new(),
            missing_information: Vec::new(),
            notes: Vec::new(),
            requires_review: true,
            basis: self.table.basis(&product.as_of),
        };
        if !self.table.covers(&product.as_of) {
            result
                .notes
                .push(note("the basis date is outside the table's period"));
            return Ok(result);
        }
        let by_cas = cas.and_then(|c| self.substances.by_cas(c));
        let by_name = name.and_then(|n| self.substances.by_name(n));
        if cas.is_none() && name.is_none() && smiles.is_none() {
            result.status = Status::NeedsInformation;
            result.missing_information = vec!["cas".into(), "name".into(), "smiles".into()];
            return Ok(result);
        }
        if let Some(reason) = self.outside_scope(product, by_cas.or(by_name)) {
            result.status = Status::OutOfScope;
            result.notes.push(note(reason));
            return Ok(result);
        }
        if is_preparation(product.composition.as_ref()) {
            self.preparation(product, &mut result);
            return Ok(result);
        }
        if let Some(missing) = missing_for_composition(product.composition.as_ref()) {
            result.status = Status::NeedsInformation;
            result.missing_information = missing;
            result.notes.push(note(NOTE_1));
            return Ok(result);
        }
        let mut conflict = match (by_cas, by_name, cas, name) {
            (Some(a), Some(b), ..) if a.cas != b.cas => Some(format!(
                "the CAS number and the name are different substances: {} and {}",
                a.cas, b.cas
            )),
            _ => None,
        };
        let aqueous = product.composition == Some(Composition::AqueousSolution);
        let mut candidates = self.named(by_cas, by_name, name, aqueous);
        self.check_structure(smiles, &mut candidates, &mut conflict, &mut result.notes)?;
        if let Some(detail) = conflict {
            result.status = Status::ConflictingEvidence;
            result.notes.push(Evidence {
                kind: EvidenceKind::Structure,
                detail,
            });
        } else {
            result.status = match candidates.len() {
                0 => Status::Unknown,
                1 => Status::SingleCandidate,
                _ => Status::MultipleCandidates,
            };
        }
        if candidates.is_empty() && smiles.is_none() {
            result.missing_information.push("smiles".into());
        }
        result.candidates = candidates;
        Ok(result)
    }

    /// Why the goods do not belong to these chapters, if that is already clear.
    fn outside_scope(&self, product: &Product, found: Option<&Substance>) -> Option<String> {
        if let Some(to) = found
            .and_then(|s| s.excluded.as_deref())
            .filter(|_| !is_preparation(product.composition.as_ref()))
        {
            return Some(format!("classified in {to}"));
        }
        let by_use = match product.intended_use {
            Some(IntendedUse::DosedMedicament) => Some("chapter 30 (dosed or retail medicaments)"),
            Some(IntendedUse::Fertiliser) => Some("chapter 31 (fertilisers)"),
            Some(IntendedUse::Colouring) => Some("chapter 32 (colouring matter and paints)"),
            Some(IntendedUse::Cosmetic) => Some("chapter 33 (perfumery and cosmetics)"),
            Some(IntendedUse::Chemical) | None => None,
        };
        if let Some(chapter) = by_use {
            return Some(format!("check {chapter}"));
        }
        None
    }

    /// Mixtures leave chapters 28 and 29; chapter 38 is chosen by function.
    fn preparation(&self, product: &Product, result: &mut Suggestion) {
        result.notes.push(note(format!(
            "not a chemically defined substance, so not chapter 28 or 29 ({NOTE_1})"
        )));
        let Some(function) = product.preparation_function else {
            result.status = Status::NeedsInformation;
            result.missing_information = vec!["preparation_function".into()];
            return;
        };
        let Some(heading) = function.heading() else {
            result.status = Status::Unknown;
            result.notes.push(note(
                "38.24 is residual: rule out the headings of other chapters first",
            ));
            return;
        };
        let evidence = Evidence {
            kind: EvidenceKind::ChapterNote,
            detail: format!(
                "stated function: {function:?}; check that no more specific heading applies"
            ),
        };
        result.candidates.extend(
            heading
                .parse()
                .ok()
                .and_then(|c| self.candidate(&c, evidence)),
        );
        result.status = if result.candidates.is_empty() {
            Status::Unknown
        } else {
            Status::SingleCandidate
        };
    }

    /// Candidates from the substance list and from tariff descriptions.
    fn named(
        &self,
        by_cas: Option<&Substance>,
        by_name: Option<&Substance>,
        name: Option<&str>,
        aqueous: bool,
    ) -> Vec<Candidate> {
        let listed = |s: &Substance| {
            let code = s.aqueous_code.as_ref().filter(|_| aqueous);
            code.or(s.code.as_ref()).cloned()
        };
        // A dry-form line that shares the name must not reappear from the
        // description search below.
        let replaced: Vec<String> = [by_cas, by_name]
            .into_iter()
            .flatten()
            .filter(|s| aqueous && s.aqueous_code.is_some())
            .filter_map(|s| s.code.clone())
            .collect();
        let mut candidates: Vec<Candidate> = Vec::new();
        let mut add = |code: &str, kind: EvidenceKind, detail: String| {
            let Ok(code) = code.parse::<Code>() else {
                return;
            };
            if let Some(c) = candidates.iter_mut().find(|c| c.code == code) {
                c.evidence.push(Evidence { kind, detail });
            } else if let Some(c) = self.candidate(&code, Evidence { kind, detail }) {
                candidates.push(c);
            }
        };
        if let Some((s, code)) = by_cas.and_then(|s| Some((s, listed(s)?))) {
            add(
                &code,
                EvidenceKind::CasNumber,
                format!("CAS {} is listed for this line", s.cas),
            );
        }
        if let Some((s, code)) = by_name.and_then(|s| Some((s, listed(s)?))) {
            add(
                &code,
                EvidenceKind::SubstanceName,
                format!("name of CAS {}", s.cas),
            );
        }
        if let Some(found) = name.and_then(|n| {
            self.table
                .search(n, &self.table.dataset().effective_from, usize::MAX)
                .ok()
        }) {
            for m in found.matches {
                let dry = replaced.iter().any(|c| c == m.entry.node.code.as_str());
                if m.kind == MatchKind::Exact && m.entry.level == Level::Subheading && !dry {
                    add(
                        m.entry.node.code.as_str(),
                        EvidenceKind::TariffDescription,
                        format!("the line reads {}", m.entry.node.name),
                    );
                }
            }
        }
        candidates
    }

    fn candidate(&self, code: &Code, evidence: Evidence) -> Option<Candidate> {
        let entry = self
            .table
            .lookup(code, &self.table.dataset().effective_from);
        let found = (entry.state == State::Found).then_some(entry.entry?)?;
        let node = found.node;
        let national = self
            .table
            .dataset()
            .nodes
            .iter()
            .filter(|n| {
                n.code.level() == Level::Statistical
                    && n.code.as_str().starts_with(node.code.as_str())
            })
            .map(|n| National {
                code: n.code.clone(),
                name: n.name.clone(),
                groups: n.groups.clone(),
            })
            .collect();
        Some(Candidate {
            national: if node.code.level() == Level::Heading {
                Vec::new()
            } else {
                national
            },
            code: node.code.clone(),
            level: node.code.level(),
            name: node.name,
            name_en: node.name_en,
            evidence: vec![evidence],
        })
    }

    /// A SMILES either supports the named candidates, contradicts them or, when
    /// nothing is named, proposes a heading.
    #[cfg(feature = "structure")]
    fn check_structure(
        &self,
        smiles: Option<&str>,
        candidates: &mut Vec<Candidate>,
        conflict: &mut Option<String>,
        notes: &mut Vec<Evidence>,
    ) -> Result<(), Error> {
        let Some(smiles) = smiles else {
            return Ok(());
        };
        let reading = crate::structure::read(smiles)?;
        let Some(heading) = reading.heading else {
            notes.push(Evidence {
                kind: EvidenceKind::Structure,
                detail: format!(
                    "no heading from the structure: {}",
                    reading.reason.unwrap_or("unknown")
                ),
            });
            return Ok(());
        };
        let detail = if reading.groups.is_empty() {
            format!("hydrocarbon: heading {heading}")
        } else {
            format!("{}: heading {heading}", reading.groups.join(", "))
        };
        let evidence = Evidence {
            kind: EvidenceKind::Structure,
            detail,
        };
        if candidates.is_empty() {
            candidates.extend(
                heading
                    .parse()
                    .ok()
                    .and_then(|c| self.candidate(&c, evidence)),
            );
            return Ok(());
        }
        for c in candidates.iter_mut() {
            // Chapter 28 lines are inorganic and have no structural rule.
            if c.code.chapter() != "29" {
                continue;
            }
            if c.code.as_str().starts_with(heading) {
                c.evidence.push(evidence.clone());
            } else {
                *conflict = Some(format!(
                    "{}, but the named line is {}",
                    evidence.detail, c.code
                ));
            }
        }
        Ok(())
    }

    #[cfg(not(feature = "structure"))]
    fn check_structure(
        &self,
        smiles: Option<&str>,
        _: &mut Vec<Candidate>,
        _: &mut Option<String>,
        notes: &mut Vec<Evidence>,
    ) -> Result<(), Error> {
        if smiles.is_some() {
            notes.push(Evidence {
                kind: EvidenceKind::Structure,
                detail: "the SMILES was not read: build with the structure feature".into(),
            });
        }
        Ok(())
    }
}

/// A preparation, or a solution whose solvent goes beyond safety or transport.
fn is_preparation(composition: Option<&Composition>) -> bool {
    matches!(
        composition,
        Some(
            Composition::Preparation
                | Composition::SolutionInSolvent {
                    for_safety_or_transport_only: Some(false),
                    ..
                }
                | Composition::SolutionInSolvent {
                    suited_to_specific_use: Some(true),
                    ..
                }
        )
    )
}

fn missing_for_composition(composition: Option<&Composition>) -> Option<Vec<String>> {
    match composition {
        None => Some(vec!["composition".into()]),
        Some(Composition::SolutionInSolvent {
            for_safety_or_transport_only,
            suited_to_specific_use,
        }) if for_safety_or_transport_only.is_none() || suited_to_specific_use.is_none() => {
            let mut missing = Vec::new();
            if for_safety_or_transport_only.is_none() {
                missing.push("composition.for_safety_or_transport_only".into());
            }
            if suited_to_specific_use.is_none() {
                missing.push("composition.suited_to_specific_use".into());
            }
            Some(missing)
        }
        _ => None,
    }
}
