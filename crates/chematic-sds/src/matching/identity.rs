//! Do the CAS number, name and InChIKey of each component point to one substance?
use crate::{Error, StructuredDocument};
use chematic_regulatory::{Catalog, Date, Identifier, registry::Law, registry::Registry};
use chematic_resolver::{Dictionary, normalize_name};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub(crate) const LAWS: [Law; 3] = [Law::JpIshl, Law::JpPdscl, Law::JpCscl];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[non_exhaustive]
pub enum IdentityStatus {
    /// Every identifier a source knows agrees.
    Consistent,
    /// A source assigns the identifiers to different substances.
    Conflict,
    /// Several substances match, or only the connectivity agrees.
    Ambiguous,
    /// No source covers enough of the identifiers to compare them.
    Undetermined,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct IdentityResult {
    pub component_id: String,
    pub status: IdentityStatus,
    pub findings: Vec<String>,
}

/// What the sources say about one identifier.
#[derive(Default)]
struct Known {
    cas: BTreeSet<String>,
    names: BTreeSet<String>,
    inchikeys: BTreeSet<String>,
}

struct Sources<'a> {
    prtr: &'static Catalog,
    registry: &'static Registry,
    dictionary: Option<&'a Dictionary>,
    as_of: &'a Date,
}

impl Sources<'_> {
    fn lookup(&self, query: &Identifier) -> Result<Known, Error> {
        let mut known = Known::default();
        for row in self.prtr.lookup(query, "JP", self.as_of)?.matches {
            known.cas.extend(row.cas);
            known.names.insert(normalize_name(&row.name));
        }
        for law in LAWS {
            for m in self.registry.lookup(query, law, self.as_of)?.matches {
                // A row naming several substances identifies none of them.
                if m.entry.cas_numbers.len() == 1 {
                    known.cas.extend(m.entry.cas_numbers);
                    known
                        .names
                        .extend(m.entry.names.iter().map(|n| normalize_name(n)));
                }
            }
        }
        if let (Some(dictionary), Identifier::Name(name)) = (self.dictionary, query) {
            for entry in dictionary.lookup(name) {
                known.cas.extend(entry.cas.iter().cloned());
                known.inchikeys.extend(entry.inchikeys.iter().cloned());
            }
        }
        Ok(known)
    }
}

fn compare(
    cas: Option<&str>,
    name: &str,
    inchikey: Option<&str>,
    sources: &Sources,
) -> Result<(IdentityStatus, Vec<String>), Error> {
    use IdentityStatus::{Ambiguous, Conflict, Consistent, Undetermined};
    let mut findings = Vec::new();
    let mut verdicts = Vec::new();
    let by_name = sources.lookup(&Identifier::Name(name.into()))?;
    if let Some(cas) = cas.filter(|c| chematic_resolver::is_valid_cas(c)) {
        let by_cas = sources.lookup(&Identifier::Cas(cas.into()))?;
        if by_cas.names.contains(&normalize_name(name)) || by_name.cas.contains(cas) {
            verdicts.push(if by_name.cas.len() > 1 {
                Ambiguous
            } else {
                Consistent
            });
        } else if !by_name.cas.is_empty() {
            let others = by_name.cas.iter().cloned().collect::<Vec<_>>().join(", ");
            findings.push(format!("the name belongs to CAS {others}, not {cas}"));
            verdicts.push(Conflict);
        } else {
            findings.push("no source links this name to the CAS number".into());
            verdicts.push(Undetermined);
        }
    } else {
        findings.push("no valid CAS number".into());
        verdicts.push(Undetermined);
    }
    if let Some(key) = inchikey {
        let connectivity = |k: &str| k.split('-').next().map(str::to_string);
        if by_name.inchikeys.contains(key) {
            verdicts.push(Consistent);
        } else if by_name
            .inchikeys
            .iter()
            .any(|k| connectivity(k) == connectivity(key))
        {
            findings.push("InChIKey differs in stereochemistry, isotope or charge".into());
            verdicts.push(Ambiguous);
        } else if !by_name.inchikeys.is_empty() {
            findings.push("InChIKey does not match the name".into());
            verdicts.push(Conflict);
        }
    }
    let status = [Conflict, Ambiguous, Consistent]
        .into_iter()
        .find(|s| verdicts.contains(s))
        .unwrap_or(Undetermined);
    Ok((status, findings))
}

/// Compare identifiers of every component against the bundled Japanese lists
/// and, when supplied, a name dictionary. InChIKeys are compared only with the
/// dictionary; SMILES is not interpreted.
pub fn check_identity(
    document: &StructuredDocument,
    as_of: &Date,
    dictionary: Option<&Dictionary>,
) -> Result<Vec<IdentityResult>, Error> {
    let sources = Sources {
        prtr: Catalog::japan()?,
        registry: Registry::japan()?,
        dictionary,
        as_of,
    };
    let details = document.details.composition.as_ref();
    document
        .document
        .composition
        .components
        .iter()
        .map(|c| {
            let inchikey = details
                .and_then(|d| d.components.iter().find(|x| x.id == c.id))
                .and_then(|x| x.inchikey.as_deref());
            let (status, findings) = compare(c.cas.as_deref(), &c.name, inchikey, &sources)?;
            Ok(IdentityResult {
                component_id: c.id.clone(),
                status,
                findings,
            })
        })
        .collect()
}
