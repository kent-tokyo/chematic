//! RDKit `SaltRemover` port, with per-salt fragment counts.
//!
//! [`SaltRemover`] follows `rdkit.Chem.SaltRemover.SaltRemover` (RDKit
//! 2026.09): salts are SMARTS patterns tried in definition order, each one
//! deleting every fragment it matches entirely
//! (`Chem.DeleteSubstructs(mol, salt, onlyFrags=True)`), repeated until the
//! atom count stops falling. With `dont_remove_everything`, a pattern that
//! would leave no atoms is skipped, and stripping stops once one fragment is
//! left. [`SaltRemover::rdkit_default`] uses the patterns of RDKit's
//! `Data/Salts.txt`.
//!
//! RDKit's `StripMolWithDeleted` returns the salt patterns that removed
//! something, but not how many fragments each removed or what they were
//! (rdkit/rdkit#5345, #8507). [`SaltStripResult::deleted`] carries both:
//! every pattern that removed fragments, in the order RDKit lists it, with
//! the fragment count and each distinct removed fragment's canonical SMILES
//! and multiplicity. So `CN(C)C.Cl.Cl.Br` gives one `[Cl,Br,I]` entry with
//! count 3 (`Cl` × 2, `Br` × 1).
//!
//! Differences from RDKit: the stripped molecule is not re-sanitized (no
//! chematic edit is), and patterns are SMARTS only (RDKit also reads SMILES
//! and mol files).

use std::collections::BTreeMap;

use chematic_core::Molecule;
use chematic_smarts::QueryMolecule;

use crate::substruct_edit::{SubstructQuery, delete_substructs_with_chirality};

/// The salt patterns of RDKit's `Data/Salts.txt`, in file order, with the
/// file's trailing comments as labels.
pub const RDKIT_DEFAULT_SALTS: &[(&str, &str)] = &[
    ("[Cl,Br,I]", ""),
    ("[Li,Na,K,Ca,Mg]", ""),
    ("[O,N]", ""),
    ("[N](=O)(O)O", ""),
    ("[P](=O)(O)(O)O", ""),
    ("[P](F)(F)(F)(F)(F)F", ""),
    ("[S](=O)(=O)(O)O", ""),
    ("[CH3][S](=O)(=O)(O)", ""),
    ("c1cc([CH3])ccc1[S](=O)(=O)(O)", "p-Toluene sulfonate"),
    ("[CH3]C(=O)O", "Acetic acid"),
    ("FC(F)(F)C(=O)O", "TFA"),
    ("OC(=O)C=CC(=O)O", "Fumarate/Maleate"),
    ("OC(=O)C(=O)O", "Oxalate"),
    ("OC(=O)C(O)C(O)C(=O)O", "Tartrate"),
    ("C1CCCCC1[NH]C1CCCCC1", "Dicylcohexylammonium"),
];

/// A salt definition that did not parse as SMARTS.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SaltDefinitionError {
    /// 1-based line of the definition text (0 for a single pattern).
    pub line: usize,
    /// The offending definition, as RDKit's `ValueError` reports it.
    pub definition: String,
    /// Parser message.
    pub message: String,
}

impl std::fmt::Display for SaltDefinitionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "invalid salt SMARTS {:?} (line {}): {}",
            self.definition, self.line, self.message
        )
    }
}
impl std::error::Error for SaltDefinitionError {}

/// One salt pattern.
#[derive(Clone, Debug)]
pub struct SaltPattern {
    /// SMARTS text as defined.
    pub smarts: String,
    /// Free-text label (the definition line's trailing comment), may be empty.
    pub label: String,
    query: QueryMolecule,
}

/// A removed fragment and how many copies of it a pattern removed.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct RemovedFragment {
    /// Canonical SMILES of the fragment.
    pub smiles: String,
    /// Number of identical copies removed.
    pub count: usize,
}

/// A salt pattern that removed at least one fragment.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub struct DeletedSalt {
    /// The pattern's SMARTS text (RDKit lists the pattern molecule).
    pub smarts: String,
    /// The pattern's label, may be empty.
    pub label: String,
    /// Total number of fragments this pattern removed.
    pub count: usize,
    /// Distinct removed fragments, sorted by canonical SMILES.
    pub fragments: Vec<RemovedFragment>,
}

/// Output of [`SaltRemover::strip`].
#[derive(Clone)]
pub struct SaltStripResult {
    /// The stripped molecule.
    pub mol: Molecule,
    /// Patterns that removed fragments, in the order they were applied.
    pub deleted: Vec<DeletedSalt>,
}

impl SaltStripResult {
    /// Total number of fragments removed.
    pub fn removed_count(&self) -> usize {
        self.deleted.iter().map(|d| d.count).sum()
    }
}

/// RDKit-compatible salt stripper.
#[derive(Clone, Debug)]
pub struct SaltRemover {
    salts: Vec<SaltPattern>,
    use_chirality: bool,
}

impl SaltRemover {
    /// RDKit's default salt list ([`RDKIT_DEFAULT_SALTS`]).
    pub fn rdkit_default() -> Self {
        let salts = RDKIT_DEFAULT_SALTS
            .iter()
            .map(|(smarts, label)| SaltPattern {
                smarts: (*smarts).to_string(),
                label: (*label).to_string(),
                query: chematic_smarts::parse_smarts(smarts).expect("built-in salt SMARTS parses"),
            })
            .collect();
        Self {
            salts,
            use_chirality: false,
        }
    }

    /// Parse definitions in RDKit's `Salts.txt` format: one SMARTS per line,
    /// `//` starts a comment, text after the first space or tab is a label,
    /// blank lines are skipped.
    pub fn from_definitions(text: &str) -> Result<Self, SaltDefinitionError> {
        let mut salts = Vec::new();
        for (i, raw) in text.lines().enumerate() {
            let line = raw.split("//").next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            let (smarts, label) = match line.find([' ', '\t']) {
                Some(pos) => (&line[..pos], line[pos..].trim()),
                None => (line, ""),
            };
            let query = chematic_smarts::parse_smarts(smarts).map_err(|e| SaltDefinitionError {
                line: i + 1,
                definition: line.to_string(),
                message: e.to_string(),
            })?;
            salts.push(SaltPattern {
                smarts: smarts.to_string(),
                label: label.to_string(),
                query,
            });
        }
        Ok(Self {
            salts,
            use_chirality: false,
        })
    }

    /// RDKit's `useChirality` option for pattern matching.
    pub fn with_chirality(mut self, use_chirality: bool) -> Self {
        self.use_chirality = use_chirality;
        self
    }

    /// The patterns, in application order.
    pub fn salts(&self) -> &[SaltPattern] {
        &self.salts
    }

    /// `StripMol` / `StripMolWithDeleted`, with removed-fragment counts.
    pub fn strip(&self, mol: &Molecule, dont_remove_everything: bool) -> SaltStripResult {
        let mut deleted = Vec::new();
        if dont_remove_everything && fragment_count(mol) <= 1 {
            return SaltStripResult {
                mol: mol.clone(),
                deleted,
            };
        }
        let mut current = mol.clone();
        for salt in &self.salts {
            let before = current.atom_count();
            let next = self.apply_pattern(&current, salt, dont_remove_everything);
            if next.atom_count() != before {
                deleted.push(deleted_entry(salt, &current, &next));
                current = next;
                if dont_remove_everything && fragment_count(&current) <= 1 {
                    break;
                }
            }
        }
        SaltStripResult {
            mol: current,
            deleted,
        }
    }

    /// `StripMol`: the stripped molecule only.
    pub fn strip_mol(&self, mol: &Molecule, dont_remove_everything: bool) -> Molecule {
        self.strip(mol, dont_remove_everything).mol
    }

    fn apply_pattern(&self, mol: &Molecule, salt: &SaltPattern, not_everything: bool) -> Molecule {
        let mut n_atoms = mol.atom_count();
        if n_atoms == 0 {
            return mol.clone();
        }
        let delete = |m: &Molecule| {
            delete_substructs_with_chirality(
                m,
                SubstructQuery::Smarts(&salt.query),
                true,
                self.use_chirality,
            )
        };
        let first = delete(mol);
        if not_everything && first.atom_count() == 0 {
            return mol.clone();
        }
        let mut res = first;
        while res.atom_count() > 0 && n_atoms > res.atom_count() {
            n_atoms = res.atom_count();
            let t = delete(&res);
            if not_everything && t.atom_count() == 0 {
                break;
            }
            res = t;
        }
        res
    }
}

impl Default for SaltRemover {
    fn default() -> Self {
        Self::rdkit_default()
    }
}

fn fragment_count(mol: &Molecule) -> usize {
    if mol.atom_count() == 0 {
        0
    } else {
        mol.fragments_with_source_atoms().len()
    }
}

fn fragment_smiles(mol: &Molecule) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::new();
    if mol.atom_count() == 0 {
        return counts;
    }
    for frag in mol.fragments() {
        *counts
            .entry(chematic_smiles::canonical_smiles(&frag))
            .or_insert(0) += 1;
    }
    counts
}

fn deleted_entry(salt: &SaltPattern, before: &Molecule, after: &Molecule) -> DeletedSalt {
    let after_counts = fragment_smiles(after);
    let fragments: Vec<RemovedFragment> = fragment_smiles(before)
        .into_iter()
        .filter_map(|(smiles, n)| {
            let removed = n - after_counts.get(&smiles).copied().unwrap_or(0).min(n);
            (removed > 0).then_some(RemovedFragment {
                smiles,
                count: removed,
            })
        })
        .collect();
    DeletedSalt {
        smarts: salt.smarts.clone(),
        label: salt.label.clone(),
        count: fragments.iter().map(|f| f.count).sum(),
        fragments,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn smi(s: &str) -> Molecule {
        chematic_smiles::parse(s).unwrap()
    }

    fn atoms_after(remover: &SaltRemover, s: &str, keep: bool) -> usize {
        remover.strip_mol(&smi(s), keep).atom_count()
    }

    #[test]
    fn rdkit_doctests() {
        let r = SaltRemover::from_definitions("[Cl,Br]").unwrap();
        assert_eq!(r.salts().len(), 1);
        assert_eq!(atoms_after(&r, "CN(C)C.Cl", false), 4);
        assert_eq!(atoms_after(&r, "CN(C)C.Cl.Cl.Br", false), 4);
        assert_eq!(atoms_after(&r, "CN(Br)Cl", false), 4);
        assert_eq!(atoms_after(&r, "CN(Br)Cl.Cl", false), 4);
        assert_eq!(atoms_after(&r, "C[NH+](C)(C).[Cl-]", false), 4);
        let d = SaltRemover::rdkit_default();
        assert_eq!(atoms_after(&d, "CC(=O)O.[Na]", false), 0);
        assert_eq!(atoms_after(&d, "CC(=O)O.[Na]", true), 4);
        assert_eq!(atoms_after(&d, "Cl.Cl", true), 2);
    }

    #[test]
    fn counts_identical_fragments() {
        let r = SaltRemover::from_definitions("[Cl,Br]").unwrap();
        let res = r.strip(&smi("CN(C)C.Cl.Cl.Br"), false);
        assert_eq!(res.deleted.len(), 1);
        let d = &res.deleted[0];
        assert_eq!(d.smarts, "[Cl,Br]");
        assert_eq!(d.count, 3);
        assert_eq!(
            d.fragments,
            vec![
                RemovedFragment {
                    smiles: "Br".into(),
                    count: 1
                },
                RemovedFragment {
                    smiles: "Cl".into(),
                    count: 2
                },
            ]
        );
        assert_eq!(res.removed_count(), 3);
    }

    #[test]
    fn deleted_patterns_in_application_order() {
        let d = SaltRemover::rdkit_default();
        let res = d.strip(&smi("OC(=O)C=CC(=O)O.CCN(CC)CC.[Na+].[Cl-].O"), false);
        let pats: Vec<&str> = res.deleted.iter().map(|x| x.smarts.as_str()).collect();
        assert_eq!(
            pats,
            vec!["[Cl,Br,I]", "[Li,Na,K,Ca,Mg]", "[O,N]", "OC(=O)C=CC(=O)O"]
        );
        assert_eq!(res.deleted[3].label, "Fumarate/Maleate");
        assert_eq!(res.mol.atom_count(), 7);
    }

    #[test]
    fn single_fragment_untouched_with_keep() {
        let d = SaltRemover::rdkit_default();
        let res = d.strip(&smi("[Na+]"), true);
        assert!(res.deleted.is_empty());
        assert_eq!(res.mol.atom_count(), 1);
    }

    #[test]
    fn definition_parsing() {
        let r = SaltRemover::from_definitions("// c\n\n[Na]\tsodium // x\nCl\n").unwrap();
        assert_eq!(r.salts().len(), 2);
        assert_eq!(r.salts()[0].label, "sodium");
        let err = SaltRemover::from_definitions("[Cl,fail]").unwrap_err();
        assert_eq!(err.line, 1);
        assert_eq!(err.definition, "[Cl,fail]");
    }

    #[test]
    fn chirality_option_default_and_definition_errors() {
        let r = SaltRemover::from_definitions("F[C@H](Cl)Br").unwrap();
        // Opposite configuration: removed unless chirality is matched.
        let mol = "CCO.F[C@@H](Cl)Br";
        assert_eq!(atoms_after(&r, mol, false), 3);
        let chiral = r.with_chirality(true);
        assert_eq!(atoms_after(&chiral, mol, false), 7);
        assert_eq!(atoms_after(&chiral, "CCO.F[C@H](Cl)Br", false), 3);
        assert_eq!(
            SaltRemover::default().salts().len(),
            SaltRemover::rdkit_default().salts().len()
        );
        let err = SaltRemover::from_definitions("[Cl]\n\n[Na label").unwrap_err();
        assert_eq!(err.line, 3);
        let text = err.to_string();
        assert!(
            text.starts_with("invalid salt SMARTS \"[Na label\" (line 3): "),
            "{text}"
        );
    }
}
