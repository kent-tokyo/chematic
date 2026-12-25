//! Offline compound-name dictionary (no network).
//!
//! The data is two tab-separated tables, as produced by
//! `scripts/generators/wikidata_cjk_compound_names.py` from Wikidata (CC0):
//!
//! - names: `name<TAB>lang<TAB>id` (names already normalised with
//!   [`crate::normalize_name`], `lang` is `en`, `ja`, `zh` or `ko`)
//! - compounds: `id<TAB>inchikeys<TAB>smiles<TAB>cas<TAB>cids`, where
//!   several values in one cell are separated by `|`
//!
//! The tables are not part of this crate; the optional
//! `chematic-names-cjk` crate (feature `cjk-names`) and the Python
//! `chematic-names-cjk` package ship them. English names come from
//! `chematic-names-en` (feature `en-names`).

use std::collections::HashMap;

use crate::{Lang, normalize_name};

/// One compound record of the dictionary.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct DictEntry {
    /// Source record id (a Wikidata QID such as `Q18216`).
    pub id: String,
    /// Standard InChIKeys recorded for the compound (usually one).
    pub inchikeys: Vec<String>,
    /// SMILES recorded for the compound (isomeric when available).
    pub smiles: Vec<String>,
    /// CAS registry numbers.
    pub cas: Vec<String>,
    /// PubChem CIDs.
    pub cids: Vec<u64>,
}

/// Error from parsing dictionary tables.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DictError(pub String);

impl std::fmt::Display for DictError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for DictError {}

/// `Aspirin` -> `aspirin`. Only a capital followed by a small letter is
/// lowered, so stereo and locant prefixes (`L-`, `N,N-`) are left alone.
fn decapitalize(name: &str) -> Option<String> {
    let mut chars = name.chars();
    let first = chars.next()?;
    let capitalized = first.is_ascii_uppercase() && chars.next()?.is_ascii_lowercase();
    capitalized.then(|| format!("{}{}", first.to_ascii_lowercase(), &name[1..]))
}

/// An in-memory name → compound dictionary.
#[derive(Debug, Clone, Default)]
pub struct Dictionary {
    entries: Vec<DictEntry>,
    /// normalised name -> (entry index, language) pairs
    by_name: HashMap<String, Vec<(u32, Lang)>>,
    /// entry index -> (name, language), for reverse lookups
    names_of: Vec<Vec<(String, Lang)>>,
    /// InChIKey -> entry indices
    by_inchikey: HashMap<String, Vec<u32>>,
}

fn split_cell(s: &str) -> Vec<String> {
    s.split('|')
        .filter(|v| !v.is_empty())
        .map(str::to_string)
        .collect()
}

impl Dictionary {
    /// Parse the two tables. Lines that are empty are skipped; malformed
    /// lines are errors (with their 1-based line number).
    pub fn from_tsv(names: &str, compounds: &str) -> Result<Dictionary, DictError> {
        let mut d = Dictionary::default();
        let mut index: HashMap<String, u32> = HashMap::new();
        for (no, line) in compounds.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 5 || f[0].is_empty() {
                return Err(DictError(format!(
                    "compounds line {}: expected 5 fields",
                    no + 1
                )));
            }
            let cids = split_cell(f[4])
                .iter()
                .map(|c| c.parse::<u64>())
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| DictError(format!("compounds line {}: bad CID", no + 1)))?;
            let i = d.entries.len() as u32;
            let entry = DictEntry {
                id: f[0].to_string(),
                inchikeys: split_cell(f[1]),
                smiles: split_cell(f[2]),
                cas: split_cell(f[3]),
                cids,
            };
            for k in &entry.inchikeys {
                d.by_inchikey.entry(k.clone()).or_default().push(i);
            }
            index.insert(entry.id.clone(), i);
            d.entries.push(entry);
            d.names_of.push(Vec::new());
        }
        for (no, line) in names.lines().enumerate() {
            if line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 3 || f[0].is_empty() {
                return Err(DictError(format!(
                    "names line {}: expected 3 fields",
                    no + 1
                )));
            }
            let lang = Lang::parse(f[1])
                .ok_or_else(|| DictError(format!("names line {}: unknown language", no + 1)))?;
            // Names whose compound has no structure row are skipped.
            let Some(&i) = index.get(f[2]) else { continue };
            let list = d.by_name.entry(f[0].to_string()).or_default();
            if !list.contains(&(i, lang)) {
                list.push((i, lang));
            }
            d.names_of[i as usize].push((f[0].to_string(), lang));
        }
        Ok(d)
    }

    /// The embedded English dictionary (trivial names included) from the
    /// `chematic-names-en` crate, parsed once per process. The name parser
    /// does not use it.
    #[cfg(feature = "en-names")]
    #[cfg_attr(docsrs, doc(cfg(feature = "en-names")))]
    pub fn english() -> &'static Dictionary {
        static D: std::sync::OnceLock<Dictionary> = std::sync::OnceLock::new();
        D.get_or_init(|| {
            Dictionary::from_tsv(
                &chematic_names_en::names_tsv(),
                &chematic_names_en::compounds_tsv(),
            )
            .expect("embedded English dictionary parses")
        })
    }

    /// The embedded Japanese/Chinese/Korean dictionary from the
    /// `chematic-names-cjk` crate, parsed once per process.
    #[cfg(feature = "cjk-names")]
    #[cfg_attr(docsrs, doc(cfg(feature = "cjk-names")))]
    pub fn cjk() -> &'static Dictionary {
        static D: std::sync::OnceLock<Dictionary> = std::sync::OnceLock::new();
        D.get_or_init(|| {
            Dictionary::from_tsv(
                &chematic_names_cjk::names_tsv(),
                &chematic_names_cjk::compounds_tsv(),
            )
            .expect("embedded CJK dictionary parses")
        })
    }

    /// Number of compound records.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// `true` when the dictionary has no records.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Number of distinct names.
    pub fn name_count(&self) -> usize {
        self.by_name.len()
    }

    /// Compounds whose name (in any language) equals `name` after
    /// [`normalize_name`]. A sentence-case word such as `Aspirin` is also
    /// found as `aspirin`; other capitals are significant. Several entries mean the name is ambiguous.
    pub fn lookup(&self, name: &str) -> Vec<&DictEntry> {
        let key = normalize_name(name);
        let mut seen = Vec::new();
        let hits = self.by_name.get(&key);
        if let Some(hits) = hits.or_else(|| self.by_name.get(&decapitalize(&key)?)) {
            for &(i, _) in hits {
                if !seen.contains(&i) {
                    seen.push(i);
                }
            }
        }
        seen.into_iter()
            .map(|i| &self.entries[i as usize])
            .collect()
    }

    /// Compounds recorded under `inchikey`.
    pub fn by_inchikey(&self, inchikey: &str) -> Vec<&DictEntry> {
        self.by_inchikey
            .get(inchikey)
            .map(|v| v.iter().map(|&i| &self.entries[i as usize]).collect())
            .unwrap_or_default()
    }

    /// Names recorded for the compound(s) with `inchikey`, optionally only
    /// those of one language, sorted and de-duplicated.
    pub fn names_for_inchikey(&self, inchikey: &str, lang: Option<Lang>) -> Vec<&str> {
        let mut out: Vec<&str> = self
            .by_inchikey
            .get(inchikey)
            .into_iter()
            .flatten()
            .flat_map(|&i| self.names_of[i as usize].iter())
            .filter(|(_, l)| lang.is_none_or(|want| *l == want))
            .map(|(n, _)| n.as_str())
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(feature = "cjk-names")]
    #[test]
    fn embedded_cjk_dictionary() {
        let d = Dictionary::cjk();
        assert!(d.len() > 10_000);
        let hit = d.lookup("アスピリン");
        assert!(hit.iter().any(|e| {
            e.inchikeys
                .iter()
                .any(|k| k == "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")
        }));
    }

    #[cfg(feature = "en-names")]
    #[test]
    fn embedded_english_dictionary() {
        let d = Dictionary::english();
        for (name, key) in [
            ("Aspirin", "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"),
            ("caffeine", "RYYVLZVUVIJVGH-UHFFFAOYSA-N"),
            ("L-alanine", "QNAYBMKLOCPYGJ-REOHCLBHSA-N"),
        ] {
            let hit = d.lookup(name);
            assert!(
                hit.iter().any(|e| e.inchikeys.iter().any(|k| k == key)),
                "{name}"
            );
        }
    }

    #[test]
    fn sentence_case_is_found_in_lower_case() {
        let d = Dictionary::from_tsv("aspirin\ten\tQ18216\nl-x\ten\tQ18216\n", COMPOUNDS).unwrap();
        assert_eq!(d.lookup("Aspirin").len(), 1);
        assert!(d.lookup("ASPIRIN").is_empty());
        assert!(d.lookup("L-x").is_empty());
        assert!(d.lookup("").is_empty());
    }

    const NAMES: &str = "アスピリン\tja\tQ18216\nアセチルサリチル酸\tja\tQ18216\n阿司匹林\tzh\tQ18216\n아스피린\tko\tQ18216\n\
酢酸\tja\tQ47512\n醋酸\tzh\tQ47512\n乙酸\tzh\tQ47512\n共通名\tja\tQ1\n共通名\tja\tQ2\n孤立\tja\tQ999\n";
    const COMPOUNDS: &str = "Q18216\tBSYNRYMUTXBXSQ-UHFFFAOYSA-N\tCC(=O)OC1=CC=CC=C1C(=O)O\t50-78-2\t2244\n\
Q47512\tQTBSBXVTEAMEQO-UHFFFAOYSA-N\tCC(=O)O\t64-19-7\t176\n\
Q1\tAAAAAAAAAAAAAA-BBBBBBBBBB-N\t\t\t\n\
Q2\tCCCCCCCCCCCCCC-BBBBBBBBBB-N\tC|N\t1-11-1|2-22-2\t5|6\n";

    #[test]
    fn lookup_and_reverse() {
        let d = Dictionary::from_tsv(NAMES, COMPOUNDS).unwrap();
        assert_eq!(d.len(), 4);
        assert!(!d.is_empty());
        assert_eq!(d.name_count(), 8);
        let e = d.lookup("　アスピリン ");
        assert_eq!(e.len(), 1);
        assert_eq!(e[0].cids, vec![2244]);
        assert_eq!(e[0].cas, vec!["50-78-2"]);
        assert_eq!(d.lookup("共通名").len(), 2);
        assert!(d.lookup("孤立").is_empty());
        assert!(d.lookup("unknown").is_empty());
        let q2 = d.lookup("共通名")[1];
        assert_eq!(q2.smiles, vec!["C", "N"]);
        assert_eq!(q2.cids, vec![5, 6]);
        assert_eq!(
            d.names_for_inchikey("QTBSBXVTEAMEQO-UHFFFAOYSA-N", Some(Lang::Zh)),
            vec!["乙酸", "醋酸"]
        );
        assert_eq!(
            d.names_for_inchikey("BSYNRYMUTXBXSQ-UHFFFAOYSA-N", None)
                .len(),
            4
        );
        assert_eq!(d.by_inchikey("BSYNRYMUTXBXSQ-UHFFFAOYSA-N")[0].id, "Q18216");
        assert!(d.by_inchikey("X").is_empty());
    }

    #[test]
    fn malformed_tables() {
        assert!(Dictionary::from_tsv("", "Q1\tK\n").is_err());
        assert!(Dictionary::from_tsv("", "Q1\tK\t\t\tx\n").is_err());
        assert!(Dictionary::from_tsv("a\tja\n", COMPOUNDS).is_err());
        assert!(Dictionary::from_tsv("a\tfr\tQ1\n", COMPOUNDS).is_err());
        let e = Dictionary::from_tsv("", "\n\tK\t\t\t\n").unwrap_err();
        assert!(e.to_string().contains("line 2"));
        // duplicate name rows are not double counted
        let d = Dictionary::from_tsv("x\tja\tQ1\nx\tja\tQ1\n", COMPOUNDS).unwrap();
        assert_eq!(d.lookup("x").len(), 1);
    }
}
