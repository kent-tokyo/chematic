//! Offline English compound-name tables for `chematic-resolver`, built from
//! Wikidata (CC0) by `scripts/generators/wikidata_cjk_compound_names.py
//! --english`.
//!
//! This crate only carries the gzip-compressed tables; parse them with
//! `chematic_resolver::Dictionary::from_tsv` (or enable that crate's
//! `en-names` feature, which does it for you). It is kept separate so the data
//! never enlarges builds that do not ask for it.

#![forbid(unsafe_code)]

use std::io::Read;

static NAMES_GZ: &[u8] = include_bytes!("../data/names.tsv.gz");
static COMPOUNDS_GZ: &[u8] = include_bytes!("../data/compounds.tsv.gz");

/// The compressed tables as embedded: `(names.tsv.gz, compounds.tsv.gz)`.
pub fn compressed() -> (&'static [u8], &'static [u8]) {
    (NAMES_GZ, COMPOUNDS_GZ)
}

fn gunzip(bytes: &[u8]) -> String {
    let mut s = String::new();
    flate2::read::GzDecoder::new(bytes)
        .read_to_string(&mut s)
        .expect("embedded dictionary table is valid gzip UTF-8");
    s
}

/// Decompressed `names.tsv` (`name<TAB>lang<TAB>qid`, `lang` is always `en`).
pub fn names_tsv() -> String {
    gunzip(NAMES_GZ)
}

/// Decompressed `compounds.tsv` (`qid<TAB>inchikeys<TAB>smiles<TAB>cas<TAB>cids`).
pub fn compounds_tsv() -> String {
    gunzip(COMPOUNDS_GZ)
}

#[cfg(test)]
mod tests {
    #[test]
    fn tables_decompress_and_have_the_documented_shape() {
        let names = super::names_tsv();
        let compounds = super::compounds_tsv();
        assert!(names.lines().count() > 1000);
        assert!(compounds.lines().count() > 1000);
        assert!(names.lines().all(|l| l.split('\t').count() == 3));
        assert!(compounds.lines().all(|l| l.split('\t').count() == 5));
        assert!(names.lines().any(|l| l.starts_with("aspirin\ten\t")));
    }
}
