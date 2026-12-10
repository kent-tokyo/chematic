//! Algebraic round-trip laws, checked as seeded property tests over real
//! corpora.
//!
//! The RDKit parity tests compare one output with an oracle. These tests
//! need no oracle: they check that pairs of inverse operations compose to
//! the identity (up to the canonical SMILES), whatever the input. Each law
//! is checked on every molecule of a corpus with seeded random permutations,
//! so a failure is reproducible from the line number and seed it prints.
//!
//! Laws (`canon` = `canonical_smiles`):
//! - **Order**: `canon(renumber(m, perm)) == canon(m)` for a random atom
//!   permutation, and `canon(parse(random_smiles(m, seed))) == canon(m)`.
//! - **Write**: `canon(parse(write(m))) == canon(m)` and
//!   `canon(parse(canon(m))) == canon(m)`.
//! - **Hydrogens**: `canon(remove_h(add_h(m))) == canon(m)`, `add_h` is
//!   idempotent, and `add_h` keeps the total hydrogen count.
//! - **Fragments**: joining the canonical SMILES of `m.fragments()` with
//!   `.` and parsing gives `canon(m)`, and fragment atom counts sum to
//!   the molecule's.
//!
//! A law that fails on a known residual is recorded in the ceiling of its
//! corpus, as in `canonical_idempotency_corpus_standardized.rs`: a new
//! failure above the ceiling fails CI, and fixing a residual means lowering
//! the ceiling.

use chematic_chem::{add_hydrogens, remove_hydrogens};
use chematic_core::{AtomIdx, Molecule};
use chematic_smiles::{canonical_smiles, parse, random_smiles, write};

const CHEMBL_ACCURACY_CORPUS: &str =
    include_str!("../../../scripts/fixtures/chembl_accuracy_corpus_4999.smi");
const NCI_FIRST_5K_CORPUS: &str =
    include_str!("../../../scripts/fixtures/nci_first_5k_smiles_only.smi");

/// SplitMix64: a tiny deterministic generator, so a failing seed reproduces
/// on every platform without a dependency.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Fisher-Yates permutation of `0..n`.
    fn permutation(&mut self, n: usize) -> Vec<AtomIdx> {
        let mut order: Vec<AtomIdx> = (0..n as u32).map(AtomIdx).collect();
        for i in (1..n).rev() {
            let j = (self.next() % (i as u64 + 1)) as usize;
            order.swap(i, j);
        }
        order
    }
}

fn reparse_canon(smiles: &str) -> Result<String, String> {
    parse(smiles)
        .map(|m| canonical_smiles(&m))
        .map_err(|e| format!("re-parse of '{smiles}' failed: {e}"))
}

fn total_h(mol: &Molecule) -> usize {
    let explicit = (0..mol.atom_count())
        .filter(|&i| mol.atom(AtomIdx(i as u32)).element.atomic_number() == 1)
        .count();
    let implicit: usize = (0..mol.atom_count())
        .map(|i| mol.implicit_hydrogen_count(AtomIdx(i as u32)) as usize)
        .sum();
    explicit + implicit
}

/// Check every law on `mol`; return one line per broken law.
fn broken_laws(mol: &Molecule, seed: u64) -> Vec<String> {
    let mut broken = Vec::new();
    let canon = canonical_smiles(mol);
    let mut rng = SplitMix64(seed);
    let expect = |broken: &mut Vec<String>, law: &str, got: Result<String, String>| match got {
        Ok(s) if s == canon => {}
        Ok(s) => broken.push(format!("{law}: '{s}' != '{canon}'")),
        Err(e) => broken.push(format!("{law}: {e}")),
    };

    // Order.
    let perm = rng.permutation(mol.atom_count());
    expect(
        &mut broken,
        "renumber",
        mol.renumber_atoms(&perm)
            .map(|m| canonical_smiles(&m))
            .map_err(|e| e.to_string()),
    );
    expect(
        &mut broken,
        "random_smiles",
        reparse_canon(&random_smiles(mol, rng.next())),
    );

    // Write.
    expect(&mut broken, "write", reparse_canon(&write(mol)));
    expect(&mut broken, "canonical", reparse_canon(&canon));

    // Hydrogens.
    let with_h = add_hydrogens(mol);
    expect(
        &mut broken,
        "add_h/remove_h",
        Ok(canonical_smiles(&remove_hydrogens(&with_h))),
    );
    let with_h_canon = canonical_smiles(&with_h);
    let twice = canonical_smiles(&add_hydrogens(&with_h));
    if twice != with_h_canon {
        broken.push(format!("add_h idempotence: '{twice}' != '{with_h_canon}'"));
    }
    let (before, after) = (total_h(mol), total_h(&with_h));
    if before != after {
        broken.push(format!("add_h hydrogen count: {after} != {before}"));
    }

    // Fragments.
    let fragments = mol.fragments();
    let atoms: usize = fragments.iter().map(Molecule::atom_count).sum();
    if atoms != mol.atom_count() {
        broken.push(format!(
            "fragment atom count: {atoms} != {}",
            mol.atom_count()
        ));
    }
    let joined: Vec<String> = fragments.iter().map(canonical_smiles).collect();
    expect(
        &mut broken,
        "fragments/join",
        reparse_canon(&joined.join(".")),
    );

    broken
}

fn assert_laws(label: &str, corpus: &str, ceiling: usize) {
    let mut failures = Vec::new();
    let mut checked = 0usize;
    for (line_no, line) in corpus.lines().enumerate() {
        let smi = line.split_whitespace().next().unwrap_or("");
        if smi.is_empty() {
            continue;
        }
        let Ok(mol) = parse(smi) else {
            // Parse refusals are covered by the parser's own tests.
            continue;
        };
        checked += 1;
        let seed = 0xC0FF_EE00 ^ line_no as u64;
        for law in broken_laws(&mol, seed) {
            failures.push(format!(
                "line {} seed {seed:#x} '{smi}': {law}",
                line_no + 1
            ));
        }
    }
    assert!(checked > 4_000, "{label}: only {checked} molecules parsed");
    assert!(
        failures.len() <= ceiling,
        "{label}: {} broken laws (ceiling {ceiling}) over {checked} molecules:\n{}",
        failures.len(),
        failures.join("\n")
    );
    eprintln!(
        "{label}: {} broken laws (ceiling {ceiling}) over {checked} molecules",
        failures.len()
    );
}

#[test]
fn round_trip_laws_hold_on_chembl_corpus() {
    assert_laws("ChEMBL 4999", CHEMBL_ACCURACY_CORPUS, 0);
}

#[test]
fn round_trip_laws_hold_on_nci_corpus() {
    assert_laws("NCI first 5k", NCI_FIRST_5K_CORPUS, 0);
}

#[test]
fn permutation_is_a_bijection() {
    let mut rng = SplitMix64(7);
    for n in [0usize, 1, 2, 17, 100] {
        let mut perm: Vec<u32> = rng.permutation(n).into_iter().map(|a| a.0).collect();
        perm.sort_unstable();
        assert_eq!(perm, (0..n as u32).collect::<Vec<_>>());
    }
}

/// Regression found by the fragments law: `Molecule::fragments` rebuilt each
/// fragment from bare atoms and bonds, dropping the stereo neighbour order
/// and double-bond directions, so ring stereocentres could invert and E/Z
/// was lost (986 of 4,999 ChEMBL molecules, including the largest-fragment
/// parent of chiral salts).
#[test]
fn fragments_keep_stereo() {
    for (salt, parent) in [
        ("C[C@H]1CCCN1.Cl", "C[C@H]1CCCN1"),
        ("Cl.C[C@@H]1CC[C@H](O)CN1", "C[C@@H]1CC[C@H](O)CN1"),
        ("[Na+].C/C=C/C1CC1", "C/C=C/C1CC1"),
        (
            "CC(=O)N[C@@H]1[C@@H](O)[C@@H](O)[C@@H](CO)O[C@H]1O",
            "CC(=O)N[C@@H]1[C@@H](O)[C@@H](O)[C@@H](CO)O[C@H]1O",
        ),
    ] {
        let mol = parse(salt).unwrap();
        let expected = canonical_smiles(&parse(parent).unwrap());
        let fragments: Vec<String> = mol.fragments().iter().map(canonical_smiles).collect();
        assert!(
            fragments.contains(&expected),
            "{salt}: {fragments:?} lacks {expected}"
        );
        let largest = chematic_chem::standardize::rdkit_largest_fragment(&mol);
        assert_eq!(
            canonical_smiles(&largest),
            expected,
            "{salt}: largest fragment"
        );
    }
}
