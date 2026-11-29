//! Regression tests for GHSA-54g7-x72h-p42v: SMILES writing must not
//! overflow the native stack on graphs the parser accepts.
//!
//! The parser accepts up to 100 000 atoms in a single chain or ring. The
//! writers (plain, random, CXSMILES, canonical) and the canonical search's
//! automorphism and individualize-refine steps used to recurse once per
//! atom, so such inputs aborted the process with a stack overflow (not a
//! recoverable panic). Every walk is now iterative.
//!
//! Each case runs on a thread with a deliberately small stack (256 KiB),
//! so it fails if any per-atom recursion comes back, even at sizes small
//! enough to keep the (super-linear) canonical search quick in debug builds.

use chematic_smiles::{
    canonical_smiles, parse, parse_cxsmiles, random_smiles, write, write_cxsmiles,
    write_with_atom_order,
};

const SMALL_STACK: usize = 256 * 1024;

fn on_small_stack<F: FnOnce() + Send + 'static>(f: F) {
    std::thread::Builder::new()
        .stack_size(SMALL_STACK)
        .spawn(f)
        .expect("spawn test thread")
        .join()
        .expect("test thread panicked");
}

fn chain(n: usize) -> String {
    "C".repeat(n)
}

fn ring(n: usize) -> String {
    format!("C1{}C1", "C".repeat(n - 2))
}

fn aromatic_ring(n: usize) -> String {
    format!("c1{}c1", "c".repeat(n - 2))
}

fn fragments(n: usize) -> String {
    vec!["C"; n].join(".")
}

/// The parser's own atom ceiling: the largest input it accepts.
const PARSER_MAX_ATOMS: usize = 100_000;

#[test]
fn write_round_trips_parser_maximum_chain_and_rings() {
    on_small_stack(|| {
        for smiles in [
            chain(PARSER_MAX_ATOMS),
            ring(PARSER_MAX_ATOMS),
            aromatic_ring(PARSER_MAX_ATOMS),
        ] {
            let mol = parse(&smiles).expect("parser accepts its maximum size");
            assert_eq!(mol.atom_count(), PARSER_MAX_ATOMS);
            let (written, order) = write_with_atom_order(&mol);
            assert_eq!(written, smiles, "linear input is written back verbatim");
            assert_eq!(order.len(), PARSER_MAX_ATOMS);
            let back = parse(&written).expect("written SMILES reparses");
            assert_eq!(back.atom_count(), mol.atom_count());
            assert_eq!(back.bond_count(), mol.bond_count());
        }
    });
}

#[test]
fn write_handles_deep_branch_nesting_without_recursion() {
    // Every atom but the last opens a branch on the writer side when the
    // DFS meets a long side chain first; a comb keeps the main chain as the
    // last child and every substituent as a parenthesized branch.
    on_small_stack(|| {
        let comb = "C(C)".repeat(PARSER_MAX_ATOMS / 2);
        let mol = parse(&comb).unwrap();
        let written = write(&mol);
        let back = parse(&written).unwrap();
        assert_eq!(back.atom_count(), PARSER_MAX_ATOMS);
        assert_eq!(back.bond_count(), mol.bond_count());
    });
}

#[test]
fn random_and_cx_writers_handle_parser_maximum_chain() {
    on_small_stack(|| {
        let smiles = chain(PARSER_MAX_ATOMS);
        let mol = parse(&smiles).unwrap();
        let random = random_smiles(&mol, 7);
        assert_eq!(parse(&random).unwrap().atom_count(), PARSER_MAX_ATOMS);

        let cx = parse_cxsmiles(&ring(PARSER_MAX_ATOMS)).unwrap();
        let written = write_cxsmiles(&cx);
        assert_eq!(parse(&written).unwrap().atom_count(), PARSER_MAX_ATOMS);
    });
}

#[test]
fn canonical_smiles_does_not_recurse_per_atom() {
    // A symmetric chain drives the automorphism backtracker to full depth;
    // `C.C.C...` drives the individualize-refine search one level per
    // fragment. Both exceeded a 256 KiB stack well below these sizes before
    // the fix.
    on_small_stack(|| {
        let n = 3_000;
        for smiles in [chain(n), fragments(n)] {
            let mol = parse(&smiles).unwrap();
            let canonical = canonical_smiles(&mol);
            let back = parse(&canonical).expect("canonical SMILES reparses");
            assert_eq!(back.atom_count(), n);
            assert_eq!(back.bond_count(), mol.bond_count());
        }
    });
}

#[test]
fn write_numbers_more_than_u16_ring_closures() {
    // 22 000 bicyclobutane-like cages = 66 000 ring closures in one call.
    // The plain writer's label counter was a `u16`: it overflowed (debug
    // panic) or wrapped (release) past 65 535.
    on_small_stack(|| {
        let smiles = vec!["C12C3C1C23"; 22_000].join(".");
        let mol = parse(&smiles).unwrap();
        let written = write(&mol);
        assert!(written.contains("%(66000)"), "labels keep increasing");
        let back = parse(&written).unwrap();
        assert_eq!(back.atom_count(), mol.atom_count());
        assert_eq!(back.bond_count(), mol.bond_count());
    });
}
