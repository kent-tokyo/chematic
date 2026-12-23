//! Deeply nested or very long SMARTS return an error or a value on a 2 MiB
//! stack.

use chematic_smiles::{rdkit_reaction_to_smarts, rdkit_smarts_to_smarts};

#[test]
fn rdkit_smarts_writer_nesting_is_bounded() {
    std::thread::Builder::new()
        .stack_size(2 * 1024 * 1024)
        .spawn(|| {
            let branches = |n: usize| format!("{}C{}", "C(".repeat(n), ")".repeat(n));
            let recursive = |n: usize| format!("{}C{}", "[$(".repeat(n), ")]".repeat(n));
            rdkit_smarts_to_smarts(&branches(500)).unwrap();
            rdkit_smarts_to_smarts(&recursive(100)).unwrap();
            assert!(rdkit_smarts_to_smarts(&branches(30_000)).is_err());
            assert!(rdkit_smarts_to_smarts(&recursive(30_000)).is_err());
            for text in [
                format!("[{}C]", "!".repeat(200_000)),
                format!("C{}-C", "!".repeat(200_000)),
                format!("[C{}]", ";C".repeat(30_000)),
                format!("[C{}]", ",N".repeat(30_000)),
                format!("C-{}C", ";-".repeat(30_000)),
            ] {
                assert!(rdkit_smarts_to_smarts(&text).is_err());
                assert!(rdkit_reaction_to_smarts(&format!("{text}>>C")).is_err());
            }
            for text in [
                format!("[{}C]", "!".repeat(1000)),
                format!("[C{}]", ";C".repeat(1000)),
                format!("[C{}]", ",N".repeat(1000)),
                format!("C-{}C", ";-".repeat(1000)),
            ] {
                rdkit_smarts_to_smarts(&text).unwrap();
            }
        })
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn a_lone_dollar_field_has_no_labels() {
    let parsed = chematic_smiles::cx::parse_cxsmiles("CC |$|");
    if let Ok(cx) = parsed {
        assert!(cx.atom_labels.iter().all(Option::is_none));
    }
}
