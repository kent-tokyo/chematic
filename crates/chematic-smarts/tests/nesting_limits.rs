//! Deeply nested or very long queries return an error or a value on a
//! 2 MiB stack.

use chematic_smarts::{SmartsError, parse_smarts};

fn on_small_stack(f: impl FnOnce() + Send + 'static) {
    std::thread::Builder::new()
        .stack_size(2 * 1024 * 1024)
        .spawn(f)
        .unwrap()
        .join()
        .unwrap();
}

fn branches(n: usize) -> String {
    format!("{}C{}", "C(".repeat(n), ")".repeat(n))
}

fn too_deep(s: &str) {
    assert_eq!(
        parse_smarts(s).unwrap_err(),
        SmartsError::RecursionDepthExceeded
    );
}

#[test]
fn branch_depth_is_bounded() {
    on_small_stack(|| {
        parse_smarts(&branches(499)).unwrap();
        parse_smarts(&branches(500)).unwrap();
        too_deep(&branches(501));
        too_deep(&branches(30_000));
    });
}

#[test]
fn expression_operators_are_bounded() {
    on_small_stack(|| {
        parse_smarts(&format!("[{}C]", "!".repeat(1000))).unwrap();
        too_deep(&format!("[{}C]", "!".repeat(200_000)));
        too_deep(&format!("C{}-C", "!".repeat(200_000)));
        for op in [";", ",", "&", ""] {
            parse_smarts(&format!("[C{}]", format!("{op}C").repeat(1000))).unwrap();
            too_deep(&format!("[C{}]", format!("{op}C").repeat(30_000)));
        }
        for op in [";", ",", "&", ""] {
            too_deep(&format!("C-{}C", format!("{op}-").repeat(30_000)));
        }
    });
}

#[test]
fn long_chains_parse_match_and_drop() {
    on_small_stack(|| {
        let query = parse_smarts(&"C".repeat(30_000)).unwrap();
        let mol = chematic_smiles::parse("CCO").unwrap();
        assert!(chematic_smarts::find_matches(&query, &mol).is_empty());
    });
}
