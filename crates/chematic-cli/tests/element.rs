use std::process::Command;

#[test]
fn element_lookup_handles_names_numbers_and_missing_values() {
    let binary = env!("CARGO_BIN_EXE_chematic");
    for query in ["iron", "Fe", "26"] {
        let result = Command::new(binary)
            .args(["element", query])
            .output()
            .unwrap();
        assert!(result.status.success());
        let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
        assert_eq!(value["symbol"], "Fe");
        assert_eq!(value["atomic_number"], 26);
        assert_eq!(value["group"], 8);
    }
    let result = Command::new(binary)
        .args(["element", "Og"])
        .output()
        .unwrap();
    let value: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert!(value["electronegativity_pauling"].is_null());
    assert!(
        !Command::new(binary)
            .args(["element", "invalid"])
            .output()
            .unwrap()
            .status
            .success()
    );
}

#[test]
fn element_search_combines_filters_and_bounds() {
    let binary = env!("CARGO_BIN_EXE_chematic");
    let out = Command::new(binary)
        .args([
            "element-search",
            "--group",
            "17",
            "--range",
            "melting_point_k:170:300",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(
        value["results"],
        serde_json::json!([{"atomic_number":17,"symbol":"Cl"},{"atomic_number":35,"symbol":"Br"}])
    );
    for args in [
        vec!["element-search", "--block", "g"],
        vec!["element-search", "--range", "unknown::"],
        vec!["element-search", "--range", "density_g_cm3:bad:5"],
    ] {
        assert!(
            !Command::new(binary)
                .args(args)
                .output()
                .unwrap()
                .status
                .success()
        );
    }
}
