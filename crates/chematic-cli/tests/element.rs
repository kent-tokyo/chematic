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
