#![cfg(feature = "hs")]
use std::process::Command;

fn run(args: &[&str]) -> (Option<i32>, serde_json::Value) {
    let output = Command::new(env!("CARGO_BIN_EXE_chemilva"))
        .args(args)
        .output()
        .unwrap();
    let json = serde_json::from_slice(&output.stdout).unwrap_or_default();
    (output.status.code(), json)
}

#[test]
fn lookup_and_search() {
    let (status, found) = run(&["hs", "lookup", "2914.11-000", "--as-of", "2026-12-28"]);
    assert_eq!((status, found["state"].as_str()), (Some(0), Some("found")));
    assert_eq!(found["entry"]["name"], "アセトン");
    assert_eq!(found["basis"]["direction"], "import");

    let (status, found) = run(&[
        "hs",
        "search",
        "メタノール",
        "--direction",
        "export",
        "--limit",
        "1",
        "--as-of",
        "2026-12-28",
    ]);
    assert_eq!(status, Some(0));
    assert_eq!(found["matches"][0]["code"], "290511");

    let (status, _) = run(&["hs", "lookup", "29141", "--as-of", "2026-12-28"]);
    assert_eq!(status, Some(2));
}
