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

#[test]
fn suggest_reads_a_product_file() {
    let path = std::env::temp_dir().join(format!("chemilva-hs-{}.json", std::process::id()));
    std::fs::write(
        &path,
        r#"{"smiles":"CCCCCCO","composition":{"kind":"substance"},"direction":"import","as_of":"2026-12-28"}"#,
    )
    .unwrap();
    let (status, found) = run(&["hs", "suggest", path.to_str().unwrap()]);
    std::fs::remove_file(path).unwrap();
    assert_eq!(status, Some(0));
    assert_eq!(found["status"], "single_candidate");
    assert_eq!(found["candidates"][0]["code"], "2905");
    assert_eq!(found["requires_review"], true);
}
