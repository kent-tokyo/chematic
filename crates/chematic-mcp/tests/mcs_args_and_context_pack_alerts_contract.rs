//! `find_mcs` argument refusals, and the markdown context pack listing both
//! PAINS and Brenk alerts.

use serde_json::{Value, json};

fn call(name: &str, arguments: Value) -> Value {
    let request = json!({
        "jsonrpc": "2.0", "id": 1, "method": "tools/call",
        "params": {"name": name, "arguments": arguments}
    });
    chematic_mcp::handle_line(&request.to_string()).unwrap()
}

#[test]
fn find_mcs_refuses_missing_or_non_string_lists() {
    for arguments in [json!({}), json!({"smiles_list": ["CCO", 7]})] {
        let response = call("find_mcs", arguments);
        assert!(
            response.get("error").is_some() || response["result"]["isError"] == true,
            "{response}"
        );
    }
}

#[test]
fn markdown_context_pack_lists_pains_and_brenk_alerts() {
    let response = call(
        "molecule_context_pack",
        json!({"smiles": "S=C1SC(=Cc2ccccc2)C(=O)N1", "format": "markdown"}),
    );
    let text = response.to_string();
    assert!(text.contains("PAINS: "), "{text}");
    assert!(text.contains("Brenk: "), "{text}");
}
