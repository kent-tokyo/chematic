//! `parse_iupac_name`: an offline name to SMILES tool.

use serde_json::{Value, json};

fn call(arguments: Value) -> Value {
    let request = json!({
        "jsonrpc": "2.0", "id": 1, "method": "tools/call",
        "params": {"name": "parse_iupac_name", "arguments": arguments}
    });
    chematic_mcp::handle_line(&request.to_string()).unwrap()
}

#[test]
fn reads_a_name_and_refuses_an_unsupported_one() {
    let read = call(json!({"name": "ethanol"})).to_string();
    assert!(read.contains("C(C)O"), "{read}");
    let refused = call(json!({"name": "xyzzyane"})).to_string();
    assert!(refused.contains("unsupported text"), "{refused}");
    let missing = call(json!({})).to_string();
    assert!(missing.contains("name"), "{missing}");
}
