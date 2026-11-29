//! Streamable HTTP mirrors `resources/read`'s `uri` into the required
//! `Mcp-Name` header, like a tool or prompt name.
use chematic_mcp::HttpConfig;
use chematic_mcp::http::{HttpRequest, handle_http_request};
use serde_json::{Value, json};

#[test]
fn resources_read_without_a_mirrored_uri_header_is_a_header_mismatch() {
    let body = json!({
        "jsonrpc": "2.0",
        "id": 7,
        "method": "resources/read",
        "params": {
            "uri": "chematic://example",
            "_meta": {
                "io.modelcontextprotocol/protocolVersion": "2026-07-28",
                "io.modelcontextprotocol/clientInfo": { "name": "http-test", "version": "1.0.0" },
                "io.modelcontextprotocol/clientCapabilities": {}
            }
        }
    })
    .to_string();
    let request = HttpRequest {
        method: "POST".into(),
        path: "/mcp".into(),
        headers: [
            ("host", "127.0.0.1:3000"),
            ("content-type", "application/json"),
            ("mcp-protocol-version", "2026-07-28"),
            ("mcp-method", "resources/read"),
        ]
        .into_iter()
        .map(|(name, value)| (name.to_owned(), value.to_owned()))
        .collect(),
        body: body.into_bytes(),
    };
    let response = handle_http_request(&request, &HttpConfig::default());
    assert_eq!(response.status, 400);
    let reply: Value = serde_json::from_slice(&response.body).unwrap();
    assert_eq!(reply["error"]["message"], "missing Mcp-Name header");
}
