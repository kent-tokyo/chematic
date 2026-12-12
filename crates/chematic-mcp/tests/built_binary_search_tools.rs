//! The search tools that report their limits, called on the built
//! `chematic-mcp` binary over every transport: legacy stdio, the 2026-07-28
//! stateless stdio dialect and Streamable HTTP. Each transport must list the
//! tools, give the same chemistry for every call, and every structured answer
//! must conform to the tool's published output schema.

use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpStream;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use std::time::Duration;

use serde_json::{Value, json};

const BIN: &str = env!("CARGO_BIN_EXE_chematic-mcp");

/// `(tool, arguments)`; every call must give the same answer on every
/// transport. Calls whose arguments the tool refuses must be refused on
/// every transport.
fn cases() -> Vec<(&'static str, Value)> {
    [
        (
            "find_mcs_checked",
            json!({ "smiles_list": ["c1ccccc1", "c1ccccc1O"] }),
        ),
        ("find_mcs_checked", json!({ "smiles_list": ["C", "N"] })),
        (
            "find_mcs_checked",
            json!({ "smiles_list": ["c1ccncc1", "c1ccccc1", "Cc1ccccc1"] }),
        ),
        (
            "find_mcs",
            json!({ "smiles_list": ["c1ccccc1", "c1ccccc1O"] }),
        ),
        ("find_mcs_checked", json!({ "smiles_list": ["C1CC", "C"] })),
    ]
    .into_iter()
    .chain(EXPLAIN_PAIRS.iter().flat_map(|&(smiles, smarts)| {
        let args = json!({ "smiles": smiles, "smarts": smarts });
        [("explain_smarts", args.clone()), ("smarts_match", args)]
    }))
    .chain(compare_cases())
    .collect()
}

fn four() -> Value {
    json!([
        { "id": "ethanol", "smiles": "CCO" },
        { "id": "phenol", "smiles": "Oc1ccccc1" },
        { "id": "acetic_acid", "smiles": "CC(=O)O" },
        { "id": "acetone", "smiles": "CC(=O)C" }
    ])
}

/// compare_smarts calls, after the explain pairs.
fn compare_cases() -> Vec<(&'static str, Value)> {
    vec![
        (
            "compare_smarts",
            json!({ "old_smarts": "[OX2H]", "new_smarts": "[OX2H][CX4]", "molecules": four() }),
        ),
        (
            "compare_smarts",
            json!({ "old_smarts": "[OX2H][CX4]", "new_smarts": "[OX2H]", "molecules": four() }),
        ),
        (
            "compare_smarts",
            json!({ "old_smarts": "O", "new_smarts": "N", "molecules": [
                { "id": "bad", "smiles": "C1CC" }, { "id": "n", "smiles": "CN" }
            ] }),
        ),
        (
            "compare_smarts",
            json!({ "old_smarts": "O", "new_smarts": "N", "molecules": [
                { "id": "x", "smiles": "C" }, { "id": "x", "smiles": "N" }
            ] }),
        ),
    ]
}

/// `(smiles, smarts)` explained and matched on every transport.
const EXPLAIN_PAIRS: &[(&str, &str)] = &[
    ("c1ccccc1", "[C]"),
    ("CCO", "CO"),
    ("C1=CC=CC=C1", "c1ccccc1"),
    ("c1ccccc1OC", "[$(c[OH])]"),
    ("C", "[13C]"),
    ("CC", "CCCC"),
    ("CCO", "[C"),
];

/// Index of the first `EXPLAIN_PAIRS` call in `cases()`.
const EXPLAIN_START: usize = 5;

fn meta() -> Value {
    json!({
        "io.modelcontextprotocol/protocolVersion": "2026-07-28",
        "io.modelcontextprotocol/clientInfo": { "name": "built-binary-test", "version": "1.0.0" },
        "io.modelcontextprotocol/clientCapabilities": {}
    })
}

/// A tool answer reduced to what must agree across transports.
#[derive(Debug, PartialEq)]
enum Answer {
    Ok(Value),
    Refused,
}

struct StdioServer {
    child: Child,
    stdin: ChildStdin,
    stdout: BufReader<ChildStdout>,
}

impl StdioServer {
    fn spawn() -> Self {
        let mut child = Command::new(BIN)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        let stdin = child.stdin.take().unwrap();
        let stdout = BufReader::new(child.stdout.take().unwrap());
        Self {
            child,
            stdin,
            stdout,
        }
    }

    fn send(&mut self, message: &Value) {
        writeln!(self.stdin, "{message}").unwrap();
        self.stdin.flush().unwrap();
    }

    fn request(&mut self, message: &Value) -> Value {
        self.send(message);
        let mut line = String::new();
        self.stdout.read_line(&mut line).unwrap();
        serde_json::from_str(&line).unwrap_or_else(|e| panic!("{e}: {line}"))
    }
}

impl Drop for StdioServer {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn modern_request(id: i64, method: &str, mut params: Value) -> Value {
    params
        .as_object_mut()
        .unwrap()
        .insert("_meta".into(), meta());
    json!({ "jsonrpc": "2.0", "id": id, "method": method, "params": params })
}

fn modern_answer(response: &Value) -> Answer {
    if response.get("error").is_some() {
        return Answer::Refused;
    }
    let result = &response["result"];
    if result["isError"] == true {
        return Answer::Refused;
    }
    Answer::Ok(result["structuredContent"].clone())
}

/// Legacy stdio: `initialize` handshake, results as JSON text content.
fn legacy_answers(calls: &[(&str, Value)]) -> (Vec<String>, Vec<Answer>) {
    let mut server = StdioServer::spawn();
    let init = server.request(&json!({
        "jsonrpc": "2.0", "id": 0, "method": "initialize",
        "params": { "protocolVersion": "2024-11-05", "capabilities": {} }
    }));
    assert_eq!(init["result"]["protocolVersion"], "2024-11-05");
    server.send(&json!({ "jsonrpc": "2.0", "method": "notifications/initialized", "params": {} }));
    let list =
        server.request(&json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/list", "params": {} }));
    let names = tool_names(&list["result"]);
    let answers = calls
        .iter()
        .enumerate()
        .map(|(i, (name, arguments))| {
            let response = server.request(&json!({
                "jsonrpc": "2.0", "id": i + 2, "method": "tools/call",
                "params": { "name": name, "arguments": arguments }
            }));
            if response.get("error").is_some() || response["result"]["isError"] == true {
                return Answer::Refused;
            }
            let text = response["result"]["content"][0]["text"].as_str().unwrap();
            Answer::Ok(serde_json::from_str(text).unwrap())
        })
        .collect();
    (names, answers)
}

/// 2026-07-28 stateless stdio: `_meta` on every request.
fn modern_stdio_answers(calls: &[(&str, Value)]) -> (Value, Vec<Answer>) {
    let mut server = StdioServer::spawn();
    let list = server.request(&modern_request(1, "tools/list", json!({})));
    let answers = calls
        .iter()
        .enumerate()
        .map(|(i, (name, arguments))| {
            let response = server.request(&modern_request(
                i as i64 + 2,
                "tools/call",
                json!({ "name": name, "arguments": arguments }),
            ));
            modern_answer(&response)
        })
        .collect();
    (list["result"].clone(), answers)
}

struct Http {
    child: Child,
    addr: String,
}

impl Http {
    fn spawn() -> Self {
        let mut child = Command::new(BIN)
            .args(["--transport", "streamable-http", "--port", "0"])
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stderr = BufReader::new(child.stderr.take().unwrap());
        let mut line = String::new();
        stderr.read_line(&mut line).unwrap();
        let addr = line
            .split("http://")
            .nth(1)
            .and_then(|rest| rest.split('/').next())
            .unwrap_or_else(|| panic!("no listen address in {line:?}"))
            .to_string();
        Self { child, addr }
    }

    fn post(&self, method: &str, params: Value, name: Option<&str>) -> Value {
        let body = modern_request(1, method, params).to_string();
        let mut request = format!(
            "POST /mcp HTTP/1.1\r\nHost: {}\r\nContent-Type: application/json\r\n\
             Accept: application/json, text/event-stream\r\nMCP-Protocol-Version: 2026-07-28\r\n\
             Mcp-Method: {method}\r\nContent-Length: {}\r\nConnection: close\r\n",
            self.addr,
            body.len()
        );
        if let Some(n) = name {
            request.push_str(&format!("Mcp-Name: {n}\r\n"));
        }
        request.push_str("\r\n");
        request.push_str(&body);
        let mut stream = TcpStream::connect(&self.addr).unwrap();
        stream
            .set_read_timeout(Some(Duration::from_secs(60)))
            .unwrap();
        stream.write_all(request.as_bytes()).unwrap();
        let mut reply = String::new();
        stream.read_to_string(&mut reply).unwrap();
        let (head, payload) = reply.split_once("\r\n\r\n").unwrap();
        assert!(
            head.starts_with("HTTP/1.1 200") || head.starts_with("HTTP/1.1 400"),
            "{head}"
        );
        serde_json::from_str(payload).unwrap_or_else(|e| panic!("{e}: {payload}"))
    }
}

impl Drop for Http {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn http_answers(calls: &[(&str, Value)]) -> (Value, Vec<Answer>) {
    let server = Http::spawn();
    let list = server.post("tools/list", json!({}), None);
    let answers = calls
        .iter()
        .map(|(name, arguments)| {
            let response = server.post(
                "tools/call",
                json!({ "name": name, "arguments": arguments }),
                Some(name),
            );
            modern_answer(&response)
        })
        .collect();
    (list["result"].clone(), answers)
}

fn tool_names(list: &Value) -> Vec<String> {
    list["tools"]
        .as_array()
        .unwrap()
        .iter()
        .map(|t| t["name"].as_str().unwrap().to_string())
        .collect()
}

fn output_schema<'a>(list: &'a Value, name: &str) -> &'a Value {
    &list["tools"]
        .as_array()
        .unwrap()
        .iter()
        .find(|t| t["name"] == name)
        .unwrap_or_else(|| panic!("{name} not listed"))["outputSchema"]
}

#[test]
fn every_transport_lists_the_tools_and_gives_the_same_schema_valid_answers() {
    let calls = cases();
    let (legacy_names, legacy) = legacy_answers(&calls);
    let (modern_list, modern) = modern_stdio_answers(&calls);
    let (http_list, http) = http_answers(&calls);

    assert_eq!(
        modern_list, http_list,
        "tools/list differs between stdio and HTTP"
    );
    assert_eq!(tool_names(&modern_list), legacy_names);
    assert_eq!(legacy_names.len(), chematic_mcp::TOOL_COUNT);

    for (i, (name, arguments)) in calls.iter().enumerate() {
        let context = format!("{name} {arguments}");
        assert_eq!(legacy[i], modern[i], "legacy vs stateless stdio: {context}");
        assert_eq!(modern[i], http[i], "stateless stdio vs HTTP: {context}");
        if let Answer::Ok(structured) = &modern[i] {
            let validator = jsonschema::validator_for(output_schema(&modern_list, name)).unwrap();
            let errors: Vec<String> = validator
                .iter_errors(structured)
                .map(|e| e.to_string())
                .collect();
            assert!(errors.is_empty(), "{context}: {errors:?}");
        }
    }

    // The chemistry of the fixed calls.
    let Answer::Ok(benzene_phenol) = &modern[0] else {
        panic!("benzene/phenol refused")
    };
    assert_eq!(benzene_phenol["search_status"], "exhaustive");
    assert_eq!(benzene_phenol["atom_count"], 6);
    let Answer::Ok(unrelated) = &modern[1] else {
        panic!("C/N refused")
    };
    assert_eq!(unrelated["mcs"], Value::Null);
    assert_eq!(unrelated["search_status"], "exhaustive");
    let Answer::Ok(plain) = &modern[3] else {
        panic!("find_mcs refused")
    };
    for key in ["mcs", "atom_count", "bond_count"] {
        assert_eq!(plain[key], benzene_phenol[key], "{key}");
    }
    assert_eq!(modern[4], Answer::Refused);

    // explain_smarts decides "matches" exactly as smarts_match does, and
    // every alternative SMARTS it returns matches under smarts_match.
    for (k, &(smiles, smarts)) in EXPLAIN_PAIRS.iter().enumerate() {
        let explained = &modern[EXPLAIN_START + 2 * k];
        let matched = &modern[EXPLAIN_START + 2 * k + 1];
        match (explained, matched) {
            (Answer::Ok(e), Answer::Ok(m)) => {
                assert_eq!(e["matches"], m["matches"], "{smiles} {smarts}");
                for cause in e["causes"].as_array().unwrap() {
                    if let Some(alt) = cause["alternative_smarts"].as_str() {
                        let mut server = StdioServer::spawn();
                        let again = modern_answer(&server.request(&modern_request(
                            1,
                            "tools/call",
                            json!({ "name": "smarts_match", "arguments": { "smiles": smiles, "smarts": alt } }),
                        )));
                        let Answer::Ok(again) = again else {
                            panic!("{alt} refused")
                        };
                        assert_eq!(again["matches"], true, "{smiles} {alt}");
                    }
                }
            }
            (Answer::Refused, Answer::Refused) => {}
            other => panic!("{smiles} {smarts}: {other:?}"),
        }
    }
    let Answer::Ok(kekule) = &modern[EXPLAIN_START + 4] else {
        panic!("Kekulé benzene refused")
    };
    assert_eq!(kekule["status"], "explained");

    let compare = EXPLAIN_START + 2 * EXPLAIN_PAIRS.len();
    let ids = |v: &Value| v["ids"].clone();
    let Answer::Ok(forward) = &modern[compare] else {
        panic!("forward compare refused")
    };
    assert_eq!(ids(&forward["lost"]), json!(["phenol", "acetic_acid"]));
    assert_eq!(forward["gained"]["count"], 0);
    let Answer::Ok(reverse) = &modern[compare + 1] else {
        panic!("reverse compare refused")
    };
    assert_eq!(ids(&reverse["gained"]), json!(["phenol", "acetic_acid"]));
    assert_eq!(reverse["lost"]["count"], 0);
    let Answer::Ok(rows) = &modern[compare + 2] else {
        panic!("row-level compare refused")
    };
    assert_eq!(
        rows["undetermined"]["molecules"][0]["reason"],
        "invalid_molecule"
    );
    assert_eq!(ids(&rows["gained"]), json!(["n"]));
    assert_eq!(modern[compare + 3], Answer::Refused);
}
