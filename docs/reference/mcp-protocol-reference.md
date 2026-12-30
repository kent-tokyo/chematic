# MCP protocol and transport reference

`chematic-mcp` exposes chematic tools to MCP clients. It is a tools-only,
stateless server: stdio is the default transport, and self-hosted Streamable
HTTP is opt-in. Start with the
[`chematic-mcp` README](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mcp/README.md)
for a minimal setup.

## Supported surface

| Capability | Status |
|---|---|
| Legacy `2024-11-05`-style stdio | Supported |
| 2026-07-28 stateless stdio | Supported |
| 2026-07-28 stateless HTTP | Supported with `--transport streamable-http` |
| HTTP sessions, GET stream, or SSE | Not supported |
| Authentication, OAuth, or hosted endpoint | Not provided |
| Resources, prompts, sampling, roots, and tasks | Not advertised or implemented |

The server exposes 29 tools. Twenty-seven run locally. `name_to_smiles` and
`resolve_compound` are the only tools that send input to PubChem. The registry in
[`crates/chematic-mcp/src/tools.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mcp/src/tools.rs)
is the authoritative inventory and schema source.

## Install and run over stdio

Releases after 1.4.0 include an
[MCP Bundle](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mcp/README.md#without-rust-mcp-bundle)
(`.mcpb`), which clients such as Claude Desktop install without Rust. With Cargo:

```bash
cargo install chematic-mcp --locked
```

Configure an MCP client to launch the installed binary:

```json
{
  "mcpServers": {
    "chematic": {
      "command": "chematic-mcp",
      "args": []
    }
  }
}
```

Contributors can run `cargo run -p chematic-mcp --release`. Requests and
responses are newline-delimited JSON-RPC 2.0. The first request pins the stdio
connection to one protocol dialect; switching dialects later returns a typed
protocol error.

## Protocol dialects

### Legacy stdio

```json
{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2024-11-05","capabilities":{}}}
{"jsonrpc":"2.0","method":"notifications/initialized","params":{}}
{"jsonrpc":"2.0","id":2,"method":"tools/list","params":{}}
{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"parse_smiles","arguments":{"smiles":"c1ccccc1"}}}
```

### Modern stateless dialect

Modern requests use `server/discover`, `tools/list`, and `tools/call`. Every
request includes:

- `io.modelcontextprotocol/protocolVersion` — required;
- `io.modelcontextprotocol/clientCapabilities` — required;
- `io.modelcontextprotocol/clientInfo` — optional.

```json
{
  "jsonrpc": "2.0",
  "id": 1,
  "method": "tools/call",
  "params": {
    "_meta": {
      "io.modelcontextprotocol/protocolVersion": "2026-07-28",
      "io.modelcontextprotocol/clientCapabilities": {}
    },
    "name": "parse_smiles",
    "arguments": {"smiles": "c1ccccc1"}
  }
}
```

Modern results add `resultType` and `structuredContent` while retaining MCP
`content`. Tool schemas use JSON Schema 2020-12 and do not resolve external
`$ref` values.

## Streamable HTTP

```bash
chematic-mcp --transport streamable-http
chematic-mcp --transport streamable-http --port 8080
chematic-mcp --transport streamable-http --port 0
```

The endpoint is `POST /mcp`, bound to `127.0.0.1:3000` by default. Each request
gets one `application/json` response; there are no sessions or server-sent
events.

| Option | Default | Meaning |
|---|---|---|
| `--transport stdio\|streamable-http` | `stdio` | Transport |
| `--bind <ip>` | `127.0.0.1` | Listen address |
| `--port <n>` | `3000` | Listen port; `0` selects a free port |
| `--allow-non-loopback` | off | Required for a non-loopback bind |
| `--allowed-origin <origin>` | none | Additional exact browser origin; repeatable |
| `--max-concurrency <n>` | `16` | Concurrent connection limit |

Requests require `Content-Type: application/json`, an `Accept` value that
admits JSON, and mirrored metadata headers:

- `MCP-Protocol-Version: 2026-07-28`;
- `Mcp-Method: <method>`;
- `Mcp-Name: <tool>` for `tools/call`.

```bash
curl -s http://127.0.0.1:3000/mcp \
  -H 'Content-Type: application/json' \
  -H 'Accept: application/json' \
  -H 'MCP-Protocol-Version: 2026-07-28' \
  -H 'Mcp-Method: tools/call' \
  -H 'Mcp-Name: parse_smiles' \
  -d '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"_meta":{"io.modelcontextprotocol/protocolVersion":"2026-07-28","io.modelcontextprotocol/clientCapabilities":{}},"name":"parse_smiles","arguments":{"smiles":"c1ccccc1"}}}'
```

## Search tools that report their limits and reasons

`find_mcs` uses RDKit `FindMCS` defaults (`CompareOrder` bonds, bonds maximized
first). It stops after 5 seconds or 20,000,000 search nodes and may then return
the best candidate found in time. Its output schema is fixed to `mcs`,
`atom_count` and `bond_count`, so it cannot say whether that happened.
`find_mcs_checked` takes the same `smiles_list`, applies the same input checks
and limits, returns the same three fields, and adds `search_status`:

| `search_status` | Meaning | `mcs: null` means |
|---|---|---|
| `exhaustive` | The result is proven maximal. | The molecules share no atom. |
| `timed_out` | The 5-second limit stopped the search. | No candidate was found in time. |
| `resource_limited` | The search-node limit stopped the search. | No candidate was found before the limit. |

When `search_status` is `exhaustive`, the three shared fields equal the
`find_mcs` answer for the same input.

`explain_smarts` takes `smiles` and `smarts` and says why the pattern does or
does not match. Whether it matches is decided exactly as `smarts_match`
decides it: the molecule as written, with no aromaticity re-perception (a
Kekulé `C1=CC=CC=C1` does not match `c1ccccc1`), and the same 10,000-match and
visit limits. Only on a miss does the explainer run. It uses
`chematic_smarts::explain_substructure`, which shares those semantics, not the
Rust `explain_smarts`, which re-perceives aromaticity first.

| Field | Content |
|---|---|
| `status` | `matched`, `explained`, `unexplained`, `unsupported` or `limit_exceeded` |
| `matches` | `smarts_match`'s `matches`; `null` only when `smarts_match` itself hit a limit |
| `summary` | Plain-text report |
| `match_atoms` | First embedding when the pattern matches |
| `causes` | Smallest sets of dropped conditions that make the pattern match: each condition with its query atom or bond, the target atoms and bonds where it fails, the relaxed SMARTS and an alternative SMARTS |
| `atom_diagnostics` | Query atoms that no target atom satisfies, with a per-term census |
| `search_limit` | `match_budget` (the `smarts_match` limit), `attempts` or `visit_budget`, or `null` |
| `cause_search` | `smallest_only` (larger relaxations were not tried after the smallest causes were found), `capped` (16 causes), `stopped_at_limit`, `complete` or `not_run` |

Every `relaxed_smarts` and `alternative_smarts` returned was passed back
through the `smarts_match` matcher and matches the molecule; one that did not
would be returned as `null`. The explainer's fixed cases are in the
[SMARTS explanation reference](smarts-explain.md).

`compare_smarts` takes `old_smarts`, `new_smarts` and `molecules`
(`[{id, smiles}]`, 1 to 100, unique ids) and says which molecules the rewrite
moves. Each query and each molecule is parsed once, and each molecule is
matched against both queries exactly as `smarts_match` matches it, so every
classified id agrees with two separate `smarts_match` calls.

| Field | Content |
|---|---|
| `gained` / `lost` | Only the new / only the old query matches: `count`, `ids` in input order, and `example`, the molecule with the fewest heavy atoms (ties: input order) or `null` |
| `both` / `neither` | `count` |
| `undetermined` | `count` and per molecule `id`, `reason` (`invalid_molecule`, `old_match_limit`, `new_match_limit`, `both_match_limit`) and `message` |
| `molecule_count` | Number of input molecules; the five counts add up to it |

An invalid query (`INVALID_SMARTS`, with `details.argument` naming
`old_smarts` or `new_smarts`) or a repeated id (`DUPLICATE_ID`) refuses the
whole request; an invalid molecule is recorded on its row and the rest are
still classified. To see why an example changed group, call `explain_smarts`
with that molecule and the query that misses it.

For ethanol, phenol, acetic acid and acetone, rewriting `[OX2H]` to
`[OX2H][CX4]` loses phenol and acetic acid (example: acetic acid, 4 heavy
atoms) and gains nothing; the reverse rewrite gains the same two.

## HTTP errors and limits

| Status | Meaning |
|---|---|
| `200` | JSON-RPC result, including typed chemistry errors with `isError: true` |
| `202` | Notification accepted |
| `400` | Invalid JSON-RPC, metadata, schema, or mirrored headers |
| `403` | Rejected `Host` or `Origin` |
| `404` | Unknown path or unsupported RPC method |
| `405` | Method other than POST |
| `406` / `415` | Unsupported `Accept` / `Content-Type` |
| `408` | Request timeout |
| `411` / `413` | Missing length / body over 1 MiB |
| `431` | Oversized headers |
| `503` | Concurrency limit reached |

Request bodies are limited to 1 MiB. Headers are limited to an 8 KiB request
line, 32 KiB total, and 100 fields. Connections have a 30-second read/write
timeout. The same depth and payload checks apply to stdio.

## Security and privacy

- The default listener is loopback-only. Non-loopback binds require
  `--allow-non-loopback`.
- Loopback mode checks `Host` and permits only loopback or explicitly allowed
  browser origins. No CORS headers are emitted.
- The server provides no TLS, authentication, OAuth, or authorization. Put a
  non-loopback deployment behind controls you operate.
- Twenty-seven tools keep their inputs in the local process. `name_to_smiles` and
  `resolve_compound` send the supplied name or identifier to the public PubChem
  HTTPS API (30-second timeout, at most four requests per second).

## Conformance and implementation

The official `@modelcontextprotocol/conformance` 0.2.0-alpha.12 suite was run
against the 2026-07-28 HTTP adapter. Applicable tools-only checks pass; skipped
or failing suite cases require fixture tools or capabilities the server does
not advertise. The machine-readable record is
`validation/results/mcp_2026_07_28_http_conformance.json`.

Both transports reuse the same JSON-RPC codec, server, tool registry, schemas,
and typed errors. Dispatch panics are converted to `-32603 Internal Error`.
The crate forbids unsafe code. Browser applications should use
`chematic-wasm`; `chematic-mcp` requires an OS process for stdio or TCP.
