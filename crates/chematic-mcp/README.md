# chematic-mcp

Local, tools-only MCP server for chematic. It exposes 29 cheminformatics tools
over stdio by default, with an opt-in self-hosted Streamable HTTP transport.

There is no hosted endpoint, authentication, OAuth, or service SLA. Twenty-seven
tools run locally; `name_to_smiles` and `resolve_compound` are the only tools
that call an external service (PubChem).

The local `search_elements` tool combines periodic-table filters and numeric
property ranges; see the [element search reference](../../docs/reference/element-search.md).

- Registry name: mcp-name: io.github.kent-tokyo/chematic

## Install and configure

### Without Rust: MCP Bundle

Releases after 1.4.0 include `chematic-mcp-X.Y.Z.mcpb` on the
[GitHub Releases page](https://github.com/kent-tokyo/chematic/releases/latest).
Download it and open it with Claude Desktop (double-click it, or use Settings >
Extensions > Advanced settings > Install Extension), or with another client that
supports [MCP Bundles](https://github.com/modelcontextprotocol/mcpb). There is
nothing else to install or configure.

The one file holds the server for macOS 11 or later (Apple silicon and Intel),
Windows x86-64 and Linux x86-64. On other systems, use Cargo. The servers are not
signed with an Apple or Microsoft certificate. You can check that the file was
built by this repository's release workflow:

```bash
gh attestation verify chematic-mcp-X.Y.Z.mcpb --repo kent-tokyo/chematic
```

To update, install the file of the newer release.

### With Cargo

```bash
cargo install chematic-mcp --version 1.4.0 --locked
```

Ensure Cargo's binary directory is on `PATH` (`$CARGO_HOME/bin`, normally
`~/.cargo/bin`), then configure your MCP client:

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

No repository checkout is required. Running without arguments uses stdio and
auto-detects the protocol dialect from the first request.

Contributors can run the workspace binary directly:

```bash
cargo run -p chematic-mcp --release
```

```toml
[dependencies]
chematic-mcp = { version = "1.4.0", path = "../chematic-mcp" }
```

## Transports and protocol

| Capability | Status |
|---|---|
| Legacy stdio (`2024-11-05`-style initialize) | Supported; byte-compatible |
| 2026-07-28 stateless stdio | Supported |
| 2026-07-28 stateless Streamable HTTP | Supported; opt-in and self-hosted |
| HTTP sessions, GET stream, or SSE | Unsupported |
| Authentication or OAuth | Unsupported |
| Resources, prompts, sampling, roots, logging | Unsupported and not advertised |

The modern dialect returns `structuredContent` validated against each tool's
schema. Chemistry-domain failures are successful RPC results with
`isError: true`; malformed arguments remain JSON-RPC `-32602` errors.

The [full protocol reference](https://kent-tokyo.github.io/chematic/reference/mcp-protocol-reference/)
documents request shapes, headers, status codes, limits, legacy behavior, and
conformance results.

## Streamable HTTP

```bash
chematic-mcp --transport streamable-http
chematic-mcp --transport streamable-http --port 8080
```

The listener binds to `127.0.0.1:3000` by default and serves `POST /mcp` only.
Binding outside loopback requires `--allow-non-loopback`; put such a listener
behind your own TLS, authentication, and network controls. The server has no
authentication, and tool calls have no time limit.

Molecule arguments are limited to 10,000 atoms; `canonical_smiles`,
`moljson_to_smiles`, `representation_router` and `molecule_context_pack` to
1,000, and `explain_smarts` to 500.

Important defaults:

- request body: 1 MiB maximum;
- request headers: 32 KiB total and 100 fields;
- connection timeout: 30 seconds;
- concurrency: 16 connections;
- loopback `Host`/`Origin` checks; no CORS response headers.

Example call:

```bash
curl -s http://127.0.0.1:3000/mcp \
  -H 'Content-Type: application/json' \
  -H 'Accept: application/json' \
  -H 'MCP-Protocol-Version: 2026-07-28' \
  -H 'Mcp-Method: tools/call' \
  -H 'Mcp-Name: parse_smiles' \
  -d '{"jsonrpc":"2.0","id":1,"method":"tools/call","params":{"_meta":{"io.modelcontextprotocol/protocolVersion":"2026-07-28","io.modelcontextprotocol/clientCapabilities":{}},"name":"parse_smiles","arguments":{"smiles":"c1ccccc1"}}}'
```

## Tools

| Area | Tools |
|---|---|
| Name resolution | `name_to_smiles`, `resolve_compound`, `parse_iupac_name` (offline) |
| Parsing | `parse_smiles`, `canonical_smiles` |
| Elements | `element_info`, `search_elements` |
| Properties | `calc_properties`, `lipinski_check`, `sa_score` |
| Filters | `pains_check`, `brenk_check` |
| ADMET | `admet_profile`, `boiled_egg` |
| Search | `ecfp4`, `tanimoto`, `smarts_match`, `explain_smarts`, `compare_smarts`, `find_mcs`, `find_mcs_checked` |
| 3D | `generate_3d`, `generate_3d_batch` |
| Trajectories | `convert_trajectory` |
| Reactions | `retrosynthesis` |
| Formats and LLM context | `smiles_to_moljson`, `moljson_to_smiles`, `representation_router`, `molecule_context_pack` |

The registry in `src/tools.rs` is the source of truth.

`representation_router` (`identification` / `exact_match`) and
`molecule_context_pack` return standard InChI (`InChI=1S/...`). This uses the
default `native-inchi` feature, so building the server needs a C compiler. A
build with `--no-default-features` reports InChI as unavailable instead of
returning a non-standard identifier.

`convert_trajectory` takes base64-encoded XTC, TRR or DCD bytes in
`data_base64` and a required `output_format` (`xtc`, `trr`, or `dcd`). It
normally detects the input format, or accepts `input_format` explicitly. It
returns base64 bytes, frame and atom counts, the output precision description,
per-frame step/time fields that the output would omit, and TRR-specific fields
lost when projecting the input to common frames. Conversion refuses these
losses by default; `allow_metadata_loss: true` acknowledges them. Each TRR frame
reports `lambda` even when zero; `virial` and `pressure` are reported when
present. The report describes field presence rather than values. TRR output
uses the writer's default lambda of zero and omits virial and pressure.
The DCD reader defaults to cosine cell angles; pass `dcd_cell_angles: degrees`
for files using degrees. Velocities or forces that an output cannot store are
rejected. Numeric rounding or quantization can occur even with no listed
metadata loss; DCD also stores cell lengths and angles rather than an arbitrary
oriented matrix. `trr_double: true` requests double-precision TRR output.
Inputs and outputs are limited to 200,000 decoded bytes, 2,048 atoms and 128
frames. This tool processes supplied bytes locally and does not open file paths
or contact a network service.

`generate_3d_batch` accepts an array of 1–16 SMILES and optional `conformers`
(1–10, default 1), `threads` (1–4), `seed`, `prune_rms`, `add_hydrogens`, and
`optimize` (`none`, `mmff94`, `uff`, or `mmff94_uff_fallback`). It returns
ordered per-input outcomes, atom symbols, coordinates in Å and per-attempt
force-field, energy and pruning diagnostics. Parse or size failures affect only
their input; `no_conformers` means no attempt produced a retained structure.
The tool checks at most 128 atoms before and 256 atoms after adding hydrogens.
Results above 300,000 serialized bytes return an output-limit error; request a
smaller batch. The batch runs locally and does not call a remote service. A
fixed seed is reproducible on the same environment across worker counts.

## Network and privacy

`name_to_smiles` and `resolve_compound` send the supplied name or identifier
to the public PubChem REST API over HTTPS (30-second timeout, at most four
requests per second per server process, User-Agent `chematic-resolver/<version>`
only). The other 27 tools do not perform network I/O. Do not use either tool
for a proprietary name or structure unless that external disclosure is
acceptable.

Both tools accept names in any language (English, Japanese, Chinese, Korean)
and go through the `chematic-resolver` crate. When a name matches several
PubChem compounds, neither picks the first hit: `name_to_smiles` fails with
`PUBCHEM_AMBIGUOUS` and lists the candidates in the error details, and
`resolve_compound` returns every candidate with status `ambiguous` (different
structures) or `ambiguous_stereo` (same skeleton, different stereo, isotopes
or charge). `resolve_compound` also takes CAS numbers, SMILES, InChI,
InChIKey and CIDs, and can return synonyms per language (`synonym_langs`).
PubChem synonyms carry no language tag, so the language comes from the
script: Hangul is Korean, kana is Japanese, and Han-only names are listed
under both `ja` and `zh`.

## Design and verification

- `#![forbid(unsafe_code)]` is enforced.
- Both transports use the same codec, `McpServer`, schemas, and tool registry.
- Requests are depth/size bounded; panics are converted to internal errors.
- Every tool publishes JSON Schema 2020-12 input and output schemas.
- The official MCP conformance suite was run for the supported tools-only
  2026-07-28 surface; unsupported capabilities are not advertised.

Evidence: [MCP HTTP record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-09-issues-769-779.md)
and [machine-readable result](https://github.com/kent-tokyo/chematic/blob/main/validation/results/mcp_2026_07_28_http_conformance.json).

## Development

```bash
cargo test -p chematic-mcp --all-targets --locked
cargo clippy -p chematic-mcp --all-targets --locked -- -D warnings
```
