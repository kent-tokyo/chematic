# Cheminformatics MCP server for AI agents

`chematic-mcp` is a local MCP server that lets an agent call named
cheminformatics operations on SMILES. It uses stdio by default and can expose
the same tools through an opt-in loopback HTTP listener. The agent supplies language and
workflow logic; chematic returns structured chemical results. It is not a
remote service, a general reaction planner, or a substitute for experimental
or clinical judgement.

## Start locally

Without Rust, open the `.mcpb` file of the
[latest release](https://github.com/kent-tokyo/chematic/releases/latest)
(releases after 1.4.0) with Claude Desktop. See
[MCP Bundle](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mcp/README.md#without-rust-mcp-bundle).

With Rust, install the published binary:

```bash
cargo install chematic-mcp --locked
```

Then point the MCP client at `chematic-mcp`:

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

By default the server uses newline-delimited JSON-RPC over stdio.
`chematic-mcp --transport streamable-http` serves the same tools at
`http://127.0.0.1:3000/mcp` instead. That adapter is self-hosted and
loopback-only by default, and it has no authentication layer. There is no
hosted endpoint and no SLA. See the
[`chematic-mcp` README](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mcp/README.md)
for setup and the [protocol reference](../reference/mcp-protocol-reference.md) for legacy
and modern envelopes, HTTP headers, limits, and conformance evidence.

## What an agent can call

The current server exposes 29 tools, in these groups:

| Need | Tools |
| --- | --- |
| Parse and identify a molecule | `parse_smiles`, `canonical_smiles`, `smiles_to_moljson`, `moljson_to_smiles` |
| Calculate screening properties | `calc_properties`, `lipinski_check`, `sa_score`, `pains_check`, `brenk_check`, `admet_profile`, `boiled_egg` |
| Compare structures | `ecfp4`, pairwise `tanimoto`, `smarts_match`, `explain_smarts`, `compare_smarts`, `find_mcs`, `find_mcs_checked` |
| Produce bounded follow-up representations | `representation_router`, `molecule_context_pack`, `generate_3d`, `generate_3d_batch`, `retrosynthesis` |
| Resolve a public chemical name (any language), CAS number or identifier | `name_to_smiles`, `resolve_compound` |
| Read an English systematic name offline | `parse_iupac_name` |
| Look up or search elements | `element_info`, `search_elements` |
| Convert a small MD trajectory | `convert_trajectory` |

There is no built-in indexed `similarity_search` or `standardize` MCP tool.
For a caller-owned collection, the agent or application must iterate pairwise
`tanimoto` calls or use a binding-level index, while retaining input IDs and
all rejected records. `retrosynthesis` is a bounded one-step BRICS
disconnection, not a synthetic route recommendation. `generate_3d` and the
ADMET-related tools have their documented bounded or experimental scope.

## Example: inspect one input

For a SMILES supplied by the user, an agent can call the property and alert
tools independently, then cite the returned fields instead of inventing a
chemical interpretation. A modern `tools/call` request looks like this:

```json
{
  "jsonrpc": "2.0",
  "id": 1,
  "method": "tools/call",
  "params": {
    "_meta": {
      "io.modelcontextprotocol/protocolVersion": "2026-07-28",
      "io.modelcontextprotocol/clientInfo": {"name": "my-agent", "version": "1.0"},
      "io.modelcontextprotocol/clientCapabilities": {}
    },
    "name": "calc_properties",
    "arguments": {"smiles": "CC(=O)Nc1ccc(O)cc1"}
  }
}
```

Successful modern calls include machine-readable `structuredContent`.
Invalid chemistry input instead returns a successful RPC with `isError: true`
and a structured error code such as `INVALID_SMILES`; invalid argument shape
is JSON-RPC `-32602`. Treat either outcome as data in an agent workflow rather
than silently retrying with altered structures.

## Local-data boundary

Twenty-seven tools operate locally. `name_to_smiles` and `resolve_compound` are
the exceptions: they send the supplied name or identifier to PubChem over HTTPS. Do not use those tools for
proprietary names. The stdio server currently has bounded request and tool
inputs, but it does not implement JSON-RPC cancellation; avoid presenting
long-running work as interruptible. Exact limits and failure behaviour are in
[Error and resource limits](../reference/error-and-limits.md).

For a Python-created comparison prompt, see
[`examples/ai_agent_demo.py`](https://github.com/kent-tokyo/chematic/blob/main/examples/ai_agent_demo.py). For
version-pinned chemistry compatibility and validation scope, start with
[Validation](../reference/validation.md) and the [RDKit migration guide](../reference/rdkit-migration.md).
