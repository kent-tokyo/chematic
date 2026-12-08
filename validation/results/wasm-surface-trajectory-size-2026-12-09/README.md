# Surface and trajectory WASM size, 2026-12-09

This local macOS arm64 measurement compares the same release pipeline and tool
versions on two source revisions. It measures the output of `wasm-bindgen`
(web target) followed by one `wasm-opt -O3` pass. It is not an npm package,
network-transfer, browser-startup, or runtime-memory measurement; the actual
publication workflow also invokes `wasm-pack` and may optimize differently.
The gzip column is a local `gzip -n -9` result, not a server response.

| Source | Optimized WASM bytes | gzip bytes | SHA-256 of optimized WASM |
| --- | ---: | ---: | --- |
| Baseline `e98b6f1ee9a0d70080a150b30bc2f86de2ff2366` | 11,873,595 | 4,411,097 | `755a1ed443662ceb8b716ffbc5dc4a025bfb461bdf2c2c768b3f4127e9ccca13` |
| Combined `5d104754cf92e1f640e1d9ef58c1d17be6b00b6b` | 11,920,235 | 4,433,199 | `44325e3c88f6bc70c2ec54a0964e9a4662291e07a457dff40b9098117958aa93` |
| Difference | +46,640 (0.393%) | +22,102 (0.501%) | — |

The combined commit is preserved at `codex/wasm-size-fixture`; it combines the
pending surface metrics and trajectory WASM branches, with the Playground
source also present. The latter is not compiled into this Rust WASM. It is a
measurement fixture, not a release commit. Other open trajectory and surface
PRs, later code, different compilers, and different release settings can change
these results. The current bindings include these crates directly, rather than
opting them out of the default Python/WASM builds. This measurement alone does
not establish whether that dependency policy is appropriate.

Toolchain: Rust 1.100.0 (`0ef1bc386`), Cargo 1.100.0 (`3acc79c0c`),
wasm-bindgen 0.2.130, wasm-opt version 130. Both builds used the same target,
lockfile policy, machine, and environment. For each revision, from a clean
checkout with matching tools:

```sh
CARGO_INCREMENTAL=0 cargo build -p chematic-wasm --release \
  --target wasm32-unknown-unknown --locked --offline
wasm-bindgen --target web --out-dir /tmp/chematic-size \
  target/wasm32-unknown-unknown/release/chematic_wasm.wasm
wasm-opt -O3 /tmp/chematic-size/chematic_wasm_bg.wasm \
  -o /tmp/chematic-size/optimized.wasm
wc -c /tmp/chematic-size/optimized.wasm
gzip -n -9 -c /tmp/chematic-size/optimized.wasm | wc -c
shasum -a 256 /tmp/chematic-size/optimized.wasm
```
