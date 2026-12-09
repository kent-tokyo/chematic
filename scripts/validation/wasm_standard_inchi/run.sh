#!/bin/sh
# Compare standard InChI/InChIKey from the native and wasm32 builds of
# chematic-inchi (feature native-inchi). Usage: run.sh SMILES_FILE OUT_DIR
set -eu
here=$(cd "$(dirname "$0")" && pwd)
smiles=$1 out=$2
mkdir -p "$out"
cargo build -q --release --manifest-path "$here/Cargo.toml" --target-dir "$out/target" --example host
cargo build -q --release --manifest-path "$here/Cargo.toml" --target-dir "$out/target" --target wasm32-unknown-unknown
"$out/target/release/examples/host" < "$smiles" > "$out/native.tsv"
node "$here/run.mjs" "$out/target/wasm32-unknown-unknown/release/wasm_standard_inchi_check.wasm" "$smiles" > "$out/wasm.tsv" 2>/dev/null
cmp "$out/native.tsv" "$out/wasm.tsv" && echo "identical: $(wc -l < "$out/native.tsv") lines"
