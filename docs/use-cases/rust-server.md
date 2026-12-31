# Cheminformatics in a Rust service: embed chematic

## Problem

You are building a Rust service and need descriptors, similarity, or
substructure operations without adding a Python process or a C++ runtime.

## Solution

The `chematic` umbrella crate exposes selected chemistry modules behind feature
flags. The same process can validate input, run a supported operation, and
return a typed error. This guide is a small Axum sketch, not a production API
contract.

## Output / What you get

```bash
$ curl -s -X POST http://localhost:3000/descriptors \
    -H "Content-Type: application/json" \
    -d '{"smiles": "CC(=O)Oc1ccccc1C(=O)O"}'

{"mw":180.16,"logp":1.31,"tpsa":63.6,"hbd":1,"hba":4,"lipinski_passes":true}
```

## Setup

```toml
# Cargo.toml
[dependencies]
chematic = { version = "1.4.1", features = ["chem", "fp", "mol"] }
axum      = "0.7"
serde     = { version = "1", features = ["derive"] }
tokio     = { version = "1", features = ["full"] }
```

## Descriptor endpoint

Save this block as `src/main.rs` and run `cargo run`. The JSON examples round floating-point values for readability.

```rust
use axum::{extract::Json, http::StatusCode, routing::post, Router};
use chematic::{chem, smiles};
use serde::{Deserialize, Serialize};

#[derive(Deserialize)]
struct SmilesInput { smiles: String }

#[derive(Serialize)]
struct DescriptorOutput {
    mw: f64, logp: f64, tpsa: f64, hbd: usize, hba: usize,
    lipinski_passes: bool,
}

async fn descriptors(
    Json(body): Json<SmilesInput>,
) -> Result<Json<DescriptorOutput>, (StatusCode, String)> {
    let mol = smiles::parse(&body.smiles)
        .map_err(|error| (StatusCode::BAD_REQUEST, error.to_string()))?;
    Ok(Json(describe(&mol)))
}

fn describe(mol: &chematic::core::Molecule) -> DescriptorOutput {
    let mw = chem::molecular_weight(mol);
    let (logp, _) = chem::logp_and_mr(mol);
    let tpsa = chem::tpsa(mol);
    let hbd = chem::hbd_count(mol);
    DescriptorOutput {
        mw, logp, tpsa, hbd, hba: chem::hba_count(mol),
        lipinski_passes: chem::lipinski_passes(mol),
    }
}

#[tokio::main]
async fn main() {
    let app = Router::new().route("/descriptors", post(descriptors));
    axum::serve(
        tokio::net::TcpListener::bind("127.0.0.1:3000").await.unwrap(),
        app,
    ).await.unwrap();
}
```

```bash
curl -X POST http://localhost:3000/descriptors \
  -H "Content-Type: application/json" \
  -d '{"smiles": "CC(=O)Oc1ccccc1C(=O)O"}'

# {"mw":180.16,"logp":1.31,"tpsa":63.6,"hbd":1,"hba":4,"lipinski_passes":true}
```

## Similarity search endpoint

Append this handler to the same file and chain `.route("/similarity", post(similarity))` after the descriptors route.

```rust
use chematic::fp;

#[derive(Deserialize)]
struct SimilarityInput { query: String, library: Vec<String>, threshold: f64 }

#[derive(Serialize)]
struct Hit { index: usize, smiles: String, score: f64 }

async fn similarity(
    Json(body): Json<SimilarityInput>,
) -> Result<Json<Vec<Hit>>, (StatusCode, String)> {
    let query_mol = smiles::parse(&body.query)
        .map_err(|error| (StatusCode::BAD_REQUEST, error.to_string()))?;
    let query_fp  = fp::ecfp4(&query_mol);

    let hits: Vec<Hit> = body.library
        .iter()
        .enumerate()
        .filter_map(|(i, smi)| {
            let mol = smiles::parse(smi).ok()?;
            let fp  = fp::ecfp4(&mol);
            let sim = query_fp.tanimoto(&fp);
            (sim >= body.threshold).then(|| Hit { index: i, smiles: smi.clone(), score: sim })
        })
        .collect();

    Ok(Json(hits))
}
```

This compact similarity sketch omits malformed library entries. A production
endpoint should retain their original indices and return a separate error list
instead of silently changing the denominator.

## SDF batch processing

```rust
use chematic::mol::SdfFileReader;
use std::io::BufReader;

fn process_sdf(path: &str) -> std::io::Result<()> {
    let file = std::fs::File::open(path)?;
    for (index, record) in SdfFileReader::new(BufReader::new(file)).enumerate() {
        match record {
            Ok(rec) => println!("{}\t{}", index, describe(&rec.mol).mw),
            Err(err) => eprintln!("{}\t{}", index, err),
        }
    }
    Ok(())
}
```

The loop reports a zero-based index for each reader result. For a structured
validation report, see [SDF validation](../reference/sdf-validate.md).

## Untrusted input, including `wasm32` apps

A page or endpoint that accepts SMILES from users needs a size policy. On
`wasm32-unknown-unknown`, and in any build with `panic = "abort"`,
`std::panic::catch_unwind` recovers nothing, so the policy has to be applied
before the work starts. Use the parser's own limits rather than a
hand-written length check:

```rust
use chematic::smiles::{SmilesError, SmilesParseLimits, parse_with_limits};

let limits = SmilesParseLimits {
    max_input_bytes: 16 * 1024,
    max_atoms: 2_000,
    max_bonds: 4_000,
};
match parse_with_limits(user_text.trim(), &limits) {
    Ok(mol) => { /* depict, fingerprint, ... */ }
    Err(SmilesError::ResourceLimit { resource, actual, limit }) => {
        // "atoms", "bonds" or "input bytes": tell the user which one.
    }
    Err(other) => { /* syntax or chemistry error; `other` is user-readable */ }
}
```

Without explicit limits, `parse` still refuses input over 16 MiB, more than
100,000 atoms, or branch nesting deeper than 1,000 levels, each as a
`SmilesError`. What is tested on top of that:

- `cargo fuzz` target `smiles` (parse + canonical round trip);
- `crates/chematic-depict/tests/large_molecule_contract.rs`: `depict_svg`,
  `depict_svg_opts` and `depict_svg_highlighted` (including highlight indices
  past the end) return a complete SVG for chains of 5,000 atoms, 200 linked
  rings, 300 fragments and a fullerene;
- the depiction stress corpus in `public_api_stress.rs`.

So a cap of a few hundred atoms is a choice about drawing legibility and
time, not something the parser or the SVG renderer needs.

## Functions you might otherwise write

Each of these has been re-implemented in downstream code that did not find it:

| You need | Use |
|---|---|
| A substructure query that matches a molecule as drawn | `chematic::smarts::query_from_molecule(&mol)` (RDKit-style: `rdkit_query_from_molecule`) |
| Topologically equivalent atoms (Morgan / 1-WL refinement classes) | `chematic::smiles::equivalent_atom_classes(&mol)`, `are_atoms_equivalent` |
| SMILES that starts at a chosen atom (RDKit `rootedAtAtom`) | `chematic::smiles::write_rooted_checked(&mol, root)` |
| The induced sub-molecule on a set of atoms, mapped back to the source | `chematic::core::annotated::AnnotatedMolecule::new(mol, 0).extract_atoms(&atoms)` (the `EditOutcome` lists what the cut changed) |
| Bonds between highlighted atoms | filter `mol.bonds()` by both ends, then `depict_svg_highlighted` |

## Why embed chematic here?

| Requirement | What chematic provides |
|---------|----------------|
| Deployment | Rust crates without a Python runtime or shared C++ chemistry library |
| Failure handling | `Result`-based parse and checked-operation errors |
| Resource policy | Documented limits for bounded operations and file readers |
| Browser companion | Related APIs are exposed from the same Rust core through WebAssembly |

Performance depends on the exact operation and build. Use the
[benchmark method](../reference/benchmark.md) and remeasure the endpoint, including
parsing, serialization, rejected rows, and peak memory.

## Related APIs

- `chematic_smiles::parse(&str)` / `parse_with_limits(&str, &SmilesParseLimits)` — `→ Result<Molecule, SmilesError>`
- `chematic_chem::{molecular_weight, logp_and_mr, tpsa, hbd_count, hba_count, lipinski_passes}` — descriptor functions
- `chematic_fp::ecfp4(&mol)` / `fp1.tanimoto(&fp2)` — fingerprints + similarity
- `chematic_mol::SdfFileReader` — streaming SDF parser
- `chematic = { version = "1.4.1", features = ["chem", "fp", "mol"] }` — features for all three examples
