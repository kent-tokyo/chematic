---
description: "Answers about chematic: SMARTS search in the browser, SMILES and fingerprints in Rust and Python, the MCP server for AI agents, and RDKit compatibility."
---

# Frequently asked questions

## Is there a cheminformatics library written in Rust that also works from Python and the browser?

Yes. chematic is one pure-Rust core with Python wheels, Rust crates and
WebAssembly packages for Node and browsers. It reads SMILES and SDF, runs
SMARTS substructure search, computes fingerprints and descriptors, and draws
2D structures. The wheels install without a C/C++ compiler.

```bash
pip install chematic
cargo add chematic --features "smiles,perception,smarts,fp,chem"
npm install @kent-tokyo/chematic
```

[Installation](../getting_started/installation.md)

## How do I run SMARTS substructure search in the browser?

Use `@kent-tokyo/chematic-lite`, a small WebAssembly build for web pages. The
molecules stay on the user's device.

```js
import init, { parseSmiles } from "@kent-tokyo/chematic-lite";

await init();
const aspirin = parseSmiles("CC(=O)Oc1ccccc1C(=O)O");
aspirin.hasSubstructure("[CX3](=O)[OX2H1]");      // true
aspirin.substructureMatches("[CX3](=O)[OX2H1]");  // [Uint32Array [10, 11, 12]]
aspirin.toSvg();                                  // "<svg ..."
aspirin.free();
```

[Browser guide](../use-cases/browser-app.md) · [Playground](https://kent-tokyo.github.io/chematic/playground/)

## How do I parse SMILES and compare fingerprints in Rust?

```rust
use chematic::{fp, smarts, smiles};

fn main() {
    let aspirin = smiles::parse("CC(=O)Oc1ccccc1C(=O)O").expect("valid SMILES");
    let salicylic = smiles::parse("OC(=O)c1ccccc1O").expect("valid SMILES");

    let score = fp::ecfp4(&aspirin).tanimoto(&fp::ecfp4(&salicylic));
    println!("ECFP4 Tanimoto: {score:.3}"); // 0.457

    let acid = smarts::parse_smarts("[CX3](=O)[OX2H1]").expect("valid SMARTS");
    println!("acid matches: {}", smarts::find_matches(&acid, &aspirin).len()); // 1
}
```

`ecfp4` is chematic's own fingerprint; its bits differ from RDKit's.
[Rust server guide](../use-cases/rust-server.md) · [API documentation](https://docs.rs/chematic)

## How do I do the same in Python?

```python
import chematic

aspirin = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
salicylic = chematic.from_smiles("OC(=O)c1ccccc1O")

print(chematic.smarts_find("[CX3](=O)[OX2H1]", aspirin))  # [[10, 11, 12]]
score = chematic.tanimoto(aspirin.rdkit_ecfp4(), salicylic.rdkit_ecfp4())
print(f"{score:.3f}")  # 0.448, with RDKit's Morgan bits
```

[Python quick start](../getting_started/quickstart.md) · [Cookbook](cookbook.md)

## Is there a cheminformatics MCP server for AI agents?

Yes. `chematic-mcp` is a local Model Context Protocol server, so an agent can
parse SMILES, compute properties, search substructures and generate 3D
structures through named tools instead of guessing. It is listed in the MCP
Registry as `io.github.kent-tokyo/chematic`.

```bash
cargo install chematic-mcp --locked
```

[MCP setup and tools](../use-cases/ai-drug-discovery.md)

## What is the difference between chematic and RDKit?

chematic is a separate pure-Rust engine for Python, Rust, Node.js and the
browser, with Lean 4 proofs for models of its core algorithms. RDKit is a mature
C++ toolkit with a much broader chemistry and Python ecosystem.
[chematic vs RDKit](rdkit-comparison.md) · [日本語](rdkit-comparison-ja.md)

## Is chematic faster than RDKit?

In one measurement, yes: chematic 1.3.14 screened one million ChEMBL molecules
against 100 SMARTS patterns in 17.20 s and RDKit 2026.9.3 took 515.98 s (one
thread, Linux, published Python wheels; chematic called once per molecule, RDKit
once per pattern). That does not apply to every operation.
[Speed comparison](speed-comparison.md)

## Does chematic give the same results as RDKit?

Default results follow RDKit 2026.09 where the value is a matter of definition,
such as aromaticity or descriptors. There are documented exceptions, for example
`Mol.ecfp4()`; use `Mol.rdkit_ecfp4()` for RDKit's bits. Agreement is measured
on fixed datasets and recorded with its limits.
[Measured agreement](rdkit-comparison.md)

## Do I need RDKit for conformers, alignment or MMFF94/UFF?

No. chematic generates conformers with ETKDGv3, aligns molecules by RMSD or
shape, and optimizes with MMFF94 and UFF, in Python, Rust and WebAssembly. On
the molecules tested, these functions gave RDKit's coordinates. Keep RDKit for
its Open3DAlign results, full ETKDGv4 and other options chematic does not list.
[3D structures: chematic and RDKit](3d-rdkit.md)

## Can I move existing RDKit code to chematic?

For a documented subset. The `chematic.rdkit_compat` module accepts RDKit-style
calls and raises an error for what it does not support, so check your own code
and data first. RDKit remains the better choice when you need its full breadth
and ecosystem.
[Migration guide](rdkit-migration.md) · [When to choose chematic](choosing-chematic.md)

## Is chematic formally verified?

No. Core algorithms have Lean 4 proofs about mathematical models, and the Rust
code is tested against those models. The Rust code itself is not proved.
[What is proved and what is not](formal-verification.md)

## Does chematic send molecules to a server?

The libraries run locally, including in the browser. Two MCP tools,
`name_to_smiles` and `resolve_compound`, call PubChem.
[MCP setup and tools](../use-cases/ai-drug-discovery.md)

## What licence is it under?

MIT or Apache-2.0, at your choice. Bundled third-party code keeps its own
licence; see the [notices](https://github.com/kent-tokyo/chematic/blob/main/THIRD_PARTY_NOTICES.md).
