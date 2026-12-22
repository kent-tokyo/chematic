# Migrate stored InChI strings and keys (1.3.5)

chematic has two InChI generators:

| Generator | Output | Where |
|---|---|---|
| Standard IUPAC InChI 1.07.5 (vendored C library) | `InChI=1S/...`, key `...-...SA-N` | Rust `standard_inchi` / `standard_inchi_key` (`native-inchi`), Python `Mol.standard_inchi` / `standard_inchikey`, CLI `convert --output-format inchi|inchikey`, WASM `standard_inchi_from_smiles` / `standard_inchikey_from_smiles` / `MolHandle.to_standard_inchi` (new in 1.3.5) |
| Pure-Rust approximation | `InChI=1/...`, key `...-...NA-N` | Rust `chematic_inchi::approximate_inchi` / `approximate_inchi_key`, Python `Mol.approximate_inchi` / `Mol.approximate_inchikey`, WASM `approximate_inchi_from_smiles` / `approximate_inchikey_from_smiles` / `MolHandle.approximate_inchi` |

Up to 1.3.4 the pure-Rust approximation printed `InChI=1S/` and a key shaped
like a standard one. Its values never matched IUPAC InChI (caffeine gave
`JOIXJCDIBOFYFZ-...` instead of `RYYVLZVUVIJVGH-UHFFFAOYSA-N`). From 1.3.5 it
is marked as non-standard. The standard generator is unchanged.

The pure-Rust values also depend on how the molecule is written: aromatic and
Kekulé SMILES of caffeine give different keys. Do not use them for database
lookup or for deduplication.

## New names (1.3.11)

The non-standard outputs are now named `approximate_*`. The old names return the
same values and are deprecated, so stored values do not change.

| Surface | Deprecated | Same value | For database lookup |
|---|---|---|---|
| Rust | `inchi`, `inchi_key` | `approximate_inchi`, `approximate_inchi_key` | `standard_inchi`, `standard_inchi_key` |
| Python | `Mol.inchi`, `Mol.inchikey`, `bulk.inchi`, `bulk.inchikey` | `approximate_inchi`, `approximate_inchikey` | `standard_inchi`, `standard_inchikey` |
| WASM | `inchi_from_smiles`, `inchikey_from_smiles`, `to_inchi`, `to_inchikey` | `approximate_inchi_from_smiles`, `approximate_inchikey_from_smiles`, `approximate_inchi`, `approximate_inchikey` | `standard_inchi_from_smiles`, `standard_inchikey_from_smiles`, `to_standard_inchi`, `to_standard_inchikey` |

Python emits `DeprecationWarning`. MCP tools return standard InChI from 1.3.11.

## Am I affected?

Only if you **stored** output of the pure-Rust APIs in the second row (for
example `Mol.inchi` in Python, `inchi_from_smiles` in WASM, or MCP results up
to 1.3.10)
and later compare new output with it. Values from `standard_inchi`, the CLI or
RDKit are not affected.

## Option 1: switch to standard InChI (recommended)

Regenerate identifiers from the stored structures with the standard generator.
Compare the same molecular representation and normalization policy: salts,
charges, isotopes, stereochemistry and SMILES sanitization can change a key.
Use the RDKit SMILES model below when matching RDKit-generated SMILES keys.

Enable `chematic-inchi` with the `native-inchi` feature and add
`chematic-smiles` to parse this example. With the `chematic` facade crate,
enable its `native-inchi` feature (new in 1.3.11; not part of `full`) and use
`chematic::inchi` and `chematic::smiles`. Both routes need a C compiler, and
`wasm32` targets need clang.

```rust
use chematic_inchi::{standard_inchi, standard_inchi_key};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let molecule = chematic_smiles::parse("CCO")?;
    let inchi = standard_inchi(&molecule)?;
    let key = standard_inchi_key(&inchi)?;
    assert_eq!(key, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N");
    Ok(())
}
```

```python
import chematic
mol = chematic.from_smiles(smiles)
inchi, key = mol.standard_inchi, mol.standard_inchikey  # wheels on PyPI include native-inchi
```

```js
import init, { standard_inchi_from_smiles, standard_inchikey_from_smiles } from "@kent-tokyo/chematic";
await init();
const inchi = standard_inchi_from_smiles(smiles);   // throws if the library refuses the molecule
const key = standard_inchikey_from_smiles(smiles);
```

Python `Mol.standard_inchi_rdkit_smiles_model` (and `standard_inchikey_rdkit_smiles_model`)
first applies RDKit's SMILES sanitization, for inputs where RDKit's
`MolToInchi` differs from the graph-preserving `standard_inchi`.

## Option 2: keep the pure-Rust identifiers, rewrite stored values

The hashes never read the prefix, so stored values convert without the
structures:

* InChI: replace the leading `InChI=1S/` with `InChI=1/`; the rest is equal.
* Key: keep the first 23 characters (`XXXXXXXXXXXXXX-XXXXXXXX`), replace the
  next two with `NA`, keep the final `-N`.

```python
def migrate_pure_rust_inchi(old: str) -> str:
    return "InChI=1/" + old.removeprefix("InChI=1S/")

def migrate_pure_rust_key(old: str) -> str:
    return old[:23] + "NA" + old[25:]
```

Apply this only to columns you know came from the pure-Rust APIs: a stored
`InChI=1S/` value cannot be told apart from a real standard InChI by its text.
The rule is checked by the test
`pre_1_3_5_pure_rust_identifiers_map_to_current_ones` in
`crates/chematic-inchi/tests/pure_inchi_layer_edge_contract.rs`.

## Reading InChI

`parse_inchi`, Python `from_inchi` and the conversion hub read both
`InChI=1S/` and `InChI=1/` strings.

## Evidence

Standard InChI and InChIKey from the Python wheel, the CLI and the WASM
package built from the same commit are compared on 19,999 molecules by the
`distributed-artifact-parity.yml` workflow
(`scripts/validation/distributed_standard_inchi_parity.py`); the native and
wasm32 builds of the library are compared in
[validation/results/wasm-standard-inchi-2026-12-10](https://github.com/kent-tokyo/chematic/blob/main/validation/results/wasm-standard-inchi-2026-12-10/README.md).

### Declared allene and cumulene stereo

The graph-preserving standard InChI API passes explicitly declared allene
(C=C=C) axial stereo to the reference InChI library. Earlier versions could
discard the configuration and return the same identifier for distinct
stereoisomers. Declared axial stereo on longer cumulenes returns an error.

The separate opt-in RDKit SMILES model can discard allene stereo during its
projection. Use the graph-preserving API when axial configuration matters.
The RDKit hydrogen model rejects declared allene/cumulene axial stereo before
its hydrogen suppression step.
