# @kent-tokyo/chematic-lite

A small WebAssembly build of chematic for web pages that need to start fast:
parse SMILES, search with SMARTS (one pattern or a compiled set),
fingerprints and Tanimoto similarity, common descriptors and 2D SVG
depiction.

The full package, `@kent-tokyo/chematic`, also carries every file format,
3D conformers, force fields and standard InChI, so its first download is
several times larger. Use this package when a page only needs the functions
below; every one of them returns the same result as the full package's
function for the same task (checked in CI by `tests/lite_parity.test.mjs`).

```js
import init, { parseSmiles, SmartsSet, tanimoto } from "@kent-tokyo/chematic-lite";

await init();
const aspirin = parseSmiles("CC(=O)Oc1ccccc1C(=O)O");
aspirin.hasSubstructure("[CX3](=O)[OX2H1]");   // true
aspirin.substructureMatches("c1ccccc1");        // [Uint32Array(6)]
aspirin.canonicalSmiles();                      // "CC(=O)Oc1ccccc1C(=O)O"
aspirin.toSvg();                                // "<svg ..."

const alerts = new SmartsSet(["[N+](=O)[O-]", "C(=O)Cl"]);
alerts.matches(aspirin);                        // Uint32Array [] (pattern indices)

const salicylicAcid = parseSmiles("Oc1ccccc1C(=O)O");
console.log(tanimoto(aspirin.ecfp4(), salicylicAcid.ecfp4()));
salicylicAcid.free();
alerts.free();
aspirin.free();
```

| API | Returns |
|---|---|
| `parseSmiles(smiles)` | `Mol`; throws on invalid SMILES |
| `mol.canonicalSmiles()`, `mol.formula()`, `mol.numAtoms()` | string / number |
| `mol.molecularWeight()`, `mol.logP()`, `mol.tpsa()`, `mol.hbd()`, `mol.hba()`, `mol.rotatableBonds()` | number |
| `mol.hasSubstructure(smarts)` | boolean (RDKit `HasSubstructMatch` semantics, isotopes checked: `[13C]` does not match `C`) |
| `mol.substructureMatches(smarts)` | array of `Uint32Array`, atom indices in query order |
| `mol.ecfp4()`, `mol.maccs()` | packed bits (`Uint8Array`, 256 / 21 bytes) |
| `mol.toSvg()` | SVG string |
| `new SmartsSet(patterns)`, `set.matches(mol)` | indices of the patterns found |
| `tanimoto(a, b)` | number |

Licensed under MIT OR Apache-2.0, like the rest of chematic.
