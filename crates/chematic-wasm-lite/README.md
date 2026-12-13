# @kent-tokyo/chematic-lite

A small WebAssembly build of chematic for web pages that need to start fast:
parse SMILES, search with SMARTS (one pattern or a compiled set),
fingerprints and Tanimoto similarity, common descriptors and 2D SVG
depiction.

The full package, `@kent-tokyo/chematic`, also carries every file format,
3D conformers, force fields and standard InChI, so its first download is
several times larger. Use this package when a page only needs the functions
below. Shared calculations are checked against the full package on the
selected test molecules in `tests/lite_parity.test.mjs`.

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
| `mol.qed()`, `mol.lipinskiPasses()` | QED number and Lipinski boolean |
| `mol.exactMass()`, `mol.molarRefractivity()`, `mol.fsp3()`, `mol.formalChargeSum()` | number |
| `mol.heavyAtomCount()`, `mol.ringCount()`, `mol.aromaticRingCount()`, `mol.numHeteroatoms()` | number |
| `mol.veberPasses()`, `mol.eganPasses()`, `mol.ghosePasses()`, `mol.reosPasses()` | boolean |
| `mol.searchDescriptorsJson()` | JSON descriptor subset with full-package rounding; does not include PAINS |
| `mol.hasSubstructure(smarts)` | boolean (RDKit `HasSubstructMatch` semantics, isotopes checked: `[13C]` does not match `C`) |
| `mol.substructureMatches(smarts)` | up to 10,000 `Uint32Array` matches, atom indices in query order |
| `mol.hasSubstructureWithBudget(smarts, budget)`, `mol.substructureMatchesWithBudget(smarts, budget)` | same operations with an explicit per-search visit budget |
| `mol.ecfp4()`, `mol.maccs()` | packed bits (`Uint8Array`, 256 / 21 bytes) |
| `mol.toSvg()` | SVG string |
| `new SmartsSet(patterns)`, `set.matches(mol)` | indices of the patterns found |
| `set.matchesWithBudget(mol, budget)` | indices found with an explicit per-pattern visit budget |
| `tanimoto(a, b)` | number |
| `tanimotoSmiles(a, b)` | ECFP4 Tanimoto similarity between two SMILES |

Single-pattern searches use a default one-million-visit budget and throw when
it is exhausted. The `WithBudget` methods accept budgets from zero to one
million and throw if they cannot finish; they never report exhaustion as a
negative match. Earlier lite versions could return a false negative or a
partial list on exhaustion; callers should handle the error when upgrading.
Match enumeration also stops at 10,000 matches and does not
indicate whether further matches exist. `SmartsSet.matches()` retains its
existing unbounded search behavior. Use `matchesWithBudget()` when a bounded
search with explicit exhaustion reporting is required.

Licensed under MIT OR Apache-2.0, like the rest of chematic.
