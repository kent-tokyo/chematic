# chematic-wasm

WebAssembly bindings for [chematic](https://github.com/kent-tokyo/chematic), a cheminformatics engine with machine-checked proofs for its core algorithms.

The proofs are written in Lean 4 and are about mathematical models of the algorithms, not about the Rust code itself. The Rust code is tested against those models on generated and real molecules. [What is proved and what is not](https://kent-tokyo.github.io/chematic/reference/formal-verification/)

Default results follow RDKit 2026.09 ([measured agreement](https://kent-tokyo.github.io/chematic/reference/rdkit-comparison/)).

Published to npm as [`@kent-tokyo/chematic`](https://www.npmjs.com/package/@kent-tokyo/chematic).

Use the [binding guide](../../docs/reference/language-bindings.md) for
data and error conventions and the [format matrix](../../docs/reference/format-capabilities.md)
for supported readers and writers. See [Cleanup migration](../../docs/reference/cleanup-migration.md)
for refusal codes.

## Installation

```sh
npm install @kent-tokyo/chematic
```

## Features

- Parse SMILES and common molecule files, calculate descriptors and
  fingerprints, search substructures, and draw SVG.
- Process documented SDF, XYZ and Extended XYZ batches with indexed results and
  explicit partial status.
- Run bounded reaction, R-group and RDKit-compatible workflows.
- Use the opt-in [3D pipeline](#3d-embedding-embed_pipeline_v2_json) with
  per-stage diagnostics.

## Usage

The generated handle declarations include `Symbol.dispose` for explicit
resource release. TypeScript consumers should include `ESNext.Disposable` in
their `tsconfig.json` `lib` list (in addition to their normal browser or Node
libraries):

```json
{
  "compilerOptions": {
    "lib": ["ES2022", "DOM", "ESNext.Disposable"]
  }
}
```

```js
import init, {
  parse_smiles,
  add_hydrogens,
  tanimoto_ecfp4,
  tanimoto_atom_pair,
  tanimoto_torsion,
  brics_fragment_count,
  gasteiger_charges_json,
  slogp_vsa_json,
  smr_vsa_json,
  peoe_vsa_json,
  identify_functional_groups,
  brenk_report_json,
} from '@kent-tokyo/chematic';

await init();

const mol = parse_smiles('CC(=O)Oc1ccccc1C(=O)O'); // aspirin

// Descriptors
console.log(mol.atom_count());          // 13
console.log(mol.molecular_weight());    // ~180.16
console.log(mol.formula());             // "C9H8O4"
console.log(mol.tpsa());               // ~63.6
console.log(mol.logp_crippen());        // ~1.2
console.log(mol.fsp3());               // ~0.111
console.log(mol.qed());                // drug-likeness score [0, 1]
console.log(mol.exact_mass());         // ~180.042
console.log(mol.hbd_count());          // 1
console.log(mol.hba_count());          // 4
console.log(mol.rotatable_bond_count()); // 2 (RDKit Lipinski definition)
console.log(mol.aromatic_ring_count()); // 1
console.log(mol.lipinski_passes());     // true
console.log(mol.canonical_smiles());    // canonical SMILES string

// Brenk alerts, fully local in the browser/Node runtime
console.log(JSON.parse(brenk_report_json('Oc1ccccc1')));
// { passes: false, alerts: ['phenol'] }

// BRICS fragmentation
console.log(brics_fragment_count(mol)); // ≥ 2

// Fingerprint similarity
const caffeine = parse_smiles('Cn1cnc2c1c(=O)n(c(=O)n2C)C');
console.log(tanimoto_ecfp4(mol, caffeine));    // ECFP4 Tanimoto
console.log(tanimoto_atom_pair(mol, caffeine)); // AtomPair Tanimoto
console.log(tanimoto_torsion(mol, caffeine));   // Torsion Tanimoto
```

### RDKit-compatible interoperability

The `rdkit_*` methods are opt-in compatibility paths and do not replace the
native browser APIs. JSON atom indices and coordinate rows are zero-based in
`MolHandle` atom order:

```js
const smarts = mol.rdkit_smarts(true);
const centers = JSON.parse(mol.rdkit_chiral_centers_json(true));
const bitInfo = JSON.parse(mol.rdkit_morgan_bit_info_json(2, 2048, false));

const withH = add_hydrogens(parse_smiles('CCO'));
const coords = JSON.parse(withH.rdkit_embed_json(42, 0));
// Experimental torsions without basic structural knowledge (plain ETDG):
const etdg = JSON.parse(withH.rdkit_embed_with_torsion_options_json(42, 0, true, false));
// Gaussian ETversion 4, sequential ETDG without basic knowledge:
const gaussianEtdg = JSON.parse(withH.etdg_v4_sequential_json(42, 0, false, true));
// Experimental single-fragment all-in-one v4; false selects the compatible gradient:
const allInOneV4 = JSON.parse(withH.etkdg_v4_aio_embed_json(42, 0, false));
// Opt into fused distance interpolation; it can change the resulting conformer:
const fusedV4 = JSON.parse(withH.etkdg_v4_aio_embed_fused_json(42, 0, false));
// Independent seeds in order; null indicates that seed exhausted its attempts:
const v4Seeds = JSON.parse(withH.etkdg_v4_aio_embed_seeds_json('[42,43]', 0, false, false));
// Checked MMFF94 outcomes and best converged seed index, or null:
const v4Mmff = JSON.parse(withH.etkdg_v4_aio_embed_seeds_mmff_checked_json('[42,43]', 0, 200, 0, false, false));
// Continue unfinished MMFF minima without re-embedding; retain both reports:
const continued = JSON.parse(withH.etkdg_v4_aio_embed_seeds_mmff_continued_json('[42,43]', 0, 200, 200, 0, false, false));
// Filter outcomes before ranking; indices refer to the filtered arrays.
const eligible = v4Mmff.entries.filter(e => e.outcome === 'converged');
const diverse = JSON.parse(withH.select_energy_ranked_diverse_json(
  JSON.stringify(eligible.map(e => e.coordinates)),
  JSON.stringify(eligible.map(e => e.energy)), 2, 0.5, true));
// Sequential version 4 with basic knowledge and experimental torsions:
const gaussianBasic = JSON.parse(withH.etdg_v4_sequential_with_options_json(42, 0, true, true, false, true));
const bounds = JSON.parse(withH.rdkit_bounds_matrix_json(true, true, false));

// One conformer, a pool of four candidates, seed 42, default embedding attempts,
// at most 200 MMFF iterations, and a 0.01 kcal/mol/Å gradient limit.
const conformers = JSON.parse(
  withH.etkdg_mmff_torsion_search_json(1, 4, 42, 0, 200, 0.01),
);
console.log(conformers[0]?.status, conformers[0]?.energy, conformers[0]?.coords);
```

Omit the final argument for the unchecked quality search. Status 0 means
converged and status 1 unfinished; a non-finite energy is represented as null.
The gradient check is not a geometry or stereo guarantee and rejects enhanced
stereo groups. This synchronous search may be run in a Web Worker.

PDB, XYZ, and MOL2 readers return `RdkitReadResult`; call `molecule()` for a
handle and `coords_json()` for index-aligned coordinates. Browser limits are
explicit: at most 512 atoms for ETKDG/bounds, 64 torsion-search candidates,
4,096 stereoisomers, and
1,000,000 alignment matches. Invalid or unsupported inputs throw a stable JS
error instead of being silently coerced.

### Node.js

The published package is built with wasm-pack's `web` target. In a browser,
`await init()` locates the adjacent WASM asset. Node does not fetch `file:`
URLs, so pass the asset bytes explicitly. Save this as `benzene.mjs` and
run `node benzene.mjs` on Node.js 22 or later:

```js
import { readFile } from "node:fs/promises";
import init, { parse_smiles } from "@kent-tokyo/chematic";

const asset = import.meta.resolve("@kent-tokyo/chematic/chematic_wasm_bg.wasm");
await init({ module_or_path: await readFile(new URL(asset)) });
const mol = parse_smiles("c1ccccc1");
console.log(mol.formula()); // C6H6
mol.free();
```

### 3D embedding (`embed_pipeline_v2_json`)

Opt-in — does not change behavior of any existing 3D API (`generate_coords`,
`generate_and_minimize_*`, etc.), which remain the defaults.

```js
const response = JSON.parse(embed_pipeline_v2_json(mol, JSON.stringify({
  embedSeed: 7,
  maxAttempts: 8,
  embedTimeoutMs: null,
  useExpTorsions: false,
  useSmallRingTorsions: false,
  useMacrocycleTorsions: false,
  useMacrocycle14Bounds: false,
  includeLegacyTorsionHeuristic: false,
  stereoPolicy: "ignore",
  failOnUnevaluableStereo: false,
  forceFieldPolicy: "none",
  forceFieldMaxIterations: 200,
  gateMmff94TorsionOop: false,
  gateMmff94StretchBend: false,
  ringTorsionPolicy: "fail_closed",
  totalTimeoutMs: null,
  enforceChirality: false,
  expandImplicitHThroughPipeline: false,
})));
// response.ok, response.result / response.error — same shape as
// Mol.embed_pipeline_v2() in the Python binding.
```

For ring-fused declared stereocenters (e.g. testosterone, cholesterol) that
`enforceChirality` alone can't repair, `stereoPolicy: "repair_and_verify"` +
`enforceChirality: true` + `expandImplicitHThroughPipeline: true` are needed
*together* (issue #291/#383) — `pipeline_v2_stereo_safe_config_json` builds
that exact combination so a caller can't set one and forget another:

```js
const configResponse = JSON.parse(pipeline_v2_stereo_safe_config_json(
  "mmff94_with_uff_fallback", "fail_closed"
));
// configResponse.ok, configResponse.config (or configResponse.error, same
// shape as embed_pipeline_v2_json's own error) — modify configResponse.config
// (e.g. a different embedSeed) before passing it to embed_pipeline_v2_json.
const response = JSON.parse(
  embed_pipeline_v2_json(mol, JSON.stringify(configResponse.config))
);
```

Verified working end-to-end under real WASM (both `wasm-pack --target nodejs`
and `--target web`, the latter being what this package's npm build actually
uses) — success, typed-failure, and typed-timeout paths all return real
results. `embedTimeoutMs`/`totalTimeoutMs` use a monotonic clock that's
portable across native and `wasm32-unknown-unknown`
([`web-time`](https://crates.io/crates/web-time), backed by
`Performance.now()` in the browser); this does not claim identical wall-clock
precision across every JS engine, only that the value is finite, non-negative,
and enforced correctly on all of them.

`nearest_neighbors_json` keeps its historical chematic-native ECFP4 profile.
For the separately named RDKit-compatible Morgan profile, use
`rdkit_nearest_neighbors_json(querySmiles, dbSmilesJson, k)`. It returns the
same `{index, tanimoto}` shape and reports preprocessing failures without
silently falling back to native ECFP4.

For repeated queries, construct `new RdkitSearchIndex(dbSmilesJson)` once and
call `index.search_json(querySmiles, k)`. The prepared index is intended for
chunked libraries up to the WASM batch limit and applies the same fail-closed
RDKit-compatible profile without rebuilding database fingerprints per query.

## V3000 SGROUP syntax view

`v3000_sgroups_json(block)` exposes bounded, typed SGROUP syntax without
expanding polymer or Markush semantics. It preserves source order for unknown
attributes and returns `kindToken` for unknown group kinds. Group IDs, parent
references, atom references, and grouped-field counts are validated before
JSON is returned.

```js
const groups = JSON.parse(v3000_sgroups_json(v3000Block));
// [{ id, kind, parentId, atomIds, attributes, kindToken? }]
```

This is a syntax-level API; it does not claim polymer expansion, Markush
interpretation, or cross-engine semantic compatibility.

## Bundle size

| npm package, 1.3.17 | WebAssembly file | gzip -9 |
|---|---:|---:|
| `@kent-tokyo/chematic` | 18.8 MB | 6.9 MB |
| `@kent-tokyo/chematic-lite` | 2.2 MB | 0.8 MB |

Bundle size depends on the release, enabled features, and toolchain. Measure
the installed npm artifact for the version you deploy. The retained
[three-browser packet](../../benchmarks/2026-10-03-v1030-published-linux-three-browser-paired20.md)
documents the bounded browser performance comparison; it is not a current
bundle-size claim.

PNG rasterization (`tiny_skia`) is excluded from the WASM build — use SVG output instead. All SVG depiction APIs remain fully available.

## Versioned document binding boundary

The `*_v1` document APIs provide a stable JSON boundary for downstream editors:

```js
const parsed = JSON.parse(reaction_document_json_v1(JSON.stringify(document)));
const edited = JSON.parse(edit_reaction_document_json_v1(
  JSON.stringify(parsed),
  JSON.stringify({ kind: "set_step_condition", step_id: "step-1", key: "temperature", value: "25 C" }),
));

const cdxmlEnvelope = JSON.parse(cdxml_document_json_v1(cdxml));
const cdxmlAgain = cdxml_document_from_json_v1(JSON.stringify(cdxmlEnvelope));
```

`cdxml_document_json_v1` retains the exact `source` string and returns a
structural `document` summary with opaque objects and `diagnostics`. Use
`edit_cdxml_document_json_v1` for bounded page/object edits; it reparses the
result before returning. Errors are JSON-shaped with stable `code`, `path`, and
`message` fields (`malformed_input`, `resource_limit`,
`unsupported_construct`, `lossy_conversion`, or `serialization_error`).
`reaction_document_to_rxn_v1` and `cdxml_document_projection_json_v1` reject
lossy legacy projections with `lossy_conversion` diagnostics. These APIs do not claim
mechanism correctness, product prediction, complete stoichiometry, or full
ChemDraw/RXN compatibility.

## Building from source

```sh
wasm-pack build --target bundler --release -- --features elements,nuclear-data,surface,trajectory
```

The `elements`, `nuclear-data`, `surface`, and `trajectory` Cargo features are optional and
disabled by default for source builds. Enable the desired features to include
their bindings. The npm and Playground release workflows enable all four.
Without a feature its
exports are absent; the generated declarations match that build.

### Random access to fixed-atom DCD frames

For a fixed-atom DCD trajectory, later frame records contain only free-atom
coordinates. Keep the first frame's `positions()` and the reader's
`dcd_header()`, together with each frame's byte offset and length. After reading
a later byte range, call `read_fixed_dcd_frame(frameBytes, header, firstPositions,
'cosines')`. The reference must belong to the same unchanged trajectory; a
same-sized reference from another file cannot be detected. As with other DCD
reads, choose the cell convention used by the producing program.

`read_trajectory_json` also accepts `"auto"` as its format argument for
header-based detection of XTC, TRR and DCD. `TrajectoryChunkReader` continues
to require the format explicitly.

### Element properties

Enable the optional `elements` feature to include the detailed element data.
`element_info_json("Fe")` returns a JSON object containing PubChem periodic-table properties, or `null` for an unknown name or symbol. Missing numeric
values are `null`. Atomic radii are van der Waals radii in pm and density is
in g/cm³ at 0 °C and 1 atm. See `chematic-elements/README.md` for the source
snapshot and provenance. Shell populations, outer-shell counts, and group-style
valence counts are separate fields; the latter is a convention, not a bond
prediction. Without `elements`, this API and the detailed table are absent.

With that feature, `search_elements_json('{"group":17,"min_electronegativity":3}')`
returns atomic numbers and symbols in atomic-number order. Optional filters
are `period`, `group`, `block` (`s`, `p`, `d`, `f`), `category`, and
`min_electronegativity`; they are combined with AND. Missing electronegativity
does not satisfy a minimum. Period or group integers from 0 to 255 that are
outside their valid ranges return an empty array. Values outside 0–255,
unknown fields and block names throw. The block is a periodic-table layout
convention as described in `chematic-elements/README.md`.

`ranges` additionally combines inclusive numeric bounds, for example
`{"group":17,"ranges":{"melting_point_k":{"min":170,"max":300}}}`.
Omitted or null bounds are open; an empty range requires the value to exist.
Supported names are `electronegativity`, `atomic_radius_pm`,
`ionization_energy_ev`, `electron_affinity_ev`, `melting_point_k`,
`boiling_point_k`, and `density_g_cm3`. Missing values never match a range,
reversed bounds match nothing, and unknown property or bound names throw.

## Nuclear lifetime data attribution

Enable the optional `nuclear-data` Cargo feature to include
`nuclide_info_json` and its detailed data. Without it, the function and its
NUBASE data dependency are absent from the source build. Full npm and
Playground builds enable this feature.

`nuclide_info_json` includes ground-state lifetime fields extracted from F. G.
Kondev, M. Wang, W. J. Huang, S. Naimi and G. Audi, “The NUBASE2020 evaluation
of nuclear physics properties”, *Chinese Physics C* 45 (2021) 030001,
[doi:10.1088/1674-1137/abddae](https://doi.org/10.1088/1674-1137/abddae),
[CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). The data were
filtered to ground states and sorted by atomic and mass number. Isomers are not
included. A newer NUBASE2026 evaluation is available.

## Evaluated nuclide masses

Build with `--features nuclear-data` to include NUBASE2020 ground-state
mass data and expose `evaluated_nuclide_mass_json(atomicNumber, massNumber)`.
For example, `JSON.parse(evaluated_nuclide_mass_json(20, 52))` returns the
evaluated calcium-52 mass, the source mass excess and uncertainty in keV,
their estimate flags, and the converted mass and uncertainty in u. Missing
isotopes return JSON `null`; invalid, non-integral or non-finite inputs throw.
Conversion uses the CODATA 2018 factor used by AME2020, and the converted
uncertainty excludes uncertainty in that factor. Isomers are not included.
This opt-in API does not replace the RDKit-compatible mass table.

The mass data are derived from F. G. Kondev, M. Wang, W. J. Huang, S. Naimi
and G. Audi, “The NUBASE2020 evaluation of nuclear physics properties”,
Chinese Physics C 45 (2021) 030001, https://doi.org/10.1088/1674-1137/abddae,
licensed under https://creativecommons.org/licenses/by/3.0/. The source
evaluation is from 2020; floating-point digits do not imply source precision.
The `nuclear-data` feature is not enabled in a default build.

With this feature, `MolHandle.isotope_distribution_nubase2020_json(resolution)`
calculates bounded neutral isotope peaks using NUBASE2020 masses and the
existing RDKit-compatible natural abundances. It includes source-estimated
masses, does not propagate mass uncertainty, and throws if a required mass or
abundance is absent. The existing `isotope_distribution_json` retains its
RDKit-compatible masses and formatting. The NUBASE method returns full
floating-point values instead of rounding masses to four decimal places.

`MolHandle.isotope_distribution_approximate_nubase2020_json` provides the
same mass source for approximate spectra. Its five parameters, output fields,
browser work limits and probability-budget semantics match
`isotope_distribution_approximate_json`. Abundance and uncertainty limitations
remain the same as for the exact NUBASE method.

### Point-charge potential grid (`surface` feature)

`point_charge_potential_grid_json(requestJson)` evaluates a classical
point-charge model supplied by the caller. The JSON request contains
`sites: [{position: [x,y,z], charge_e}]`, `origin: [x,y,z]`, three `axes`
step vectors, `shape: [nx,ny,nz]`, and `epsilon_r`. Coordinates and step
vectors are in Å; charge is in elementary-charge units. Output includes the
same grid geometry, potential values in volts, the relative permittivity and
`value_order: "i_j_k_k_fastest"`. This model does not compute charges or an
electron density and excludes periodic images and dielectric boundaries.
Points coinciding with a site return an error. The request is bounded to
250,000 grid points and 5,000,000 charge–point interactions. Build with the
optional `surface` feature to expose this function.

### Batch conformer generation

`embed_smiles_batch_v2_json(smilesJson, configJson, addHydrogens)` generates an
ensemble per SMILES using the same explicit configuration and result fields as
`embed_ensemble_v2_json`. The outer result is `{schemaVersion, ok, results}`.
Each input result retains its `smiles`, `ok`, `atomSymbols` and ensemble
`result`, or an error `stage` and message. Coordinates follow `atomSymbols` and
are in Å. A successful entry may contain no retained conformers; inspect its
attempts. Invalid inputs do not discard results for other entries.

For browser resource bounds the function accepts 1–16 inputs, 1–10 attempts
per input, at most 4,096 SMILES bytes, 128 input atoms and 256 atoms after
hydrogen addition. It runs synchronously on one thread. Move it to a Web Worker
if blocking the UI is undesirable. Seeded results are reproducible in the same
environment; timeout settings depend on elapsed time. Use the complete
`perConformer`, `count`, `baseSeed`, `rmsdThreshold`,
`useSymmetricRmsdPruning` and `ensembleTimeoutMs` config documented by the
single-molecule ensemble API. The example configuration and assertions are in
[`tests/conformer_batch.test.mjs`](tests/conformer_batch.test.mjs).

For a Node smoke test, build the nodejs target and point `CHEMATIC_WASM_NODE`
to its `chematic_wasm.js`; run that `.mjs` file with Node. For the browser
smoke, build the `web` target, copy `tests/conformer_batch.browser.html` into
the output directory as `index.html`, serve it locally and open it in a browser.
