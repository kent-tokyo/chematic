# Migrate from RDKit

Choose a documented operation profile and compare outputs and refusals on your
own data before migrating. Use the [cheat sheet](rdkit_cheatsheet.md) for runnable
calls, the [compatibility scope](compatibility-scope.md) for supported options,
and the [validation report](validation.md) for versioned results. To upgrade
code that already uses chematic Cleanup, see [Cleanup migration](cleanup-migration.md).

## Upgrading from 1.3.7 or earlier: MCS defaults follow RDKit since 1.3.8

Since 1.3.8, the MCS defaults in Python, JavaScript (WASM) and the MCP tools
are RDKit `rdFMCS.FindMCS`'s: `CompareOrder` bonds (a
single bond may match an aromatic bond) and bond-first optimisation
(`maximizeBonds`). Through 1.3.7 they were `CompareOrderExact` and
atom-first, so the same call can now return a different, usually larger,
substructure. The default search-node limit also rose from 1,000,000 to
20,000,000. Rust's `find_mcs*` functions follow since 1.4.1.

| | Default since 1.3.8 (RDKit) | Keep the 1.3.7 result |
|---|---|---|
| Python `find_mcs`, `find_mcs_checked`, `find_mcs_smarts_checked` | `bond_compare="order"`, `bond_count_first=True` | `bond_compare="order_or_aromatic", bond_count_first=False, max_search_nodes=1_000_000` |
| JavaScript `mcs_smiles_json_with_config` (`mcs_smiles_json` and `mcs_smiles_json_with_ring_config` always use the new defaults) | `{"bondCompare": "order", "bondCountFirst": true}` | `{"bondCompare": "order_or_aromatic", "bondCountFirst": false, "maxSearchNodes": 1000000}` |
| MCP `find_mcs`, `find_mcs_checked` | RDKit defaults | Not configurable; call the Python or Rust API |
| Rust | `chematic_smarts::find_mcs_rdkit_default_checked`; `find_mcs*` since 1.4.1 | `find_mcs_order_exact_checked` |

```python
import chematic

mols = [chematic.from_smiles(s) for s in ("c1ccccc1CC", "C1=CC=CC=C1CCO")]
rdkit_like, timed_out = chematic.find_mcs_checked(mols)  # RDKit FindMCS defaults
old, old_timed_out = chematic.find_mcs_checked(
    mols, bond_compare="order_or_aromatic", bond_count_first=False,
    max_search_nodes=1_000_000)  # the 1.3.7 result
```

```js
const json = JSON.stringify(["c1ccccc1CC", "C1=CC=CC=C1CCO"]);
const rdkitLike = JSON.parse(mcs_smiles_json_with_config(json, "{}"));
const old = JSON.parse(mcs_smiles_json_with_config(json, JSON.stringify(
  { bondCompare: "order_or_aromatic", bondCountFirst: false, maxSearchNodes: 1000000 })));
```

If you stored MCS results or SMARTS made by 1.3.7 or earlier, either pin the old
options or regenerate and review them; do not mix the two in one dataset.

## Change the import line

For programs that stay within `chematic.rdkit_compat`, only the imports change:

```python
# from rdkit import Chem, DataStructs
# from rdkit.Chem import AllChem, Descriptors
from chematic.rdkit_compat import Chem, DataStructs
from chematic.rdkit_compat.Chem import AllChem, Descriptors
```

[`rdkit_workflows.py`](https://github.com/kent-tokyo/chematic/blob/main/scripts/checks/rdkit_workflows.py)
holds the programs that CI runs both ways and compares. What is provided is
listed in [the API page](rdkit-compat-api.md); anything else raises rather than
approximating. For conformers, alignment and force fields, see
[3D structures](3d-rdkit.md). Ring order, and the order of atoms inside a ring from
`GetRingInfo`, can differ from RDKit's.

## Core calls in Python, Rust and JavaScript

The same operations in the three bindings. JavaScript names are the
`@kent-tokyo/chematic` exports; free each `MolHandle` with `.free()`.

| Task | RDKit (Python) | chematic Python | chematic Rust | chematic JavaScript |
|---|---|---|---|---|
| Parse SMILES | `Chem.MolFromSmiles(s)` | `chematic.from_smiles(s)` | `chematic_smiles::parse(s)?` | `parse_smiles(s)` |
| Canonical SMILES | `Chem.MolToSmiles(m)` | `mol.smiles` | `chematic_smiles::canonical_smiles(&mol)` | `mol.canonical_smiles()` |
| SMARTS match | `m.GetSubstructMatches(Chem.MolFromSmarts(q))` | `mol.find_matches(q)` | `chematic_smarts::find_matches(&chematic_smarts::parse_smarts(q)?, &mol)` | `smarts_match_atoms(q, mol)` (JSON) |
| RDKit Morgan r2, 2048 bits | `GetMorganGenerator(radius=2, fpSize=2048).GetFingerprint(m)` | `mol.rdkit_ecfp4_numpy()` | `chematic_fp::rdkit_morgan_ecfp4_bitvec(&mol)?` | `rdkit_ecfp4_bitvec(mol)` |
| Threshold search over a library | `DataStructs.BulkTanimotoSimilarity` + filter | `PreparedFingerprintIndex.from_smiles(db, fp="rdkit_ecfp4").search_threshold(q, 0.7, k=n)` | `chematic_fp::PreparedFingerprintIndex::try_new(&mols, chematic_fp::FpType::RdkitEcfp4)?` then `try_search_threshold` | `new RdkitSearchIndex(dbJson).search_json_threshold_precise(q, 0.7, k)` (up to 1,024 rows per index) |
| MCS with RDKit defaults | `rdFMCS.FindMCS(mols)` | `chematic.find_mcs_checked(mols)` | `chematic_smarts::find_mcs_rdkit_default_checked(&refs)` | `mcs_smiles_json_with_config(json, "{}")` |
| InChI / InChIKey | `Chem.MolToInchi(m)`, `Chem.MolToInchiKey(m)` | `mol.standard_inchi`, `mol.standard_inchikey` | `chematic_inchi::standard_inchi(&mol)?`, `chematic_inchi::standard_inchi_key(&inchi)?` (`native-inchi`) | `mol.to_standard_inchi()`, `mol.to_standard_inchikey()` |

`mol.approximate_inchi` and `mol.approximate_inchikey` are chematic's pure-Rust
identifiers, not Standard InChI; see the boundaries below.

## Reading molecules the way RDKit does

`from_smiles`, `chematic_smiles::parse` and `parse_smiles` keep the molecule as
written: hydrogens written as atoms stay atoms, and in Rust a Kekulé ring stays
Kekulé. SMARTS matches and canonical SMILES answer for that graph; fingerprints
and MCS perceive aromatic rings first. To compare
with `Chem.MolFromSmiles`, read with `chematic.from_smiles_rdkit(s)`,
`chematic_smiles::parse_rdkit_smiles(s)?` or `parse_smiles_rdkit(s)` instead.
Atom indices then follow RDKit's order.

Toolkits read `@` differently at a sulfur, phosphorus or nitrogen with a lone
pair when it is written first (`[S@](=O)(C)CC`) or has single bonds only and one
ring-closure digit (`CC1CC[S@+]1[O-]`). All readers above follow RDKit. For SMILES
written by Open Babel, Indigo or CDK, use `from_smiles_lone_pair_as_hydrogen(s)`
(Rust `parse_lone_pair_as_hydrogen`, WASM `parse_smiles_lone_pair_as_hydrogen`).
The [omitted-ligand table](https://github.com/kent-tokyo/chematic/blob/main/validation/stereo_omitted_ligand/README.md) lists
what each toolkit does for 57 SMILES and SMARTS cases.

## API map

| Task | RDKit | chematic | Boundary |
|---|---|---|---|
| Parse SMILES | `Chem.MolFromSmiles(s)` | `chematic.from_smiles(s)`; Rust `chematic_smiles::parse` | Invalid inputs and error text need not match. |
| Write SMILES | `Chem.MolToSmiles(m)` | `mol.smiles`; Rust `canonical_smiles` | Text equality is not a general identity test. |
| Match SMARTS | `mol.HasSubstructMatch(q)` | `mol.has_substructure(q)` / `mol.find_matches(q)`; opt-in `mol.find_matches_rdkit_parity(q)` | Native query interpretation has recorded residuals. `@` and `/` are matched by default; RDKit ignores them unless `useChirality=True` (here `use_chirality=False` ignores them). In that mode, `[C@](C)(O)N` reads its omitted ligand like `[C@H](C)(O)N`; RDKit reads the mirror image. The opt-in result distinguishes no-match from typed refusal; match atom order can differ. |
| Molecule queries and edits | `m.GetSubstructMatches(qmol)`, `DeleteSubstructs`, `ReplaceSubstructs`, `ReplaceSidechains` | `chematic.mol_substruct_matches`, `delete_substructs`, `replace_substructs`, `replace_sidechains` | No `useChirality`; a replaced stereocentre neighbour keeps its configuration. See [scope](substructure-edits.md). |
| Salt stripping | `SaltRemover().StripMol(m)`, `StripMolWithDeleted` | `chematic.SaltRemover().strip_mol(m)`, `strip_mol_with_deleted` | Same default `Salts.txt` list; also returns removed-fragment counts; result not re-sanitized. See [salt remover](salt-remover.md). |
| Renumber / delete / insert with metadata | `Chem.RenumberAtoms`, `RWMol.RemoveAtom`, `Chem.CombineMols` | `chematic.AnnotatedMol`; WASM `AnnotatedMolHandle`; Rust `chematic_core::annotated::AnnotatedMolecule` | Molecule/atom/bond properties, conformers, S-groups and source indices survive every edit, including identity permutations where RDKit drops properties and S-groups. See [contract](metadata-preserving-edits.md). |
| Descriptors | `Descriptors.MolWt(m)`, `rdMolDescriptors.CalcTPSA(m)` | `mol.mw`, `mol.tpsa`, `mol.descriptors()` | Choose native or named RDKit-compatible profiles explicitly. `mol.tpsa_including_s_and_p` is `CalcTPSA(m, includeSandP=True)`. |
| Fingerprints | `rdFingerprintGenerator.GetMorganGenerator(...)` | `mol.ecfp4()` or named RDKit-compatible Morgan API | Native ECFP and RDKit Morgan bit positions are different profiles. |
| Path enumeration | `Chem.FindAllPathsOfLengthN` | `mol.rdkit_paths_of_length(length)` | Ordered atom/bond indices, rooted/H/shortest options and bounded search. See [scope](rdkit-path-enumeration.md). |
| Atom environments | `Chem.FindAtomEnvironmentOfRadiusN` | `mol.rdkit_atom_environment(radius, rooted_at_atom)` | Ordered model bonds and atom distances; hydrogen/size flags and bounded search. See [scope](rdkit-atom-environment.md). |
| NumPy graph matrices | `Chem.GetAdjacencyMatrix`, `Chem.GetDistanceMatrix` | Same function names on `chematic.rdkit_compat` | Bounded to 1024 input atoms, empty cache prefix and zero adjacency fill; refuses prepared-index mismatch. See [NumPy facade](compat-graph-matrices.md). |
| Graph queries | `Chem.GetAdjacencyMatrix`, `Chem.GetShortestPath` | `mol.rdkit_adjacency_matrix()`, `mol.rdkit_shortest_path(start, end)` | Sanitized RDKit atom order; adjacency emptyVal=0 only; 1024 atom / 16384 bond input caps. See [graph-query scope](rdkit-graph-queries.md). |
| Similarity | `DataStructs.TanimotoSimilarity(a, b)` | `chematic.tanimoto(a, b)` | Use fingerprints from the same declared profile. |
| 2D depiction | `rdMolDraw2D.MolDraw2DSVG` | `mol._repr_svg_()`; Rust `chematic_depict::depict_svg` | SVG supported; PNG requires the optional feature. |
| Conformer transforms | `rdMolTransforms.Set*`, `ComputeCanonicalTransform`, `CanonicalizeConformer` | `mol.set_*`, `mol.compute_canonical_transform(...)`, `mol.canonicalize_conformer(...)`; Rust `chematic_3d::mol_transforms` | chematic returns new coordinates instead of mutating a conformer. Degenerate principal-axis frames are not byte-identical across solvers. |
| Batch conformer RMSD | `rdMolAlign.GetAllConformerBestRMS`, `GetAllConformerBestRMSToRef` | `mol.rdkit_all_conformer_best_rms(...)`, `mol.rdkit_all_conformer_best_rms_to_reference(...)`; Rust and WASM equivalents | RDKit-compatible atom matching and result order. Coordinates remain caller-owned; the batch APIs do not mutate conformers. |
| Conformer RMS pruning | `EmbedParameters.pruneRmsThresh`, `useSymmetryForPruning` | `mol.rdkit_embed_multiple_confs(n, prune_rms_thresh=..., use_symmetry_for_pruning=...)`; any ensemble: `mol.rdkit_prune_conformers_by_rms(conformers, threshold)` | Same keep-or-drop rule (heavy atoms, symmetry over at most 1000 automorphisms); kept indices match RDKit 2026.09.2 on the recorded cases. Pruned attempts are not replaced, as in RDKit. |
| Force-field restraints | `ff.AddFixedPoint`, `MMFFAdd*Constraint`, `UFFAdd*Constraint` | `field.add_fixed_point(...)`, `field.add_{distance,angle,torsion,position}_constraint(...)` on `mol.mmff_force_field(...)` / `mol.uff_force_field(...)` | Same argument order and formulas; energies, gradients and minimized coordinates match RDKit 2026.09.2 on the recorded check. Invalid bounds raise instead of producing NaN. See [force-field restraints](force-field-restraints.md). |
| Core-constrained embedding | `EmbedMolecule(coordMap=...)`, `EmbedMultipleConfs(coordMap=...)`, `AllChem.ConstrainedEmbed` | `mol.rdkit_embed_with_coord_map(m)`, `mol.rdkit_embed_multiple_confs_with_coord_map(n, m)`, `mol.rdkit_constrained_embed(m, use_tethers=...)` with `m = {atom: (x, y, z)}` | Same bounds, stereo-check and ETKDG handling of mapped atoms; `ConstrainedEmbed`'s alignment and UFF tethers. Core distance error and `EmbedRMS` match RDKit 2026.09.2 on the recorded cases. Multi-fragment molecules raise instead of ignoring the map; `useRandomCoords` is not offered. See [core-constrained embedding](constrained-embedding.md). |
| Checked conformer ensembles | ETKDG embedding and MMFF optimization | Experimental `mol.etkdg_embed_multiple_confs_mmff_mixed_checked(...)` and `..._compatible_checked(...)`; see [checked conformer ensembles](checked-conformer-ensembles.md) | Opt-in source APIs with stereo and gradient checks; returned count and convergence can vary. Independent quality evaluation is ongoing. |
| Molecule properties | `mol.GetProp(key, autoConvert=False, default=...)`, typed `Get*Prop` | Same names on native `Mol` and `chematic.rdkit_compat.Mol` | Omitting `default` raises `KeyError`; an explicit fallback, including `None`, is returned unchanged. Typed setters preserve `int`, unsigned, `float`, and `bool` identity under `autoConvert=True`, including across pickle round trips. |
| Molecule name | `mol.GetName()`, `mol.SetName(name)` | Same names on native and `rdkit_compat` `Mol`/`RWMol` | Uses the conventional `_Name` property. An unset name returns an empty string; SDF writers place it in the MOL header rather than an SD data field. |
| Reactions | `AllChem.ReactionFromSmarts(...).RunReactants(...)` | `chematic.run_smirks(...)` | Bounded template application, not full SMIRKS parity. Reactant templates are SMARTS queries (`X`, `D`, `;`, `,`, `!`, `$()`); product templates follow RDKit's product semantics (query-only features dropped, element changes applied, unspelled charge and H kept from the reactant) and products must pass RDKit's sanitize valence rules. Canonical SMILES spelling differs from RDKit's; compare by InChIKey or re-canonicalize. |
| Tautomers | `rdMolStandardize.TautomerEnumerator` | `mol.rdkit_canonical_tautomer()`, `mol.rdkit_tautomers()` | Named RDKit 2026.03.1-compatible profile; preserve refusals and compare on your corpus. |
| MCS | `rdFMCS.FindMCS(mols)` | `chematic.find_mcs(...)` / `find_mcs_checked(...)` | Check timeout separately from no match; checked resource-limit exhaustion raises a typed error. |
| MCS options | `FindMCS(..., threshold=, matchValences=, ringCompare=, seedSmarts=)` | Same keywords on `find_mcs*`: `threshold=`, `match_valences=`, `ring_compare="ignore" / "permissive" / "strict"`, `seed_smarts=` | The defaults are RDKit's (`bond_compare="order"` = `CompareOrder`, `bond_count_first=True` = `maximizeBonds`); through 1.3.7 they were `"order_or_aromatic"` and atom-first, so pass `bond_compare="order_or_aromatic", bond_count_first=False, max_search_nodes=1_000_000` for the 1.3.7 results. WASM (`bondCompare`, `bondCountFirst`) and the MCP `find_mcs` tools use the same RDKit defaults. In Rust, `find_mcs_rdkit_default_checked` / `find_mcs_rdkit_checked` use them; the older `find_mcs*` functions keep `CompareOrderExact` and atom-first. With `threshold < 1`, chirality, complete rings, ring fusion and seeds raise `ValueError`. |
| Batch processing | Python loops / `BulkTanimotoSimilarity` | `chematic.bulk.*`, `descriptors_df(...)` | Preserve original input index and all failure outcomes. |
| Browser | `@rdkit/rdkit` | `@kent-tokyo/chematic` | Compare the published packages on the same operation and host. |

To use an MCS query for ring-constrained searches, request the bond-first
objective and retain its SMARTS:

```python
import chematic

mols = [chematic.from_smiles(s) for s in ("CCO", "CCCO")]
smarts, timed_out = chematic.find_mcs_smarts_checked(
    mols, ring_matches_ring_only=True, timeout_ms=2000
)
if timed_out or smarts is None:
    raise ValueError("MCS was not proven optimal")
query = chematic.compile_smarts(smarts)
assert all(query.matches(mol) for mol in mols)
assert not query.matches(chematic.from_smiles("C1CCOCC1"))
```

The returned query includes ring membership on atoms and bonds. Resource-limit
exhaustion raises `ChematicInputError`; a timeout may return a partial query.

The Python import surface is typed, but similarly named calls may have
different defaults, result shapes, or supported chemistry. The
[language-binding guide](language-bindings.md) maps Rust, Python and WASM
errors and ownership. The [format matrix](format-capabilities.md) lists
read/write coverage rather than assuming every RDKit format is supported.

For CLI comparisons, select `fingerprint SMILES --algorithm rdkit_morgan`
for RDKit's radius-2, 2048-bit Morgan profile. The other 2048-bit profiles
are `rdkit_pattern`, `rdkit_rdk`, `rdkit_torsion`, and `rdkit_atom_pair`.
These names also work with `similarity`,
`batch-fingerprints`, and `batch-similarity`. The CLI's default `ecfp4` is
the native profile and has different bit positions. Use
`substructure SMILES SMARTS --use-chirality` (or
`batch-substructure --use-chirality`) to enforce tetrahedral and E/Z
stereochemistry; without the flag, directional SMARTS bonds do not constrain
geometry. The opt-in CLI route removes non-stereogenic atom tags and rejects
non-stereogenic double-bond markers using the RDKit-compatible legacy
perception port. An unsupported perception input is
reported as an error instead of being silently counted as a nonmatch.
For RDKit-style aromaticity and ring-query interpretation, add
`--rdkit-parity` to either substructure command. This selects the existing
experimental aromaticity and symmetrized-SSSR search profile; a perception
or ring-model failure is reported as an error. The flag can be combined with
`--use-chirality`. The unflagged commands retain native search semantics.
The comparison in
`validation/results/rdkit-cli-search-25query-stress-v1-2025.09.3.json`
records this option's agreement against RDKit 2025.09.3; it is a bounded
Boolean search comparison, not a full SMARTS compatibility certificate.
Directional markers on a closing ring digit are interpreted from the closing
atom back to the opening atom, including in stereo-sensitive SMARTS searches.
The reproducible CLI regression gate is
`scripts/validation/rdkit_cli_stereo_fingerprint_gate.py`; its optional
`--stereo-self-corpus` argument also checks stereo-bearing corpus entries.

## Chemistry boundaries to check first

- **Identity and stereo:** `canonical_smiles()` is a representation, not a
  universal deduplication key. Use the fail-closed
  `canonical_smiles_stable_key()` only within its documented domain. The
  accurate CIP mode is opt-in; unresolved centers remain unresolved. On a
  pinned exposed 10,000-row source comparison, 9,995 rows agree and five
  return typed abstentions. This is not complete CIP parity.
- **Aromaticity and SMARTS:** `from_smiles` keeps the molecule as written; use
  `from_smiles_rdkit` to compare with RDKit (see above). With default settings,
  2,458,000 SMARTS pairs on 2,000 unseen ChEMBL molecules had no differences
  from RDKit 2026.09.3
  ([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-smarts-mcs-holdout/README.md)).
  That is a fixed query set, not full SMARTS compatibility. The opt-in
  `find_matches_rdkit_parity` reports a typed refusal separately from no match:
  check `result["status"]` before using `result["matches"]`.
- **Fingerprints:** native `ecfp4()` uses its own hashing. Use the named
  RDKit-compatible Morgan API when comparing RDKit bits or rebuilding an
  existing search index; never mix the two profiles in one index. Exact top-k
  fingerprint searches include zero-similarity rows when needed to fill `k`,
  with equal scores ordered by input index. Use a positive threshold if those
  rows should be excluded.
- **InChI:** the pure-Rust `mol.approximate_inchi`/`approximate_inchikey` path is
  not Standard InChI; do not use it for database lookup. The PyPI wheels include
  `mol.standard_inchi`/`standard_inchikey`. Rust builds and source builds need
  the optional `native-inchi` feature and a C compiler.
- **3D:** `rdkit_embed_*` (ETKDGv3) with a fixed seed and the RDKit-compatible
  MMFF94 optimization gave RDKit 2026.09.3's coordinates on 299 unseen PDB
  ligands on Linux and Windows
  ([record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-3d-pdb-holdout-v7/README.md)).
  `generate_3d_dreiding`, `embed_pipeline_v2` and ETKDGv4 are separate paths and remain
  experimental. A match on tested molecules does not cover every seed,
  topology or platform.
- **Rich formats and reactions:** CDXML presentation editing and
  Markush/polymer expansion are bounded. V3000 coordination/haptic
  semantics are not generally interchangeable. The published v1.0.30
  reaction audit matches the original 57 fixtures but retains differences
  in an 83-case extension; it does not predict yield or selectivity.
  `run_smirks_checked(..., rdkit_compat=True)` reproduces RDKit 2026.03.6
  reaction stereochemistry, including its bond-order-dependent tag copy;
  it returns `typed_unsupported` (`ambiguous_stereo_bond_order`) when the
  answer depends on ring-closure numbers the input molecule does not keep.
  The native `run_smirks` keeps its own stereo semantics (reactant `@`/`@@`
  filter matches; product tags are geometric).

## Move a persisted workflow safely

For a batch of SMILES, the following uses the RDKit-compatible Morgan and
tautomer profiles and compiles the SMARTS patterns once:

```python
import chematic

patterns = chematic.SmartsSet(["c1ccccc1", "C(=O)O"])
for smiles in ["CC(=O)O", "c1ccccc1O"]:
    mol = chematic.from_smiles(smiles)
    matches = patterns.get_matches(mol)  # indices into the pattern list
    morgan_bits = mol.rdkit_ecfp4_numpy()  # radius 2, 2048 bits
    tautomer_smiles = mol.rdkit_canonical_tautomer()
    print(smiles, matches, morgan_bits.nonzero()[0], tautomer_smiles)
```

Handle parse and compatibility errors in the calling application and record
the input that failed. `canonical_tautomer()` is the same tautomer as a
`Mol`; `native_canonical_tautomer()` selects using chematic's own rules, which
`standardize()` also applies. Verify SMARTS chirality options
and fingerprint parameters against the original workflow.

On the 10,000-row exposed corpus, chematic 1.2.11's RDKit-profile tautomer
matched RDKit 2026.9.3 on 9,997 rows. Three selections differed. The
[comparison record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-01-python-migration-v1211.md)
lists the inputs, package hashes, other operation results and limitations.

1. Pin both package versions, operation options, corpus hash and failure
   policy. Do not substitute a source-build result for a published package.
2. Choose a fingerprint and aromaticity/CIP profile. Rebuild persisted
   fingerprints and search indexes; do not import RDKit bit vectors as native
   chematic ECFP.
3. Compare semantic graph, stereo, numeric tolerances and failed/refused rows
   on representative held-out inputs. Do not use canonical-SMILES string
   equality as the only test.
4. In browser code, release `MolHandle` objects with `.free()` and keep
   unsupported or cancelled rows visible. The [browser guide](../use-cases/browser-app.md)
   has working examples.

The [v1.0.30 artifact packet](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-02-v1.0.30-published-artifact-gates.md)
and [benchmark index](https://github.com/kent-tokyo/chematic/tree/main/benchmarks)
provide versions, denominators and raw records. Older measurements remain
historical; none imply blanket parity or superiority over RDKit.
