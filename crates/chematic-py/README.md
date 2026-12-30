# chematic

**A cheminformatics engine with machine-checked proofs for its core algorithms, and RDKit-compatible results by default.**

SMILES parsing, descriptors, fingerprints, substructure search, formats,
reactions and bounded 3D tools for Python, on a pure-Rust core.

The proofs are written in Lean 4 and are about mathematical models of the algorithms, not about the Rust code itself. The Rust code is tested against those models on generated and real molecules. [What is proved and what is not](https://kent-tokyo.github.io/chematic/reference/formal-verification/)

Default results follow RDKit 2026.09, and `chematic.rdkit_compat` accepts RDKit-style calls for a documented subset. Documented exceptions keep chematic's own method, such as `Mol.ecfp4()`; `Mol.rdkit_ecfp4()` returns RDKit's bits. [Measured agreement](https://kent-tokyo.github.io/chematic/reference/rdkit-comparison/) · [Migrate from RDKit](https://kent-tokyo.github.io/chematic/reference/rdkit-migration/)

See [PyPI](https://pypi.org/project/chematic/) for available versions and
the [validation report](https://kent-tokyo.github.io/chematic/reference/validation/)
for package results.

## Speed

**chematic 1.3.14 screened one million ChEMBL molecules against 100 SMARTS patterns in 17.2 seconds. All 100 million decisions agreed with RDKit.**

Each value is the median of three runs of the published Python wheels on one GitHub-hosted Linux machine (AMD EPYC), using a single thread. Both processed every row. Morgan fingerprints matched on every row, and TPSA values agreed within 1e-9.

| One million ChEMBL 36 SMILES, including parsing | chematic 1.3.14 | RDKit 2026.9.3 | RDKit time / chematic time |
|---|---:|---:|---:|
| 100 SMARTS patterns | 17.20 s | 515.98 s | 30.0× |
| Morgan fingerprint (radius 2, 2,048 bits) | 10.26 s | 102.21 s | 10.0× |
| TPSA | 6.14 s | 78.98 s | 12.9× |

Both packages precompiled the patterns. For each molecule, chematic called `SmartsSet.get_matches` once and RDKit called `HasSubstructMatch` 100 times. The timings include that difference in Python calls. [Measurements and output checks](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-26-wheel-1314/README.md) · [More comparisons](https://kent-tokyo.github.io/chematic/reference/speed-comparison/)

In a [comparison with six other toolkits](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-26-toolkit-landscape-1314.md), including Open Babel, CDK and FPSim2, chematic was the fastest in all 17 operations on one Linux machine.

## Installation

```bash
pip install chematic
```

For source builds, the `surface` and `trajectory` Cargo features are optional.
The wheel build configuration enables both, as well as `native-inchi`; direct
minimal Cargo builds omit their APIs unless explicitly enabled. The bundled
Python type stubs describe the full wheel, not a custom minimal build.

## Quick Start

```python
import chematic

mol = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print(mol.mw, mol.tpsa)
print(chematic.tanimoto(mol.ecfp4(), chematic.from_smiles("CCO").ecfp4()))
svg = mol.svg()
```

[Python quick start](https://kent-tokyo.github.io/chematic/getting_started/quickstart/) · [With RDKit and other tools](https://kent-tokyo.github.io/chematic/use-cases/python-ecosystem/) · [Notebook workflow](https://kent-tokyo.github.io/chematic/use-cases/python-notebook/)

For experimental single-conformer ETKDGv4 all-in-one embedding, call
`mol.add_hydrogens().etkdg_v4_aio_embed(random_seed=42)` on a molecule with
one fragment. `mol.add_hydrogens().etkdg_v4_aio_embed_seeds([42, 43])` returns
one result per explicit seed, with `None` for an exhausted attempt limit. It
does not rank, minimize MMFF energy or prune duplicates. Coordinate maps are
unsupported, and coordinates can vary across platforms. `fused_distances=True` selects an
experimental interpolation mode that can change conformers substantially.
For seed-ordered MMFF outcomes and a best converged index, call
`mol.add_hydrogens().etkdg_v4_aio_embed_seeds_mmff_checked([42, 43])`.
Unsupported or unfinished candidates remain visible and are not ranked.

To continue only unfinished MMFF minima without repeating embedding, use
`with_h.etkdg_v4_aio_embed_seeds_mmff_continued([42, 43],
max_mmff_iters=500, continuation_mmff_iters=500)`. Inspect the returned
`initial` and `final` reports and `attempted_indices` / `accepted_indices`.
The second budget is per unfinished candidate and starts a fresh optimizer;
zero skips continuation. Convergence does not guarantee an experimental pose.

To retain a small energy-ranked, geometrically diverse set, pass only eligible
conformers and their comparable energies to `select_energy_ranked_diverse`:

```python
with_h = chematic.from_smiles("CCCC").add_hydrogens()
report = with_h.etkdg_v4_aio_embed_seeds_mmff_checked([42, 43, 44, 45])
eligible = [(i, e) for i, e in enumerate(report["entries"])
            if e["outcome"] == "converged"]
indices = with_h.select_energy_ranked_diverse(
    [e["coordinates"] for _, e in eligible],
    [e["energy"] for _, e in eligible],
    max_conformers=4, rmsd_threshold=0.5,
)
if indices:
    lowest_energy = eligible[indices[0]][1]["energy"]
    indices = [i for i in indices
               if eligible[i][1]["energy"] <= lowest_energy + 2.0]
seed_indices = [eligible[i][0] for i in indices]
```

This example filters the selected set to within 2 kcal/mol of its lowest
MMFF energy. The threshold is illustrative; the retained poses and useful
window depend on the application.

Returned indices refer to the supplied conformer list. Filter for convergence
and required stereochemistry first. RMS pruning can also discard a useful pose;
the threshold is a tradeoff, not a guarantee of pose accuracy.

See the [Python notebook guide](https://kent-tokyo.github.io/chematic/use-cases/python-notebook/)
for descriptors and batch analysis and the
[API reference](https://kent-tokyo.github.io/chematic/api/chematic/) for molecule
methods, indexed SDF, pickle and optional workflows. See
[Cleanup migration](../../docs/reference/cleanup-migration.md) for error behavior.

## Molecular GNN input

`Mol.ogb_graph_features()` returns the OGB categorical graph schema as NumPy
`int64` arrays. It works with molecules from SMILES, SDF records, and MOL2.
The keys are `node_feat` `(N, 9)`, `edge_index` `(2, 2E)`, `edge_feat`
`(2E, 3)`, and `num_nodes`. The edges and their features have the same order,
with one edge in each direction per bond. PyTorch and PyG are optional:

```python
import chematic

for source_index, record, error in chematic.iter_sdf_checked("ligands.sdf"):
    if error is not None:
        print(f"Rejected SDF record {source_index}: {error}")
        continue
    assert record is not None
    graph = record.ogb_graph_features()
    # Attach record.name and record.properties() as labels or IDs as needed.
    # With PyTorch Geometric installed:
    # import torch
    # from torch_geometric.data import Data
    # data = Data(
    #     x=torch.from_numpy(graph["node_feat"]),
    #     edge_index=torch.from_numpy(graph["edge_index"]),
    #     edge_attr=torch.from_numpy(graph["edge_feat"]),
    #     num_nodes=graph["num_nodes"],
    # )
```

The default removes RDKit-removable hydrogen graph atoms, following OGB's
default SMILES conversion. Pass `remove_hs=False` to retain the atoms already
present in the molecule; this option does not add hydrogens. Unsupported
chemistry raises `ValueError`. This export contains categorical graph features,
not coordinates or SD properties. `iter_sdf_checked` reports a rejected record
at its source index. Its default reader limits are 1 GiB and 100,000 records;
pass positive `max_input_bytes` and `max_records` overrides for larger files.
Use `SdfRecord.ogb_graph_features()` for V2000 or V3000 SDF input: it retains
explicitly unknown double-bond stereo (V2000 code 3 or V3000 `CFG=2`). The generic
`Mol.ogb_graph_features()` has no record-level stereo diagnostic to read.
For a 3D SDF, chirality inferred by RDKit from coordinates can differ from
the chirality retained in `record.mol` from the CTAB wedge representation.

## 3D without silent failures

`generate_3d_etkdg` and `minimize_mmff94` return coordinates even when ETKDG
or MMFF94 could not be applied. When that matters, use the calls that say what
happened:

```python
import chematic

result = chematic.embed_smiles_checked("CC(=O)Oc1ccccc1C(=O)O")
if not result["ok"]:
    raise RuntimeError(f"{result['reason']}: {result['message']}")

mol = chematic.from_smiles("Cl[Pt](Cl)(N)N").add_hydrogens()
start = mol.generate_3d_etkdg_report()  # method: "etkdg" or "dreiding"
report = mol.minimize_mmff94_report(start["coords"])
assert report["status"] == "mmff_unavailable"  # coordinates are unchanged
```

A salt or mixture is refused as `"disconnected"`: embed each fragment and
place them yourself.

## Features

- Read and write common molecule formats, including indexed SDF. See the
  [format matrix](../../docs/reference/format-capabilities.md).
- Compute descriptors and fingerprints, run SMARTS and reaction workflows,
  and render SVG, PDF or EPS depending on build features.
- Use opt-in 3D embedding and prepared MMFF94/UFF force fields. The
  [validation report](../../docs/reference/validation.md) describes
  their tested limits.
- RDKit-compatible profiles with their own methods, compared bit for bit with
  RDKit 2026.09.3: Morgan (`Mol.rdkit_ecfp4()`, `Mol.rdkit_ecfp_config()`),
  FCFP (`Mol.rdkit_fcfp()`), Avalon, 3D descriptors, shape scores and TFD.
- Read and write MD trajectories (XTC, TRR, DCD; `read_trajectory`,
  `write_trajectory`; files of any size frame by frame or by frame number
  with `TrajectoryReader(path)`), compute RMSD, RMSF and radial distribution functions,
  and extract isosurfaces from volumetric grids (`VolumetricGrid`:
  Cube, MRC, XSF, DelPhi PHI).
- Select atoms in mmCIF complexes (`MmcifStructure`), extract
  the local environment of a selection, and write selections as mmCIF or
  PDB and ligands as SDF and JSON.
- RDKit embedding options on `Mol.rdkit_embed` /
  `rdkit_embed_multiple_confs` (random-coordinate starts, box size, failure
  tracking with `track_failures=True`, timeouts and others).
- Offline names and NMR: `from_iupac_name` reads English systematic names,
  `resolve(name, provider="local")` also looks up trivial names,
  `Mol.iupac_name()` writes names (experimental; refuses what it cannot
  name), and `predict_nmr_shifts` estimates 1H and 13C shifts with an
  uncertainty per signal.
- Convert between file formats with `convert`; `formats()` lists them.
- Bulk APIs that compute straight from a list of SMILES
  with the GIL released and no `Mol` per row: `chematic.bulk.rdkit_tpsa`
  and `chematic.bulk.rdkit_morgan` (same values as the per-molecule
  methods; `None` for a SMILES that does not parse).
- More parallel bulk APIs with per-row-identical results:
  `chematic.bulk.canonical_smiles`, `bulk.rdkit_smiles`, `bulk.standard_inchi`,
  `bulk.standard_inchikey` (list of SMILES, `n_threads`) and `bulk.read_sdf`
  (same tuples as `iter_sdf_checked`, records parsed in parallel).
- `Mol.rdkit_mhfp` and `Mol.rdkit_secfp` provide RDKit-compatible
  MinHash fingerprints. `chematic.bulk.rdkit_descriptors` accepts SMILES and
  `Mol` objects and returns aligned descriptor values and a validity mask.
- Complete molecules from small-molecule crystal CIFs
  (`cif_molecules`), also when a CIF gives only its space group
  (`space_group`); BigSMILES random copolymers.
- Check SDF files record by record (`validate_sdf`), compare
  two molecules aspect by aspect (`diff_molecules`), convert with a
  read-back check (`convert_checked`), and explain why a SMARTS query does
  not match (`Mol.explain_substructure`, `Mol.explain_substructure_svg`).

## RDKit compatibility

The operation/profile boundaries and measured oracle lanes are listed in the
[Compatibility Contract dashboard](../../docs/reference/compatibility-dashboard.md).
For persisted fingerprints, saved indices, canonical identity, stereo, and
browser/Worker migration decisions, read the
[RDKit migration guide](../../docs/reference/rdkit-migration.md) before changing a
production workflow. Native ECFP and RDKit-compatible Morgan are separate
profiles; rebuild stored fingerprints and indices under the chosen profile.

`chematic.rdkit_compat` provides a lightweight RDKit-compatible subset for environments where RDKit is unavailable (WASM, serverless, conda-free CI):

```python
from chematic import rdkit_compat as Chem
from chematic.rdkit_compat import Descriptors, rdMolDescriptors, DataStructs

mol = Chem.MolFromSmiles("CC(=O)Oc1ccccc1C(=O)O")

# Descriptors
Descriptors.MolWt(mol)          # 180.16
rdMolDescriptors.CalcTPSA(mol)  # 63.6

# Fingerprint (ExplicitBitVect) with bitInfo
bitInfo = {}
fp = rdMolDescriptors.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048, bitInfo=bitInfo)
fp.GetNumBits()                         # 2048
bitInfo                                 # {bit: ((atom_idx, radius), ...)}
DataStructs.TanimotoSimilarity(fp, fp)  # 1.0
DataStructs.BulkTanimotoSimilarity(fp, [fp])  # [1.0]

import numpy as np
arr = DataStructs.ConvertToNumpyArray(fp)  # (2048,) int8 for sklearn / PyTorch

# Explain RDKit atom-pair / topological-torsion codes (chematic's own Mol)
import chematic
native = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
code = native.rdkit_atom_code(0)
chematic.explain_rdkit_atom_code(code)  # (symbol, branches, pi_electrons)
path_code = native.rdkit_topological_torsion_path_code([0, 1, 3, 4])
chematic.explain_rdkit_topological_torsion_code(path_code)

# Atom / Bond traversal
for atom in mol.GetAtoms():
    atom.GetSymbol(), atom.GetAtomicNum(), atom.IsInRing()
for bond in mol.GetBonds():
    bond.GetBondType(), bond.GetBondTypeAsDouble(), bond.IsInRing()

# Ring information
ri = mol.GetRingInfo()
ri.NumRings()       # 1
ri.AtomRings()      # tuple of tuples of atom indices
ri.NumAtomRings(0)  # rings containing atom 0

# SDF I/O with SD properties
with Chem.SDWriter("out.sdf") as w:
    mol.SetProp("ID", "aspirin")
    w.write(mol)
for m in Chem.SDMolSupplier("out.sdf"):
    print(m.GetProp("ID"))

# Large seekable SDF: index once, parse records only when requested
from chematic import SdfDataset
dataset = SdfDataset.open("out.sdf")
print(len(dataset), dataset.metadata(0).title)
print(dataset[-1].smiles)
```

Unsupported options raise `NotImplementedError` or `TypeError` — they are never silently ignored.

### Compatibility matrix

| Area | Status | Notes |
|------|--------|-------|
| SMILES I/O | ✅ Supported | `MolFromSmiles` (aromaticity perceived when `sanitize=True`) / `MolToSmiles` |
| SDF I/O | ✅ Supported | `SDMolSupplier` / `SDWriter` + SD properties |
| Mol properties | ✅ Supported | `GetProp(..., default=...)`, `Set`/`Has`/`Clear`Prop, typed getters/setters, `GetPropsAsDict` |
| Mol / Atom / Bond | ✅ Supported | traversal (`GetAtoms`/`GetBonds`/`GetAtomWithIdx`/…) |
| RingInfo | ✅ Supported | SSSR-based; `NumRings`/`AtomRings`/`BondRings`/`NumAtomRings`/`NumBondRings` |
| Substructure | ✅ Supported | SMARTS via chematic; `useChirality` supported; each match is in query-atom order. Compare the list of matches as a set |
| Descriptors | ✅ Supported | MW/HBA/HBD exact, TPSA ±1.0, LogP ±0.5 vs RDKit (differential-tested) |
| Morgan fingerprint | 🟡 Partial | `rdkit_compat.GetMorganFingerprintAsBitVect` keeps chematic's native ECFP/FCFP bit positions for stored fingerprints (RDKit's from 1.4.0). For RDKit bit positions use `Mol.rdkit_ecfp4()` / `Mol.rdkit_ecfp_config()` / `Mol.rdkit_fcfp()`, which match RDKit 2026.09.3 |
| DataStructs | ✅ Supported | `TanimotoSimilarity`/`DiceSimilarity`/`BulkTanimotoSimilarity`/`ConvertToNumpyArray` |
| RWMol / editing | 🟡 Partial | `RWMol` with `AddAtom`/`AddBond`/`RemoveAtom`/`RemoveBond`/`GetMol`; call `GetMol()` before traversal |
| Morgan options | 🟡 Partial | `useFeatures=True` (FCFP) supported; `useBondTypes=False` and `useFeatures` with `useChirality` raise `NotImplementedError` instead of being ignored |

A live differential suite (`tests/test_rdkit_diff.py`, auto-skipped when RDKit is
absent) compares chematic against RDKit across descriptors, ring counts, SMARTS
match counts, SDF round-trips, and Morgan self-similarity, writing an explainable
diff to `validation/results/rdkit_diff.jsonl`.

`chematic.rdkit_compat` is **not a full RDKit clone** — it is a lightweight
RDKit-compatible subset for common 2D cheminformatics workflows. See the full
[RDKit migration guide](https://github.com/kent-tokyo/chematic/blob/main/docs/reference/rdkit-migration.md)
(compatibility matrix, differential-validation results, known divergences, and runnable examples).

## License

MIT OR Apache-2.0

### Persisting a prepared fingerprint index

```python
index = chematic.PreparedFingerprintIndex.from_smiles(smiles, fp="rdkit_ecfp4")
index.save_snapshot("library.cidx")
restored = chematic.PreparedFingerprintIndex.load_snapshot("library.cidx", max_entries=1_000_000)
```

Files saved by 1.3.14 or later cannot be opened by chematic 1.3.13 or earlier;
older files still load. From 1.5.0, only `maccs` and `rdkit_ecfp4` files made by
an earlier release load; rebuild the others.

The snapshot retains valid SMILES, original input positions and rejected
positions, along with the fingerprint profile. Search does not reparse or
refingerprint the stored library after loading. Loading checks the enclosing
file checksum, the embedded index checksum and version, the mapping and caller
limits. `max_metadata_bytes` defaults to 256 MiB and can be set explicitly on
save and load. Metadata is held in memory during serialization; the index is
loaded into memory and sorted indexes are rebuilt, so this is not memory-mapped
storage. The checksum detects corruption, not malicious modification. The file
is replaced atomically after syncing its contents; the directory is not synced.
