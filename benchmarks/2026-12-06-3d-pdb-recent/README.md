# 3D conformers vs RDKit on recently released PDB ligands (2026-12-06)

Question: on ligands released in the PDB after the development sets were
assembled, how close do chematic's conformers come to experimental poses compared
with RDKit 2026.09.3, and how fast?

## Data

[`pdb-recent-ligands-2026h2-v1.sdf`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf)
([manifest](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.manifest.json)),
built by [`fetch_pdb_recent_ligands.py`](../../scripts/benchmarks/fetch_pdb_recent_ligands.py)
on 2026-12-05: 300 PDB chemical components first released on or after
2026-06-01 (1,768 found), each from its best-resolution X-ray entry
(≤ 2.0 Å), organic elements only, 8–80 heavy atoms (median 22), bond orders
from the CCD. Components were visited in a fixed hash order; instances whose
atoms did not match the CCD graph were skipped. A later graph exposure screen
([`2026-12-06-sdf-exposure-screen`](../2026-12-06-sdf-exposure-screen/README.md))
found one exact and one normalized graph match to earlier development sets among
the 300, so the set is recent rather than strictly unseen. Platinum and PoseBusters are
already exposed in this repository, so they could not serve here.

The fetcher used for this historical set inspected only the first 50 search
hits for each component before ordering by resolution. Consequently, the
selected structure is the best available among those inspected, subject to
the later graph checks, and is not guaranteed to be the best among all PDB
hits. The fetcher now requests metadata for every hit in batches; this fix
does not change the historical SDF or the results below.

Each molecule is embedded from its SMILES alone; the crystal pose is used only
for scoring (symmetry-aware heavy-atom RMSD, `rdMolAlign.GetBestRMS`).

## Arms

Seed 42, one thread, MMFF94 500 iterations (UFF where MMFF94 cannot type).

| Arm | What |
|---|---|
| `rdkit-v3` | RDKit `EmbedMultipleConfs(50, ETKDGv3())` + MMFF94 |
| `rdkit-v4` | same with RDKit `ETKDGv4()` |
| `rdkit-v3-prune10` | RDKit recipe: ETKDGv3 with `pruneRmsThresh=1.0` while embedding, MMFF94, keep the 10 lowest energies |
| `chematic` | `rdkit_embed_multiple_confs(50)` + `rdkit_mmff_optimize` |
| `chematic-v4` | experimental all-in-one ETKDGv4 (`etkdg_v4_aio_embed_seeds`, #1594), 50 seeds + MMFF94 |
| `chematic-quality10` | existing quality profile `etkdg_embed_multiple_confs_mmff_best_gradient(10, diversity_rmsd=1.0)` |
| `chematic-compact10` | new `compact_conformer_ensemble(10, candidates=50)` |

Raw per-molecule results: [`rows.json.gz`](rows.json.gz); full table:
[`summary.md`](summary.md) ([JSON](summary.json)). Produced by
[`bench_3d_pdb_recent.py`](../../scripts/benchmarks/bench_3d_pdb_recent.py) and
[`summarize_3d_pdb_recent.py`](../../scripts/benchmarks/summarize_3d_pdb_recent.py)
in the [`pdb-recent-3d`](../../.github/workflows/pdb-recent-3d.yml) workflow
on a GitHub-hosted Linux x86-64 runner (4 vCPU, four molecules at a time).

## Findings

Counts are ligands (of 298 scored in every arm) with at least one conformer
within 1 Å heavy-atom RMSD of the crystal pose, after MMFF94.

| Arm | Conformers returned | First 1 | First 5 | First 10 | All | Time / molecule, median |
|---|---:|---:|---:|---:|---:|---:|
| `rdkit-v3` | 50 | 80 | 152 | 182 | 233 | 1.88 s |
| `rdkit-v4` | 50 | 68 | 138 | 170 | 232 | 1.85 s |
| `rdkit-v3-prune10` | ≤ 10 | 88 | 164 | 186 | 186 | 0.94 s |
| `chematic` | 50 | 80 | 152 | 182 | 233 | 1.47 s |
| `chematic-v4` | 50 | 69 | 160 | 183 | 233 | 1.77 s |
| `chematic-quality10` | 10 | 81 | 165 | 185 | 185 | 0.79 s |
| **`chematic-compact10`** | ≤ 10 | 87 | **180** | **201** | 201 | 1.43 s |

1. **ETKDGv3 pose-recovery counts matched in this run.** Best RMSD agreed
   within 0.01 Å on 297 of 297 paired molecules. This does not establish
   coordinate identity. chematic's embed plus
   MMFF94 took 1.47 s per molecule against RDKit's 1.88 s (MMFF94 0.78 vs
   1.10 s).
2. **ETKDGv4 does not beat ETKDGv3 on this set,** in RDKit or in chematic's
   experimental port: first conformer 68–69 vs 80, all 50 within one or two
   ligands. chematic's v4 matches RDKit's v4 (paired best RMSD: 53 better,
   47 worse by > 0.1 Å, 143 within 0.01 Å).
3. **Compact returned more near-pose ligands than the two recorded RDKit recipes at a fixed output size.** From 50 requested
   candidates, ranking minima by energy and pruning at 1.0 Å after
   minimization gives a near-crystal pose in the first 5 for 180 ligands
   (RDKit's first 5: 152; its prune-while-embedding recipe: 164) and in the
   10 returned for 201 (182; 186). It is faster than RDKit's
   embed-50-and-minimize flow on the same runner but slower than RDKit's
   prune-while-embedding recipe, which minimizes only the survivors. These
   historical results do not compare both libraries using post-minimization
   pruning; see the separately recorded comparison below. Identical seeds do
   not establish identical candidate coordinates.
4. **No selection reaches a full ensemble.** All 50 MMFF94 conformers hold a
   near pose for 233 ligands; reduce to 10 only when downstream cost matters.
5. The lowest-energy conformer alone is within 1 Å for 87–88 ligands in
   every arm: MMFF94 energy is a weak pose ranker.

Two ligands (boron and selenium) have no MMFF94 types; the quality profile
raises for them and the other arms use UFF.

## Caveats

- One seed, one host. Timings are per molecule with four molecules running
  concurrently on the runner; compare arms within this record only.
- "Within 1 Å of the crystal pose" says a pose was sampled, not that a method
  could pick it without the reference.
- The 1.0 Å threshold and energy ordering were chosen on RDKit's `cdk2.sdf`
  and `bzr.sdf` before this set was scored. This set is now exposed; tune
  further thresholds on new data.

## Post-minimization RDKit comparison

The benchmark also offers an opt-in `rdkit-v3-postmin10` arm. It embeds the
same requested number of unpruned ETKDGv3 candidates, minimizes all of them,
sorts finite energies with converged candidates first, then greedily selects
up to ten by symmetry-aware heavy-atom RMSD at 1 Å. Selection time is included
in `opt_s`. RDKit uses up to 1,000 matches and symmetrizes conjugated terminal
groups. Match enumeration and numerical alignment can still differ from
chematic. This arm is not in the historical results above.

An exposed-set [300-ligand published-wheel run](published-macos-300/README.md)
records 199 versus 195 inputs within 1 Å (RDKit versus compact, seed 42).
RDKit returned one additional selenium-containing ensemble despite its own
UFF parameter check reporting missing parameters; it must not be treated as a
fully parameterized result. The recorded runner did not refuse this case;
the current runner reports `force_field_unsupported` instead.

For example, run `--arms rdkit-v3-postmin10,chematic-compact10 --confs 50
--jobs 1 --seed 42`. Repeat with other `--seed` values and summarize each seed
separately. The summarizer rejects shards with different seeds or candidate
counts. It records median and p95 combined generation/optimization/selection
time for molecules successful in every selected arm, alongside the outcome
counts. It does not count failures as successful poses. Record machine, package
versions, and the distinction between source and published artifacts separately.
The original PDB set has been exposed to development and is a regression set,
not an independent holdout. Time-budget-matched tests, stereo inversion, and
force-field failure classification remain separate work.

The compact and quality APIs return optimized coordinates only. New results
mark their pre-optimization RMSD as unavailable. Earlier output files copied
the optimized coordinates into the embedded field for those arms, so their
embedded-stage rows must not be interpreted as pre-optimization measurements.
