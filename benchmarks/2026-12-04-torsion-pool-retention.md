# Retaining the smaller torsion search when enlarging the pool

`candidate_confs=40` previously ran the 40-candidate search alone. Its seed batches and optional fourth batch differ from those for `candidate_confs=20`, so a larger pool is not necessarily a superset. On two fixed molecules, the returned minimum became higher by 0.0713 and 1.7054 kcal/mol, respectively. The change runs both searches for an enlarged pool and selects from their union; the smaller search's lowest finite energy is retained. An exact match in coordinates, status and energy occupies one slot across the two searches. This is not a guarantee about conformational diversity or, when the output limit is one, retaining the best converged candidate separately from an unfinished lower-energy candidate. With equal pool and output sizes, only the original search runs.

The [baseline](2026-12-04-torsion-pool-retention/baseline.json) and [candidate](2026-12-04-torsion-pool-retention/candidate.json) runs used macOS arm64, CPython 3.12.13, RDKit 2026.9.3 and one Rayon thread. The 13 molecules consist of the previously used 12-molecule ChEMBL hash12–23 benchmark plus `chembl_tier_b_0022`, the case with the existing macOS test failure. This is development data, not a sealed holdout. Each run requested 20 outputs, seed 42, 200 MMFF steps, and pool sizes 20 and 40; each timed arm ran three times. For the lowest finite-energy result, the script compares MMFF energy at the same coordinates with RDKit and checks RDKit CIP labels for specified atom and double-bond stereo.

All 13 inputs completed. Before the change, pool 40 had a higher minimum than pool 20 by more than 1e-6 kcal/mol on 2/13, a lower minimum on 1/13, and was within tolerance on 10/13. After the change, pool 40 retained the pool-20 minimum or lower on all 13; it improved on pool 20 for the same one molecule. All 13 selected minima were converged. For the candidate's selected pool-40 minima, RDKit's same-coordinate MMFF energies differed by at most 5.69e-14 kcal/mol; all eight specified CIP labels matched, with no checked inversion or unassignment. Unspecified stereo, other stereo types, conformer diversity and physical or experimental quality were not measured.

The median across molecules of each candidate/previous pool-40 median time ratio was 1.40 (range 1.21–1.82). These are three serial measurements per molecule, run baseline first and candidate second, and are not a general speed guarantee. Enlarged pools now incur the work of both searches; results at equal pool and output sizes retain the original path. The baseline source wheel SHA-256 is `3e26a3ff20d0cbe78114bdd43b6b8d63a26545c55527f5b05eb2f96b8ca2827a`; the candidate source wheel is `8e5ff68e9397edbd20372c91fa931d7ded3c603738de8480d3c227235541fedf`. Both locally built wheels report version 1.2.13 and are not published wheels. Reproduce with RDKit and NumPy available:

```sh
RAYON_NUM_THREADS=1 python scripts/benchmarks/torsion_pool_retention.py --output cases.json --repeat 3
```

## Existing torsion threshold case

On this host, the historical two-pass implementation at `56f979c97` and the parent of #1472 (`e677c1d88`) returned -52.7297597427 → -54.5353532229 kcal/mol for the test's 20-output search. The #1472 merge `bedc7b4a4` and current base `b9dddb4d6` returned -52.5488816858 → -53.6184876558; consequently the existing macOS assertion of at least 1.2 kcal/mol improvement fails. Each revision was run in an isolated checkout on the same host. The historical revision used a locally resolved later dependency lock because its original `cc` version was unavailable offline, so this is a source-revision experiment, not an exact historical build reproduction. #1472 changed multiple ETKDG components; the responsible individual change is not isolated.

[Historical coordinates](2026-12-04-torsion-pool-retention/historical.json) independently score with the current chematic and RDKit 2026.9.3 MMFF fields at -54.5353532229 kcal/mol, with RDKit maximum gradient component approximately 1.13e-4 kcal/mol/Å. In the current wheel, explicitly requesting a 40-candidate pool improves the test case to -54.0057792763, but the default 20-candidate search and its existing test failure remain unchanged. This change does not claim to recover the historical minimum or establish general 3D superiority.

## Component isolation on macOS arm64

To isolate the existing default-pool threshold failure, three separate source experiments replaced one component of commit `1bf135fd7` with its contents from `e677c1d88`, leaving the other components at the current revision. Each ran the existing `torsion_search_recovers_lower_converged_minimum` Rust test with the same seed and 20 requested candidates. These are development experiments on one molecule; every experiment still failed its existing 1.2 kcal/mol assertion.

| Component temporarily replaced | Baseline energy | Energy after torsion search |
| --- | ---: | ---: |
| None | -52.5488816858 | -53.6184876558 |
| `bounds.rs` and `bounds/bounds_14.rs` | -52.5488816858 | -53.6184876558 |
| `embed.rs` | -52.5488816858 | -53.6184876558 |
| `etk.rs` | -53.1440257690 | -54.1149491301 |

The older `etk.rs` changes this molecule's result in the current source context, whereas the other two substitutions did not. The older file includes the known incorrect sixth-order torsion-gradient term fixed in RDKit 2026.09.2; restoring it is not a valid compatibility or physical-quality fix. This experiment does not establish which individual line caused the change, nor whether combinations of changes interact. All substitutions were reverted after measurement. Reproduce a substitution in an isolated worktree with `git show e677c1d88:<path> > <path>`, then run `CARGO_INCREMENTAL=0 cargo test -p chematic-3d --lib torsion_search_recovers_lower_converged_minimum -- --nocapture` and restore the files afterwards.
