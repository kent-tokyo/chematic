# 3D conformers vs RDKit on an unscored PDB ligand set (2026-12-07)

Run of the [pre-registered protocol](PROTOCOL.md) (workflow run
[47764074025](https://github.com/kent-tokyo/chematic/actions/runs/47764074025),
Linux x86-64 GitHub runner, chematic built from main `6b9fb123`+workflow
changes, RDKit 2026.9.3). Arms, seed 42, 50 conformers and the 300 s limit are
as registered; the second run only added the results-collection job after the
first run (47757144309, same dataset query) produced no retrievable summary.

Data: [`pdb-recent-ligands-2026h2-v2.sdf`](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.sdf)
([manifest](../../validation/benchmark_corpora/pdb-recent-ligands-2026h2-v2.manifest.json)):
300 components kept from 1,468 candidates (300 of the v1 set excluded; 397
had no usable entry, 27 failed the prefilter, 21 atom-count mismatches).
Per-ligand rows: [`rows.json.gz`](rows.json.gz). Full tables: [`summary.md`](summary.md).
The exposure screen against earlier development sets has not been run on this
set yet; treat it as recent, not guaranteed unseen.

## Stated expectations vs results

| Expectation | Result |
|---|---|
| Default `chematic` equals `rdkit-v3` within noise | Met: 298 of 298 scored ligands within 0.01 Å of RDKit's best-of-all RMSD; identical ≤ 1 Å counts (240 at best-of-50 optimized) |
| `chematic-compact10` reaches ≤ 1 Å at best-of-10 on at least as many ligands as `rdkit-v3-prune10` | Met: 204 vs 191 ligands (≤ 2 Å: 292 vs 290), 164 vs 152 short ensembles, median 8 conformers kept in both |
| No chematic arm times out where `rdkit-v3` finishes | Met: no timeouts in any arm; every arm hit the same 2 force-field-unsupported ligands (`chematic-quality10` reports them as `error`) |

Not in the registered expectations but visible: at best-of-1 optimized
`rdkit-v3-prune10` reaches ≤ 1 Å on 92 ligands against 87 for
`chematic-compact10`, and at best-of-50 the pruned arms cover fewer ligands
than the unpruned ones (191–204 vs 240) because they return few conformers.
Median embed time per molecule is 0.60 s (chematic) vs 0.67 s (RDKit);
default optimization 0.76 s vs 1.03 s.

This is one set of 300 ligands on one host and one seed; it shows parity with
RDKit's default and a compact-ensemble advantage, not a general superiority
claim.
