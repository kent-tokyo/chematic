# Checked conformer ensembles

Experimental Python methods for generating and MMFF94-minimizing ETKDG
conformers with additional checks are available in v1.2.4 and later. They are
opt-in and do not establish output equivalence to RDKit.

```python
import chematic

mol = chematic.from_smiles("C[C@H](O)F").add_hydrogens()
conformers = mol.etkdg_embed_multiple_confs_mmff_mixed_checked(
    20, random_seed=42, max_mmff_iters=200, repair_mmff_iters=400
)

for status, energy, coordinates in conformers:
    if status == 0:
        print(energy, coordinates)
```

The returned coordinates are in atom order and include the explicit
hydrogens. Each tuple contains the minimization status, MMFF94 energy in
kcal/mol, and coordinates in angstroms. Status zero requires a finite energy
and coordinates and a final MMFF gradient with no component greater than
0.01 kcal/mol/angstrom in magnitude. A nonzero status means the candidate
was not confirmed converged; it can still be returned. Some attempts may
fail or be discarded, so the returned list can be shorter than the requested
count or empty. Invalid options raise `ValueError` in the Python binding.
Force-field setup failures also raise `ValueError` in the checked methods,
with one exception: since 1.2.8, `etkdg_embed_multiple_confs_mmff_corrected`
by default (`mmff_unavailable="coordinates"`) returns the stereo-checked
embedded coordinates when MMFF94 cannot be set up, for example for an atom
MMFF94 cannot type (Co, B, Hg, Zn). Those rows have status `-1` and `nan`
energy, have not undergone MMFF optimization or an independent
geometry-quality screen, and the call emits a `RuntimeWarning` with the
force-field error. This matches RDKit, whose `MMFFOptimizeMolecule` returns
`-1` and leaves the embedded coordinates in place. Pass
`mmff_unavailable="error"` for the previous fail-closed behavior. The Rust
equivalent is `etkdg_embed_multiple_confs_mmff_corrected_with_fallback`,
which returns `CheckedEnsembleDiagnostics`.

`etkdg_embed_multiple_confs_mixed_checked_with_fallback` uses the same
arguments as the mixed checked method and returns `(status, energy,
coordinates, force_field_error)`. When MMFF setup fails, stereo-checked
embedded coordinates are returned with status `-1`, `None` energy and an
error message. Status `-1` with a `None` error instead reports a minimizer
line-search failure. Status `0` and `1` have the same meaning as above and their
error field is `None`. Coordinates returned because MMFF was unavailable have
not undergone MMFF optimization or an independent geometry-quality screen.

`etkdg_embed_multiple_confs_mixed_checked_diagnostics` has the same options
and returns `(conformers, embedded, force_field_error, stereo_violated,
stereo_unevaluable, invalid_coordinates)`. When MMFF setup fails, the last
three values count embedded candidates rejected for each reason; a candidate
with both violated and unevaluable stereo is counted as violated. When MMFF
setup succeeds, the counts classify discarded candidates whose original
embedding failed the declared-stereo or coordinate check after the optimized
geometry also failed that check. An optimized geometry replaced by a safe
original embedding is not counted as discarded. A non-finite fallback energy
is not included in these counts, so they are not necessarily exhaustive. If no
candidate is embedded, the counts are `None`. An empty conformer list with an
`embedded` count greater than zero can therefore be distinguished from a
failure to embed any candidate.

## Conformer outcomes

The integer status follows RDKit, so `1` and `-1` each cover two cases. The
report methods name each case. `etkdg_embed_multiple_confs_mmff_corrected_report`
and `etkdg_embed_multiple_confs_mixed_checked_report` take the same options
as the corrected and mixed checked methods and return the same coordinates,
statuses and energies as a dict:

```python
report = mol.etkdg_embed_multiple_confs_mmff_corrected_report(20, random_seed=42)
for row in report["conformers"]:
    print(row["outcome"], row["status"], row["energy"])
print(report["force_field_error"], report["embedded"])
```

| `outcome` | status | minimized | energy | meaning |
|---|---:|:---:|---|---|
| `converged` | 0 | yes | MMFF94 | Minimum with no final gradient component above 0.01 kcal/mol/angstrom |
| `not_converged` | 1 | yes | MMFF94 | Minimized, but convergence was not confirmed (iteration limit or gradient check) |
| `line_search_failed` | -1 | yes | MMFF94 | The minimizer's line search failed |
| `embedded_retained` | 1 | no | MMFF94 at the embedding | Minimization broke declared stereo, so the stereo-checked embedding is kept |
| `mmff_unavailable` | -1 | no | `None` | MMFF94 could not be set up; the stereo-checked embedding is returned and the energy cannot be evaluated |

Each row also has `coordinates` and `force_field_error`, which is set only for
`mmff_unavailable`. The report-level keys are the diagnostic counts described
above. The report methods never warn or raise because MMFF94 cannot be set up;
`report["force_field_error"]` names the reason. Only `converged` rows are
MMFF94 minima. Unminimized rows have not had an independent geometry-quality
screen. In Rust, `etkdg_embed_multiple_confs_mmff_corrected_report` and
`etkdg_embed_multiple_confs_mixed_checked_report` return
`CheckedEnsembleReport`, whose `outcomes` hold one `CheckedConformerOutcome`
per conformer in `diagnostics.conformers`, with `is_minimized()`,
`has_energy()` and `as_str()`.

## Migrating from 1.2.7

Up to 1.2.7, `etkdg_embed_multiple_confs_mmff_corrected` raised `ValueError`
when MMFF94 could not be set up. From 1.2.8 it returns unminimized rows with
status `-1` and `nan` energy and emits a `RuntimeWarning`. Code that kept every
returned row, or that sorted by energy, can now see such rows. Pick one of:

```python
# 1. Keep the 1.2.7 behavior: raise ValueError.
rows = mol.etkdg_embed_multiple_confs_mmff_corrected(20, mmff_unavailable="error")

# 2. Keep the tuple API and use only converged minima.
minima = [(e, xyz) for status, e, xyz in
          mol.etkdg_embed_multiple_confs_mmff_corrected(20) if status == 0]

# 3. Decide per outcome.
report = mol.etkdg_embed_multiple_confs_mmff_corrected_report(20)
if report["force_field_error"] is not None:
    # Unminimized geometries: use them as starting points, or try another
    # force field.
    starts = [row["coordinates"] for row in report["conformers"]]
else:
    minima = [row for row in report["conformers"] if row["outcome"] == "converged"]
```

`math.isnan(energy)` also identifies these rows in the tuple API, but `nan`
sorts unpredictably; filter before sorting. Treat the `RuntimeWarning` as an
error with `warnings.simplefilter("error", RuntimeWarning)` to find call sites
that depend on the old behavior. Molecules that MMFF94 can type return the same
rows in 1.2.7 and 1.2.8. Since #1375, five- and six-connected P and S (PF₅,
SF₆) are also untyped and take this path.

## Wall-clock limit

For a wall-clock limit around a whole Python call, use the opt-in process
wrapper:

```python
result = chematic.generate_conformers_timed("CB(C)C", 20, timeout_seconds=5.0)
if result["status"] == "completed":
    print(result["conformers"], result["force_field_error"])
```

The wrapper parses the SMILES and adds explicit hydrogens in a fresh Python
process. Its returned coordinates follow that molecule's atom order. A
`timeout` result means the worker was killed and, by default, contains no partial
ensemble; `error` reports an input or calculation exception and
`worker_error` reports a failed worker. A completed result includes the same
diagnostic counts and per-conformer status and optional energy as the
diagnostic API above. The deadline includes process startup; process creation,
scheduling and cleanup can make the observed elapsed time exceed it. This
wrapper needs a Python executable that can import the same chematic package;
the worker checks the package path and reports an error if it differs.

To retain completed attempts when the deadline expires, opt in explicitly:

```python
result = chematic.generate_conformers_timed(
    "CCCCCCCC", 20, timeout_seconds=1.0, return_partial=True
)
print(result["status"], result["attempts_completed"], result["conformers"])
```

This mode runs one checked attempt at a time and checkpoints each completed
attempt in a temporary directory. On timeout, the interrupted attempt is
excluded and `attempts_completed` counts only finished attempts, including
those that produced no accepted conformer. A timeout before the first
checkpoint returns an empty ensemble. Each attempt uses the corrected ETKDG
gradient: this is a different search profile from the mixed batch, so the
same seed and count do not imply the same ensemble. Each completed attempt is
appended to a temporary journal; if termination interrupts a write, its
incomplete final record is ignored. Atom order, individual
conformer statuses and force-field error semantics are unchanged. The
checkpoint has filesystem and serialization overhead; no general speed or
accuracy improvement is implied. Worker errors are reported separately and retain the last complete checkpoint
when one is available. If a complete journal record is malformed, the valid
prefix is retained and `checkpoint_error` identifies the first bad line; later
records are not used. An unreadable checkpoint is also reported as
`checkpoint_error`. In either case the original worker status and error are
preserved. If the first record is malformed, no checkpoint data is returned.

In this mode, `attempt_diagnostics` contains one record per completed attempt,
also on timeout when a checkpoint is available. Each record includes its
attempt number, embedded and returned counts, the force-field error and the
three rejection counts. `conformer_status_counts` distinguishes `converged`,
`unfinished`, `minimizer_failed`, `force_field_unavailable`, and `other`
returned conformers. `unfinished` includes any status 1 result, including a
safe embedded fallback or a failed final gradient check; it does not imply that
the iteration limit alone caused it. Rejection counts may be `None`, and do not
include every possible reason for discarding a candidate. The interrupted
attempt is not a completed diagnostic record; its separately requested preview
may appear in `in_progress`.

For each completed attempt, `unclassified_rejections` is the number of embedded
candidates that were neither returned nor included in the three rejection
counts or the optional `regular_geometry_rejected` count. The top-level field
sums that number over completed attempts. If a
rejection count is unknown and a remaining discarded candidate could belong to
it, the corresponding value is `None`, as is the aggregate. A zero is still
reported when no discarded candidates remain. The number does not identify the
cause: a non-finite fallback energy, for example, can contribute to it.
Impossible candidate totals are reported as a checkpoint error; on timeout or
worker failure, earlier valid records remain available.

Set `conformer_require_regular_geometry=True` to screen each returned conformer
after the ordinary checked-ensemble processing. This applies to both normal
and `return_partial=True` modes, including retained force-field fallback
coordinates. Rows that fail the conservative declared-stereo and tetrahedral
geometry screen are omitted. `regular_geometry_rejected` reports the number of
omitted rows separately from the backend's rejection counters. In partial mode
it appears in each completed `attempt_diagnostics` record and as an aggregate;
an interrupted attempt has not yet been counted. On timeout without partial
results the counter is unavailable. A zero counter does not establish that
any conformer was generated, that all stereo classes were checked, or that the
remaining geometry and force-field energies are physically valid. This screen
can also withhold plausible structures. The option is independent of the
preview screen below and is included in the worker's deadline.

`regular_geometry_rejection_reasons` splits that count into disjoint categories:
`stereo_violated`, `distorted_tetrahedral_geometry`, and `stereo_unevaluable`.
When a rejected conformer has multiple issues, the first applicable category
in that order is used; the categories are counts of conformers, not individual
stereo elements. These counts describe the additional post-processing screen
and do not replace or overlap the backend rejection counters. Coordinates
rejected by this screen are not returned. Invalid coordinates or an inconsistent
diagnostic cause a worker error instead of being guessed into a category.
Per-attempt and aggregate reason counts are retained in partial checkpoints.
When recovering an older checkpoint that records rejections without their
breakdown, the aggregate breakdown is `None` rather than guessed; a zero
rejection count still has a known all-zero breakdown.

```python
result = chematic.generate_conformers_timed(
    "C[C@H](O)F", 10, timeout_seconds=5.0, return_partial=True,
    conformer_require_regular_geometry=True,
)
print(result.get("regular_geometry_rejected"))
```

In partial mode, `regular_geometry_rejected` counts completed attempts only;
zero may mean no attempt completed. If the check itself fails, the worker
reports an error and previously checkpointed attempts remain available.
With partial recovery, checkpoints missing the selected screen's rejection
count are rejected instead of silently treated as zero.

To retain a provisional embedding even when its MMFF optimization is
interrupted, set `return_preview=True` together with `return_partial=True`.
On timeout or worker failure, `result.get("in_progress")` may contain an
`attempt` number and `coordinates`. These coordinates passed the library's
declared-stereo check but have not completed MMFF optimization; they have no
energy or convergence status and are not added to `conformers`. Unevaluable
or violated declared stereo is not published as a preview. This check does
not cover every possible stereochemical specification or establish general
geometric quality. The `in_progress.geometry` object reports `bond_count`,
`worst_bond_length` in Å, `bond_violation_rate_50pct`, and
`gross_clash_count`. Bond references are approximate covalent-radius estimates;
the violation rate counts bonds whose lengths differ from those estimates by
more than 50%. Gross clashes count non-bonded atom pairs below 1.2 Å,
including hydrogens, 1–3 pairs and interfragment pairs. For a molecule with
no bonds, worst length and violation rate are `None`. These indicators are
not a pass/fail gate and may miss or flag structures differently from other
geometry screens, especially for unusual elements or bonding. If diagnostic
calculation fails, `geometry` is `None` and `geometry_error` describes the
failure; the stereo-checked preview remains available. The optimizer reuses
the embedded coordinates rather than embedding again. This mode also prepares
distance bounds and torsion knowledge once per worker and reuses them across
attempts; preparation is included in the deadline. Completed attempts replace
their provisional record.

Set `preview_require_regular_geometry=True` together with `return_preview=True`
and `return_partial=True` to also require the conservative tetrahedral geometry
screen before publishing a preview. A retained preview then includes
`stereo_screen: "regular_geometry"` in `in_progress`. A preview may be absent
because embedding failed, the stereo/geometry check did not pass, or the worker
was interrupted before its checkpoint was written; absence does not identify
which occurred. The screen can withhold plausible structures and does not prove
chemical validity. See [3D stereo diagnostics](stereo-3d-diagnostics.md) for
its limits. This option affects previews only; use
`conformer_require_regular_geometry=True` separately for completed conformers.

The mixed method divides the requested attempts between the compatibility
and corrected ETKDG torsion gradients, using the first half for compatibility
and the remainder for corrected. The two modes share the same attempt seed
schedule and MMFF94 minimization. For a compatibility-gradient ensemble
without that split, use
`mol.etkdg_embed_multiple_confs_mmff_compatible_checked(...)` with the same
arguments. Both methods apply the source's declared-stereo checks. If a
minimized structure fails a check, the implementation can retain the original
embedded structure with a nonzero status, or omit the candidate. These checks
do not establish correctness for every possible stereochemical specification.
For square-planar declarations, the separate [angle diagnostic](square-planar-geometry.md)
measures available ligand angles without changing this acceptance policy.
The verifier also supports a [limited neutral selenium class](neutral-selenium-stereo.md).

`repair_mmff_iters` defaults to zero. A positive value allows that many extra
MMFF iterations when attempting to repair a near-linear three-coordinate
nitrogen or neutral aromatic carbon with two aromatic and one single bond.
For aromatic carbon, the displacement direction follows the third ligand;
if all three ligands are nearly collinear, no stable direction is chosen and
the original result is retained. A repair is retained only if its checks pass. The example uses 400
to match the ongoing evaluation, not as a universally optimal setting.
The [evaluation protocol](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-platinum-holdout-protocol.md)
and [macrocycle evaluation](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-macrocycle-pdb-evaluation.md)
record the tested candidates, datasets, screens and results. The 0.2-second
acceptance deadline used in timed evaluations does not interrupt an attempt.

## Compact conformer ensembles

`compact_conformer_ensemble` (Rust `chematic_3d::rdkit_embed`), Python
`mol.compact_conformer_ensemble(max_conformers=10, *, candidates=50,
rms_threshold=1.0, random_seed=42, max_iters=500, energy_window=None)` and
WASM `mol.compact_conformer_ensemble_json(max_conformers, candidates,
rms_threshold, random_seed, max_iters)` return a small set of distinct,
low-energy conformers for downstream scoring (docking, shape or pharmacophore
screens). Call them on a molecule with explicit hydrogens.

1. Embed `candidates` conformers with `rdkit_embed_multiple_confs` (RDKit
   ETKDGv3; same seeds and coordinates as RDKit `EmbedMultipleConfs`).
2. Minimize every candidate with RDKit-compatible MMFF94, or UFF when MMFF94
   cannot type the molecule (`force_field` says which). If UFF also lacks
   parameters for any atom, return an error instead of an incomplete energy.
   If no candidate embeds, no field is prepared and `force_field` is
   `"NOT_EVALUATED"` (WASM: `forceField`).
   This replaces the earlier `"MMFF94"` value for an empty ensemble.
3. Visit converged candidates by increasing energy, then unconverged ones,
   optionally dropping those more than `energy_window` kcal/mol above the
   lowest converged energy. Keep a candidate only when its symmetry-aware
   heavy-atom RMSD to every kept conformer is at least `rms_threshold` (the
   `pruneRmsThresh` test); stop at `max_conformers`.

Each returned conformer carries its coordinates, energy, convergence flag and
`candidate_index` (position in the embedded ensemble). Unlike RDKit's
`pruneRmsThresh`, pruning happens after minimization and in energy order, so
the first conformers are the most stable distinct minima. That costs one
minimization per candidate.

In a comparison on 298 recently released PDB ligands (chemical components first
released on or after 2026-06-01; an exposure screen found two of their graphs in
earlier development sets), the default settings put a conformer within 1 Å heavy-atom RMSD of
the crystal pose in the returned set for 201 ligands; RDKit 2026.09.3's first
10 ETKDGv3 conformers after MMFF94 reached 182, its 10 lowest-energy of 50
reached 161 and its prune-while-embedding recipe (1.0 Å, then the 10 lowest
energies) reached 186. The threshold was chosen on a separate development set.
See the [record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-06-3d-pdb-recent/README.md). Stereo
is not re-checked after minimization; use the checked ensembles above when
every geometry must keep declared stereo. A low energy does not promise an
experimental pose.

### Recommended for pose accuracy

When the goal is to get close to an experimental (crystal) pose, use the
compact ensemble with MMFF94's distance-dependent dielectric:

```python
mol = chematic.from_smiles(smiles).add_hydrogens()
result = mol.pose_accuracy_conformers()  # preset
# the same as:
result = mol.compact_conformer_ensemble(10, dielectric="distance")
```

Rust: `chematic_3d::rdkit_embed::pose_accuracy_conformer_ensemble(&mh, 42)`
(or `compact_conformer_ensemble_with_dielectric` with
`CompactDielectric::Distance(4.0)`). JavaScript:
`mh.pose_accuracy_conformers_json(42)`. This is an opt-in recipe; the defaults
stay RDKit-compatible. In the pre-registered
[PDB holdout v7](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-16-3d-pdb-holdout-v7/judge.md)
(PDB ligands released 2016-01..06, three seeds, 897 scored cases), the share
of cases with a conformer within 1 Å heavy-atom RMSD of the crystal pose was:

| Recipe | top 1 | top 5 | top 10 |
|---|---:|---:|---:|
| chematic, this recipe | 353 (39.4%) | 573 (63.9%) | 612 (68.2%) |
| chematic `rdkit_embed_multiple_confs` (ETKDGv3) | 324 (36.1%) | 483 (53.8%) | 546 (60.9%) |
| RDKit 2026.09.3 ETKDGv3 + MMFF94 (default) | 346 (38.6%) | 483 (53.8%) | 547 (61.0%) |
| RDKit: minimize 50, keep 10 distinct (constant dielectric) | 345 (38.5%) | 554 (61.8%) | 608 (67.8%) |
| RDKit same recipe (distance dielectric) | 353 (39.4%) | 573 (63.9%) | 612 (68.2%) |

The recipe ties RDKit run the same way (same conformers, bit for bit on
Linux and Windows); its lead is over RDKit's default recipes. It costs one
MMFF94 minimization per candidate (50 by default).
