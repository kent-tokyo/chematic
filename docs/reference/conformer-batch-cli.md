# Batch conformer generation from the CLI

`chematic conformer-batch` reads a JSON array of SMILES from stdin (or `--input`)
and writes one JSON result per input, in the original order:

```sh
printf '["CCO", "C1CC", "O"]' | \
  chematic conformer-batch --conformers 20 --threads 4 --seed 42 \
    --optimize mmff94-uff-fallback --prune-rms 0.5 > conformers.json
```

Each result has the input `smiles` and `status`. Successful results include
`atom_symbols`, `conformers_angstrom` (coordinates in that atom order), and
per-attempt seeds, outcomes, energy, force-field choice, fallback reason and
pruning disposition. A valid molecule with no retained conformers has status
`no_conformers`; inspect its attempts for failure reasons. Invalid input has
status `error`, a stage and a diagnostic, without preventing other molecules
from being processed. A global input or option error exits nonzero without
writing result JSON.

Explicit hydrogens are added by default; `--no-add-hydrogens` disables this.
`--optimize` accepts `none` (default), `mmff94` (strict bond/angle parameter
coverage), `uff`, or `mmff94-uff-fallback`. Energies from different force fields
are not comparable. `--prune-rms 0` disables duplicate pruning; a positive
threshold uses symmetry-aware RMSD. The same seed gives repeatable results in
the same environment, independent of the worker count. The command caps input
at 16 MiB, 1,000 molecules and 2,000 total attempts; output is capped at 64 MiB.

Symmetry-aware ensemble pruning first attempts to enumerate exact mappings
within 10,000 mappings, 1,000,000 atom-mapping entries, and 1,000,000 VF2
visits. If that search exceeds a limit, a bounded streaming search can still
prune a candidate when it finds a valid mapping below the threshold. The
reported RMSD in this path is a witness, not necessarily the global minimum.
Before each streaming comparison, a fixed-index alignment can independently
prove duplication using the identity mapping. This single alignment is outside
the streaming mapping and visit budgets; it cannot prove uniqueness.
If the streaming search cannot decide within its limits, the molecule fails
explicitly; no truncated search is treated as proof of uniqueness. The
effective mapping limit is reduced for large molecules. Other batch entries
are still processed. The limit avoids accepting an incomplete symmetry search;
it does not bound all embedding, force-field, or legacy RMSD operations. To
run such a molecule with this CLI, `--prune-rms 0` disables pruning. Python and
Rust callers may instead disable symmetry-aware pruning and use fixed-index
RMSD; this can keep symmetry-equivalent structures as separate conformers.

When an earlier comparison exceeds its limit, later retained conformers are
still checked: a valid symmetry mapping to any one of them proves duplication.
If none produces a witness and at least one comparison was incomplete, the
search still fails explicitly. Budgets apply separately to each comparison,
so checking further conformers can increase total runtime.

During the streaming search, partial mappings whose pairwise distance
discrepancy already exceeds a conservative RMSD lower bound are skipped. This
can reduce the search but does not guarantee completion within the limits.
For large or numerically extreme inputs, the distance screen is disabled.

Python callers can explicitly raise the per-comparison streaming-search budget
without changing the pruning rule:

```python
import chematic

per_conformer = chematic.PipelineV2Config.safe(
    force_field="none", stereo_policy="verify_only",
    ring_torsion_policy="diagnostic_only",
)
config = chematic.EnsembleV2Config(
    per_conformer, count=10, base_seed=42,
    max_symmetry_mappings=100_000, max_symmetry_visits=10_000_000,
)
```

The defaults are 10,000 mappings and 1,000,000 visits; accepted ranges are
1–1,000,000 mappings and 1–100,000,000 visits. Larger values can take much
longer and apply to each comparison, not the whole batch. They do not change
the separate memory limits for the cached mapping set. The existing ensemble
timeout is checked between generation attempts and does not impose a deadline
on pruning. Rust provides `SymmetrySearchBudget` and explicit-budget ensemble
and batch functions; existing functions keep their default behavior.

For WebAssembly `embed_ensemble_v2_json` and `embed_smiles_batch_v2_json`,
add `maxSymmetryMappings` and `maxSymmetryVisits` to the existing configuration
object. Omitted or null values retain the same defaults. The limits apply per
comparison, and larger budgets can block the JavaScript thread for longer;
run long searches in a worker when appropriate.

The CLI accepts `--max-symmetry-mappings` and `--max-symmetry-visits`; the
MCP `generate_3d_batch` tool accepts `max_symmetry_mappings` and
`max_symmetry_visits`. Their defaults and accepted ranges are the same as
Python's. Both apply the limits per comparison; neither sets a batch deadline.
