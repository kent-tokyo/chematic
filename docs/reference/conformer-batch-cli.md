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

Symmetry-aware ensemble pruning fails explicitly for a molecule when an exact
search exceeds 10,000 mappings, 1,000,000 atom-mapping entries, or 1,000,000
VF2 visits. The effective mapping limit is reduced for large molecules, and the
search may hold one additional mapping to detect truncation. Other batch entries
are still processed. The limit avoids accepting an incomplete symmetry search;
it does not bound all embedding, force-field, or legacy RMSD operations. To
run such a molecule with this CLI, `--prune-rms 0` disables pruning. Python and
Rust callers may instead disable symmetry-aware pruning and use fixed-index
RMSD; this can keep symmetry-equivalent structures as separate conformers.
