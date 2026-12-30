# Which Python 3D method to use

`Mol` has many 3D generation methods. Start with one of these. All of them
except `generate_3d` expect a molecule with explicit hydrogens
(`mol = mol.add_hydrogens()`), and each optimized conformer reports whether it
converged.

| Task | Method |
|---|---|
| Optimized conformers, RDKit-compatible (ETKDG + MMFF94) | `rdkit_embed_multiple_confs_mmff(n)` (check that `status == 0`) |
| Embedding only, RDKit-compatible | `rdkit_embed()`, `rdkit_embed_multiple_confs(n)` |
| A few distinct low-energy conformers | `compact_conformer_ensemble(max_conformers)` |
| Poses closer to crystal structures | `pose_accuracy_conformers()` |
| A named outcome for every conformer | `etkdg_embed_multiple_confs_mmff_corrected_report(n)` |
| Fixed atom positions | `rdkit_constrained_embed(...)`, `rdkit_embed_with_coord_map(...)` |
| Heavy-atom coordinates (ETKDG, seed 42) | `generate_3d()` |
| Quick rough heavy-atom coordinates; stereo may be wrong | `generate_3d_dreiding()` |

The other `etkdg_*` methods are specialised or experimental. Their docstrings
say what they change.

## Deprecated

| Method | Use instead |
|---|---|
| `conformer_ensemble` | `conformer_ensemble_v2` or `compact_conformer_ensemble` (results differ) |
| `etkdg_embed_multiple_confs_mixed_checked_diagnostics` | `etkdg_embed_multiple_confs_mixed_checked_report` (same conformers and counts, by name) |
| `etkdg_embed_multiple_confs_mixed_checked_with_fallback` | the `conformers` of `etkdg_embed_multiple_confs_mixed_checked_report` |

They still work and emit `DeprecationWarning`.
