# Core-constrained embedding

To build 3D conformers that keep a known core (a scaffold from a crystal
structure, a docked fragment or a series' common substructure), give the
core's coordinates as a map from atom index to position. These methods follow
RDKit 2026.09.2's `coordMap` argument and `AllChem.ConstrainedEmbed`:

```python
import chematic

mol = chematic.from_smiles("c1ccccc1C(=O)NCC").add_hydrogens()
core = {i: xyz for i, xyz in enumerate(template_coords[:9])}  # atom index -> (x, y, z)

coords = mol.rdkit_embed_with_coord_map(core, random_seed=42)      # EmbedMolecule(coordMap=...)
confs = mol.rdkit_embed_multiple_confs_with_coord_map(10, core)    # EmbedMultipleConfs(coordMap=...)
coords, rms = mol.rdkit_constrained_embed(core)                    # AllChem.ConstrainedEmbed
```

Atom indices are this molecule's (RDKit `AddHs` order for a molecule from
`add_hydrogens`). A substructure match gives them, as in `ConstrainedEmbed`,
which matches the core with `GetSubstructMatch`.

| RDKit | chematic | What happens |
|---|---|---|
| `EmbedMolecule(mh, coordMap=m, randomSeed=s)` | `rdkit_embed_with_coord_map(m, random_seed=s)` | ETKDGv3 in which every pair of mapped atoms keeps its distance from the map. The result is **not** moved onto the map. |
| `EmbedMultipleConfs(mh, n, coordMap=m, ...)` | `rdkit_embed_multiple_confs_with_coord_map(n, m, ...)` | The same for an ensemble; failed attempts are omitted. |
| `AllChem.ConstrainedEmbed(mh, core, useTethers, randomseed=2342)` | `rdkit_constrained_embed(m, use_tethers=..., random_seed=2342)` | Embed with the map, superimpose the mapped atoms on their targets, clean up with UFF, superimpose again. Returns `(coords, rms)`, where `rms` is RDKit's `EmbedRMS`. |

`rdkit_constrained_embed` requires UFF parameters for every atom. When any
are missing it raises `ValueError` (Rust: `RdkitEmbedError::Unsupported`)
instead of returning a geometry optimized with a partial UFF field. Check
`mol.rdkit_uff_has_all_params()` before calling it if the input may contain
unsupported atom types. This is a deliberate difference from permissive UFF
construction and changes the outcome for inputs that previously returned a
partially optimized geometry. The coordinate-map-only embedding methods above
do not perform UFF cleanup and are not subject to this requirement.

How the map is used, as in RDKit:

- Mapped pairs get lower = upper bound = their map distance before triangle
  smoothing, which then tolerates 0.05 Å of inconsistency.
- Mapped atoms skip the tetrahedral-centre check, and a double bond whose two
  stereo-controlling atoms are both mapped skips the E/Z check: the map's
  coordinates decide those.
- No torsion-preference term is added when all four atoms are mapped, and
  in the ETKDG minimization mapped pairs are held at their current distance
  (±0.01 Å, k = 100).
- `ConstrainedEmbed` with tethers pulls each mapped atom to its target with a
  k = 100 harmonic term (RDKit's fixed extra point with a zero-length
  distance constraint; here a position restraint, see
  [force-field restraints](force-field-restraints.md)) and minimizes with
  `forceTol` 1e-3. Without tethers, mapped pairs are held at their distances
  (k = 100, `forceTol` 1e-4). Each clean-up is at most five 200-iteration
  minimizations with UFF (`vdwThresh` 10).

Differences from RDKit:

- A molecule with several fragments raises `ValueError`. RDKit logs a warning
  and ignores the map.
- `useRandomCoords=True` (where RDKit also fixes the mapped atoms during the
  first minimization) is not offered.
- The core does not come out exactly at its map distances in either toolkit:
  ETKDG's other terms leave a residual (0.01–0.08 Å on the recorded cases).

On 12 molecule–core pairs the residual core-distance error and the
`ConstrainedEmbed` RMS agree with RDKit 2026.09.2; raw coordinates agree where
plain ETKDG does and otherwise drift apart, as described in the
[record](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-30-coord-map-embed.md).

Rust: `chematic_3d::rdkit_embed::{rdkit_embed_molecule_with_coord_map,
rdkit_embed_multiple_confs_with_coord_map, rdkit_constrained_embed}` take the
map as `&[(usize, [f64; 3])]`.
