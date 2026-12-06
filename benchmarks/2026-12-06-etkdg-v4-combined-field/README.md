# Experimental combined ETKDGv4 component minimization

The experimental combined field adds independently prepared distance/chiral,
planarity and Gaussian torsion energies and gradients, and can minimize them
with the existing RDKit-style BFGS. In 4D, planarity and torsions use only xyz.
The selected base gradient mode does not change Gaussian interpolation or the
near-singular clamps in the underlying fields. Invalid evaluation or line-search
failure leaves the supplied coordinates untouched; status 1 reports an iteration
limit, not convergence.

A smoke test starts from chematic's seed-42 initial distance-geometry embedding
for three achiral, explicit-hydrogen molecules. It builds topology bounds,
basic improper terms and Gaussian torsion terms, omitting forced torsions and
chiral terms, then minimizes the combined field in 3D. All three return BFGS
status 0 and decrease the field's energy on macOS arm64:

| SMILES | Initial energy | Final energy |
| --- | ---: | ---: |
| `CCCCO` | 112.987 | 2.925 |
| `CC(=O)NCC` | 117.713 | 5.754 |
| `c1ccccc1CC` | 16359.503 | -490.317 |

These are internal objective values, not physical energies or a quality metric.
There is no comparison to an RDKit all-in-one trajectory. In particular the
original smoke run did not include linear-angle terms. A later change adds
those terms; the field still does not implement complete molecular parameter
preparation, stereo acceptance, the all-in-one embedding procedure, or a public
molecule-level embedding preset. No claim of improved conformer quality, stereo
retention, or cross-platform parity follows from these smoke cases.

Run `cargo test -p chematic-3d --lib rdkit_embed::aio_combined_field -- --nocapture`.
The tests also check additive component mapping in 3D/4D, reject mismatched
dimensions, and verify failed input does not mutate coordinates.
