# Force-field restraints and fixed points

Prepared MMFF94, MMFF94s and UFF fields accept the restraints that RDKit adds
to a `ForceField` object. The Python methods take RDKit's arguments in the
same order, so a call such as `ff.MMFFAddTorsionConstraint(...)` becomes
`field.add_torsion_constraint(...)`:

```python
import chematic

mol = chematic.from_smiles("CC(=O)Nc1ccc(O)cc1").add_hydrogens()
field = mol.mmff_force_field(mol.rdkit_embed(random_seed=7))  # or uff_force_field
field.add_fixed_point(2)                                         # AddFixedPoint
field.add_distance_constraint(0, 7, False, 6.0, 6.5, 50.0)       # idx1, idx2, relative, min, max, k
field.add_angle_constraint(0, 1, 3, False, 100.0, 105.0, 2.0)
field.add_torsion_constraint(0, 1, 3, 4, False, 170.0, 190.0, 0.5)
field.add_position_constraint(8, 0.1, 20.0)                      # idx, max_displ, k
status, energy = field.minimize_(max_iters=2000)
coords = field.positions
```

| RDKit | chematic | Energy outside the bounds |
|---|---|---|
| `AddFixedPoint(i)` | `add_fixed_point(i)` | none; the atom's gradient is zeroed, so it does not move |
| `MMFFAddDistanceConstraint` / `UFFAddDistanceConstraint` | `add_distance_constraint` | `0.5 k (d - bound)²`, Å |
| `MMFFAddAngleConstraint` / `UFFAddAngleConstraint` | `add_angle_constraint` | `k (θ - bound)²`, degrees, bounds within 0–180 |
| `MMFFAddTorsionConstraint` / `UFFAddTorsionConstraint` | `add_torsion_constraint` | `k (φ - bound)²`, degrees; bounds are normalized to −180–180, so `170..190` wraps through 180 |
| `MMFFAddPositionConstraint` / `UFFAddPositionConstraint` | `add_position_constraint` | `0.5 k (displacement - max_displ)²`, Å |

With `relative=True`, both bounds are offsets from the current distance, angle
or dihedral of `field.positions` (distances are clamped at zero, as in RDKit).
Restraints apply to `energy()`, `gradient()`, `minimize_()` and
`minimize_with_timeout_()` until `clear_restraints()`. `restraint_counts()`
reports how many of each kind are present, and `fixed_points` lists the fixed
atoms.

chematic refuses what RDKit would accept but cannot evaluate meaningfully: an
atom index out of range raises `IndexError`, and a repeated atom within one
restraint, `max < min`, an angle bound outside 0–180, a negative
`max_displ`, or a non-finite bound or force constant raise `ValueError`.

Rust callers use `RdkitMmffField::restraints_mut()` or
`RdkitUffField::restraints_mut()`, which return a
`chematic_ff::rdkit_restraints::ForceFieldRestraints`. Its `add_*` methods
take the reference coordinates as a flat `3 * n` slice for the relative and
position variants.

## Validation

`crates/chematic-py/tests/test_force_field_restraints.py` builds the same
MMFF94 and UFF fields in chematic and RDKit 2026.09.2, adds two distance, two
angle, two torsion (one wrapping through 180°) and one position restraint
plus a fixed point, and compares energy and every gradient component before
minimization (relative tolerance 1e-9 and 1e-7), the minimization status, the
final energy and every coordinate after `Minimize(maxIts=2000)` (within
1e-4 Å). The fixed atom does not move. The Rust tests
`restrained_mmff_matches_rdkit_constraint_contribs` and
`restrained_uff_matches_rdkit_constraint_contribs` pin the RDKit energies for
the same set without needing RDKit at test time.

This is one molecule and one restraint set, checked on Linux x86-64. It shows
that the formulas and the minimizer integration agree with RDKit; it is not a
survey of restrained conformer quality.
