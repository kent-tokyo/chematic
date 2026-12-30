# Lean 4 proofs and differential tests for 3D geometry

Status: **experimental**, fourth project after [kekule](../kekule/README.md),
[graph](../graph/README.md) and [fp](../fp/README.md). Not part of the
workspace, not a required CI check, not shipped in any package. Same model:
proofs about a Lean reference model, plus a Rust harness whose results Lean
judges.

Lean core has no real numbers, so every statement here is over exact
rationals (`Rat`). Rust computes in `f64`. The two are kept apart: the
theorems are exact, and the checker compares Rust's floating-point output
with the exact model under a tolerance stated for each check. Nothing here
claims that the Rust code is proved, or bounds its rounding error.

## What is proved (Lean, about the model)

### Rigid superposition (`crates/chematic-3d/src/align.rs`, `Geom/Rigid.lean`)

| Theorem | Statement |
| --- | --- |
| `fits_invariant` | Moving the mobile set by one proper rigid motion and the reference set by another does not change which sums of squared deviations a proper superposition can attain. So the optimal RMSD does not depend on the input poses. |
| `translate_bound` | For a fixed rotation, no translation gives less than `n·Σ|dᵢ|² − |Σdᵢ|²` (over `n`). |
| `translate_attained` | The centroid shift attains it. |
| `ssd_motion`, `nsq_app` | Supporting steps: a common proper motion keeps the deviation sum, and orthogonal matrices keep lengths. |

### Distance-geometry bound smoothing (`rdkit_embed/dg.rs`, `Geom/Smooth.lean`)

`triangle_smooth_bounds` is modelled line by line: the Floyd-style loop over
`k, i, j`, both bound updates, the tolerance relaxation of a crossed pair,
and the failure exit, on an array-backed matrix.

| Theorem | Statement |
| --- | --- |
| `smooth_sound` | If a metric (non-negative, symmetric, triangle inequality) satisfies the input bounds, it satisfies the smoothed bounds (tolerance ≤ 1). |
| `smooth_none` | Smoothing reports inconsistent bounds only when no metric satisfies them. |
| `step_sound` | Supporting: one update step keeps every such metric inside the bounds. |

### MMFF94 pair terms (`crates/chematic-ff/src/rdkit_mmff.rs`, `Geom/Deriv.lean`, `Geom/Mmff.lean`)

`Geom/Deriv.lean` defines a derivative certificate for rational functions:
`f'` is the derivative of `f` at `x` when `D(h)·(f(x+h) − f(x) − h·f') =
h²·N(h)` for polynomials `N`, `D` with `D(0) ≠ 0`, so the remainder is
`O(h²)`. Rules for constants, `x`, sums, products, `1/g`, rescaling and
rewriting build certificates for each term. The energy and the gradient's
closed-form `dE/dr` are written exactly as the Rust code writes them.

| Theorem | Statement |
| --- | --- |
| `bond_deriv` | `bond_grad`'s `de_dr` is the derivative of the quartic bond-stretch energy, at every distance. |
| `vdw_deriv` | `nonbonded_grad`'s buffered 14-7 `de_dr` is the derivative of `vdw_energy`, for `r > 0`, `R* > 0`. |
| `ele_const_deriv` | The constant-dielectric electrostatic `de_dr` is the derivative of `332.0716·q·s/(r + 0.05)`. |
| `ele_dist_deriv` | The distance-dielectric one is the derivative of `332.0716·q·s/(r + 0.05)²`. |

Not covered here: the chain-rule factor `(pᵢ − pⱼ)/r` from `dE/dr` to
Cartesian components, which the checker applies but which is not proved.

### MMFF94 angle, stretch-bend, out-of-plane and torsion terms (`rdkit_mmff/angles.rs`, `rdkit_mmff.rs`, `rdkit_fp.rs`, `Geom/Angular.lean`)

Degrees-per-radian factors are parameters of the theorems.

| Theorem | Statement |
| --- | --- |
| `angle_deriv`, `angle_linear_deriv` | `angle_grad`'s `de_dtheta` is the derivative of the angle-bend energy, and a linear angle's energy has slope `c1·ka` in the cosine. |
| `stbn_deriv` | `stbn_grad`'s coefficients are the partial derivatives by the angle and both bond lengths. |
| `oop_deriv` | `oop_grad`'s `de_dchi` is the derivative of the out-of-plane energy. |
| `torsion_deriv`, `torsion_sin_form` | The torsion `sin_term`, in both forms the code uses, is `dE/dcos φ` (the default form where `sin φ ≠ 0`). |
| `cos_deriv` | The `dcos` vector is the gradient of the cosine between two vectors (stated for `cos²`, which is rational). |
| `torsion_chain` | `calc_torsion_grad`'s twelve components are that derivative carried through `t0 = r0 × r1` and `t1 = r2 × r3` to the four atoms. |

Not covered: `d(arccos c)/dc = −1/sin θ`, and the Cartesian gradient of the
out-of-plane angle (only its energy and `dE/dχ` are checked).

### R/S and E/Z from coordinates (`crates/chematic-3d/src/stereo3d.rs`, `Geom/Chiral.lean`)

`assign_stereo_from_3d` labels a centre by the sign of
`signed_volume = det[p1 − p4, p2 − p4, p3 − p4]` over its neighbours in CIP
order, and a double bond by the sign of `n1·n2` (the dihedral cosine). CIP
ranks depend only on the graph.

| Theorem | Statement |
| --- | --- |
| `vol_affine` | Under `x ↦ A x + t` the signed volume is multiplied by `det A`: rotations and translations keep R/S, mirror images swap it. |
| `vol_rot`, `vol_mirror` | The two cases, for `det A = 1` and `det A = −1`. |
| `vol_swap12`, `vol_swap23`, `vol_swap34` | Exchanging two neighbours negates the volume. |
| `dihedral_dot_motion` | `n1·n2` is unchanged by any orthogonal map, proper or not, plus a translation, so E/Z is kept by rotations, translations and mirror images (via `binet_cauchy`). |

### Periodic neighbors (`crates/chematic-crystal`, `Geom/Periodic.lean`)

| Theorem | Statement |
| --- | --- |
| `mem_images` | The exact enumeration over a box built from the reciprocal rows lists exactly the images within the cutoff, out of all integer shifts. |
| `image_range` | An image within the cutoff has its shift in that box (`axis_bound` and `padded_axis_range`). |
| `min_image_global` | The minimum over a box covering one of its own candidate distances is the minimum over all images (`minimum_image`). |
| `bins_adjacent` | Points within the cutoff are in the same or neighbouring bins, so the cell list's scan sees them. |
| `shared_range` | Supporting: one image range from the extreme offsets covers every pair. |

The floating-point arithmetic of Rust (reciprocal lengths, the one-step
padding) is not proved; it is compared below.

## What is checked against the proof (Rust vs. Lean)

`run.sh` builds the Lean project and the harness in `harness/` (standalone
crate, own `[workspace]`), then pipes Rust's results into `geom-check`.
Last local run, about 2.5 minutes without mutants:

| Mode | Input | Result |
| --- | --- | --- |
| `rmsd` | 2 × 2,000 random, mirrored and planted clouds; exact rational rotations from integer quaternions | 0 bugs |
| `rmsd` (ChEMBL) | two conformers of each of 1,378 molecules (first 1,500 lines of `chembl_accuracy_corpus_4999.smi`) | 0 bugs |
| `smooth` | 2 × 3,000 dyadic bounds matrices with integer-point witness metrics (L1, L∞), tolerances 0, 1/16, 1/4 | 0 bugs; Rust equals the Lean replay exactly |
| `periodic` | 2 × 2,000 random lattices (cubic-like, skewed, permuted rows) with up to 4 sites; every neighbor list and minimum image against the exact enumeration | 0 bugs |
| `mmff` | 1,038 molecules with hydrogens, embedded and jittered by up to 0.25 Å, both dielectric models; 1,309,294 pair terms | 0 bugs |
| `angle` | 841 molecules (same lines; nearly straight or degenerate ones skipped); 260,046 angle, stretch-bend, out-of-plane and torsion terms | 0 bugs |
| `chiral` | 1,378 molecules, exact rotations (half of them composed with a mirror) and translations up to 50 Å; 1,439 robust R/S centres, 335 robust E/Z bonds | 0 bugs |

Verdicts and tolerances are documented at the top of `lean/Main.lean`. In
short: RMSD fits must be proper, achieved, no worse than known motions and
equal before and after moving the inputs (relative 1e-8); smoothing must
equal the Lean replay and keep every witness; MMFF energy and every gradient
component must match the exact sum within 1e-9 of the sum of absolute term
values; the angle, stretch-bend and torsion energies and gradient, and the
out-of-plane energy, must match likewise (gradient within 1e-8, molecules with
a nearly straight angle skipped); a robust R/S label (exact volume ≥ 1e-3 Å³) must be kept by a
rotation and swapped by a mirror, and a robust E/Z label must be kept.

## Mutation checks

Each `mutate-*.sh` plants bugs in the Rust source (restored on exit; the
script refuses to run on a file with local edits) and requires the checker to
catch every one:

| Script | Mutants |
| --- | --- |
| `mutate-rmsd.sh` | smallest eigenvalue instead of largest, inverted rotation, translation sign, one Jacobi sweep |
| `mutate-smooth.sh` | wrong upper-bound update, wrong lower-bound update, inconsistency not reported |
| `mutate-mmff.sh` | bond cubic coefficient, vdW `14 → 7`, distance-dielectric factor 2 dropped, 1-4 electrostatic scale in the energy |
| `mutate-angles.sh` | angle-bend cubic coefficient, stretch-bend middle atom, `sin 2φ` factor, one torsion gradient component, out-of-plane energy factor |
| `mutate-chiral.sh` | one cofactor sign in `signed_volume`, first edge measured from the origin, dihedral axis not a difference |

All 19 are caught.

## Running

```bash
formal/geom/run.sh              # proofs, differential checks, mutants (~20 min)
GEOM_MUTANT=0 formal/geom/run.sh  # without mutants (~3 min)
formal/audit.sh geom            # axioms, sorry, statement lock
```

Needs Lean 4 (version in `lean/lean-toolchain`, no Mathlib) and cargo. The
`formal-geom.yml` workflow runs `run.sh` on pull requests that touch the
covered Rust files or `formal/geom/`.
