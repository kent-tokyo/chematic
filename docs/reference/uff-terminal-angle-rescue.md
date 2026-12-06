# Experimental UFF terminal-angle retry

`uff_terminal_angle_rescue` is an opt-in retry for a UFF optimization that stops with a large raw gradient near a short angle. The existing UFF optimizer and its potential are unchanged. Construct the molecule with explicit hydrogens and supply one coordinate for each atom.

```python
mol = chematic.from_smiles("FP(F)(F)(F)F").add_hydrogens()
# coords contains one [x, y, z] coordinate per atom, in atom order.
report = mol.uff_terminal_angle_rescue(coords, max_iters=200,
                                       gradient_tolerance=0.01, max_trials=16)
if report["passes_screen"]:
    coords = report["coordinates"]
```

The original coordinates define one UFF field, which is reused for the baseline and every trial. For a short angle with cosine at least 0.86, a terminal heavy atom may be rotated to 120 degrees while preserving its bond length. A trial is accepted only if its freshly evaluated energy is lower than the baseline, its optimizer status is zero, its maximum absolute raw gradient component is at most the chosen tolerance, and the bounded geometry and declared-stereo checks pass. At most `max_trials` optimizations are attempted; the lowest-energy accepted result is returned.

`rescued` is false when the baseline already passes, or when no trial is accepted. Check `passes_screen` to distinguish these cases: when false, the returned coordinates and result describe the baseline, which did not pass. Each diagnostic contains the optimizer status, cached energy, energy evaluated at the returned position, and maximum absolute raw gradient component. A small gradient and zero status do not establish a physical minimum.

The screen checks bond lengths, nonbonded clashes, skipped bonds, and evaluable declared tetrahedral and double-bond stereochemistry. It does not establish the quality of the geometry or preserve stereochemistry that was not specified. Unsupported stereochemistry, disconnected molecules, missing UFF parameters, implicit hydrogens, and molecules over 512 atoms are rejected. Results require independent chemical validation; the retry may perform up to 16 additional optimizations.

Rust exposes the same operation through `chematic_3d::rdkit_embed::uff_terminal_angle_rescue`; WASM exposes `MolHandle.uff_terminal_angle_rescue_json` with JSON coordinates and camelCase report keys.
