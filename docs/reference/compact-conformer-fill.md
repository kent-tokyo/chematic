# Filling a compact conformer ensemble

`compact_conformer_ensemble_with_fill` is an opt-in way to use spare output slots when the ordinary compact ensemble contains fewer than the requested maximum. It first produces the same primary conformers as `compact_conformer_ensemble` with the same options. It then considers the remaining already-minimized candidates in convergence/energy order, appending those at least `fill_rms_threshold` Å from every retained conformer, up to the same maximum. No additional candidates are embedded or minimized.

```python
mol = chematic.from_smiles("CCCCO").add_hydrogens()
result = mol.compact_conformer_ensemble_with_fill(
    10, candidates=50, rms_threshold=1.0, fill_rms_threshold=0.5,
    random_seed=42, max_iters=500,
)
primary = result["conformers"][:result["primary_count"]]
supplemental = result["conformers"][result["primary_count"]:]
```

The primary prefix satisfies the original threshold. Supplemental conformers satisfy only the smaller fill threshold against the prefix and each other; their order follows the existing convergence and energy ranking among remaining candidates. A supplemental converged entry may follow an unconverged primary entry because the primary prefix is preserved. The energy window applies to both groups. The fill threshold must be finite and between zero and the primary threshold, inclusive. Zero disables the supplemental distance check and permits duplicates. Fewer than the requested number may still be returned.

Appending candidates preserves the primary set, so the best reference RMSD of the returned set cannot worsen for a fixed set of coordinates and an unchanged scorer. It does not guarantee a better lowest-energy choice, a valid geometry or stereochemistry, or improved results on new molecules. Checking additional pairwise RMS distances and processing extra outputs can cost time and memory; no speed improvement is implied. The ordinary compact API and its threshold contract are unchanged.

Inspect each `converged` flag. If an MMFF optimization exhausts its iteration budget, calling a minimizer again on the returned coordinates starts a new BFGS optimization; its inverse-Hessian history is not retained. It need not follow the trajectory of one uninterrupted run with the combined iteration budget. If the latter behavior is required, rerun the original ensemble with a larger `max_iters`, and account for the extra work and any change in selected conformers.

Rust exposes `compact_conformer_ensemble_with_fill` and `CompactFilledEnsemble`; the latter contains the ensemble and `primary_count`. WASM exposes `MolHandle.compact_conformer_ensemble_with_fill_json`, returning `primaryCount` with the ensemble. As with the existing API, call on an explicit-hydrogen molecule and account for the force field and convergence flags.
