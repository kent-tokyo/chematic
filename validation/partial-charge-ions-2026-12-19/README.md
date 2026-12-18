# Partial charges on an ionic challenge set

This exploratory follow-up to the [previous comparison](../partial-charge-2026-12-18/README.md) expands its four ionic controls with 32 manually selected, single-fragment cases: 29 net-charged molecules or ions and three zwitterions. The selection is not random, representative, independent of development, or a quantum or experimental reference. It is designed to probe charge conservation and implementation agreement on examples underrepresented in the earlier mostly neutral set.

For each case, RDKit 2025.09.3 and Chematic receive explicit hydrogens. Atomic-number order, formal charges, and indexed bond types must match. One RDKit embedding with seed 42 supplies identical coordinates for both EEM calculations. Gasteiger is calculated independently on the same indexed graph. The output records each atom's charges, per-method errors and pairwise maximum absolute differences. A graph mismatch, embedding failure, or other outer error is reported and causes a nonzero process exit. Per-method unsupported parameter errors are recorded without failing the whole run.

All 32 graphs matched and embedded. Chematic returned finite Gasteiger charges for all 32; the largest atomwise absolute difference from RDKit was `1.12e-16` elementary charges. Chematic's EEM returned finite charges for 29; the largest difference between their summed partial charge and formal charge was `4.45e-16` elementary charges. Iodide, sodium and potassium reported missing Chematic EEM parameters. For the 26 EEM-supported cases with nonzero net charge, this RDKit version returned a total equal to the *negative* of the formal charge within `1.78e-15`; Chematic retained the formal charge. This observed behavior is not a statement about other RDKit releases. On the three neutral zwitterions, EEM atomwise differences were at most `7.11e-14` elementary charges. Charge conservation alone does not establish accurate individual atomic charges.

The run used the local macOS arm64 CPython 3.13 **debug-profile** wheel from commit `f52fb80183d2890903cb73cffbb6bc0cefacc00e`, SHA-256 `41fd03af7d6d7f12dfedf932a86c3e78f69f564ca48ed845f28aecb64cb05ff7`. This wheel identifies as 1.3.9 but includes unreleased work. The script verifies that the installed native extension matches the supplied wheel; the source revision is supplied by the user and is not independently verified. It records the wheel, installed extension, and input hashes in `results.json`.

To reproduce with the intended wheel installed and RDKit 2025.09.3:

```sh
python compare.py --wheel /path/to/chematic.whl --source-revision REVISION > results.json
```

No conclusions are made for other chemical structures, alternate geometries or reference methods, Python package builds, versions, or platforms.
