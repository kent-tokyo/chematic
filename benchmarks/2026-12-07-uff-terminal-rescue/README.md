# UFF terminal-angle retry: development probe

This fixed, small development set contains four selected molecules and eight ETKDG conformers per molecule (seed 42). These are correlated samples selected during development, not an independent benchmark or evidence of general conformer quality. The Python extension was built from the source containing this change, in debug mode, on macOS arm64 with CPython 3.13.6. The independent energy and gradient check used RDKit 2025.09.3. Run `python scripts/validation/uff_terminal_angle_rescue_probe.py results.json` with both libraries installed.

The UFF field is constructed once from each initial coordinate set, both for chematic's baseline and trials and for the independent RDKit calculation. Each trial uses at most 200 optimizer iterations; at most 16 trials are made, and the maximum absolute raw gradient tolerance is 0.01. `results.json` contains initial and returned coordinates, both diagnostic reports, attempts, screen outcomes, and RDKit energy and maximum raw gradient at the returned coordinates. The script checks indexed atom identities and bond topology before comparison.

| Input | Initial result passed screen | Accepted retry | Still failed screen |
| --- | ---: | ---: | ---: |
| `FP(F)(F)(F)F` | 1 | 7 | 0 |
| `C[PH](F)(Cl)Br` | 4 | 4 | 0 |
| `OB(O)c1ccccc1CCO` | 8 | 0 | 0 |
| `B(O)(O)CCCC` | 8 | 0 | 0 |

Across these 32 outputs, the largest absolute energy difference against RDKit was about 6.1e-14 and the largest maximum-gradient-component difference about 2.7e-13. This checks agreement on the same UFF model, not agreement with an experimentally observed structure. The screen is limited to the implemented geometry and declared-stereo checks; unspecified stereochemistry and physical stability remain unverified. Timing and performance on unseen molecules were not measured.
