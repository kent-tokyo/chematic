# OpenBind EV-A71 3D exploratory evaluation: protocol freeze

Protocol fixed before downloading or inspecting the selected ligand SDF files.
The candidate is the published chematic 1.3.3 CPython 3.13 macOS arm64 wheel,
SHA-256 `daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d`.
The comparator and common scorer are RDKit 2025.09.3. No implementation change
is proposed based on this run.

Source: [Rowan OpenBind EV-A71 benchmark](https://github.com/rowansci/openbind_ev_a71_rbfe)
commit `b0a786cc2a46c5753de4e0bca92066b54802ef07`. The repository identifies
the original crystallographic data as CC0; record the source license and exact
files with the result. Select **all** records, in file order, of these two
fixed paths (Git blob IDs are listed):

1. `openbind_ev71_2a_methylthio_pyrimidine_benchmark_release/ligands/methylthio_pyrimidine_76_xtal_poses.sdf`, blob `6494b171dcaed851838adf5bb22eafce4f627aaf`.
2. `openbind_ev71_2a_pyrrolidine_benchmark_release/ligands/pyrrolidine_32_xtal_poses.sdf`, blob `bdb08dd82d1dea15937de6f96b006c5f94551515`.

Do not choose records by performance or geometry. Use the existing reference
benchmark settings: five conformers, seed 42, one thread per arm, MMFF94 or
explicit UFF fallback, 200 iterations, 45-second per-arm limit, common RDKit
stereo and symmetry-aware heavy-atom RMSD scorer. Report all errors, timeouts,
unsupported molecules, short ensembles and non-convergence. Calculate paired
best RMSD and shared MMFF94 energy only where both arms produced the needed
result; publish denominators. Minima across five conformers are coverage, not
an ability to select the experimental pose. Report both full input and the
prespecified exposure-screened subset.

For the exposure screen, compare canonical isomeric SMILES after RDKit
sanitization and hydrogen removal to **every tracked `.sdf`, `.sdf.gz`, `.smi`
and `.smi.gz` file in the fixed base commit
`e98b6f1ee9a0d70080a150b30bc2f86de2ff2366`**, and to the two RDKit Book SDFs
used in the preceding comparison. Deduplicate the two selected inputs by this
key, keeping the first record in the file order above. Record the exact paths,
file hashes, parsed/unparseable record counts, matched keys and sources, and
exclude known matches only for the screened subset. Parsing failures are
reported and not treated as evidence of non-exposure. Selection and screening
are not adjusted based on measured output.

This screen is limited: graphs may have occurred in other file formats,
untracked files, prior private work, external training or development data,
and stereoisomers/tautomers with different keys. The two related ligand series
are not representative of general drug-like chemical space. Even zero tracked
matches will not prove global non-exposure or establish a broad holdout claim.

## Post-observation correction

The two source directory names describe different series, but all 32 records
in the second selected file have the same canonical isomeric keys, in the same
order, as the first 32 records of the first file. The frozen deduplication rule
therefore selects 76 unique records from the first file. These observations
were made after protocol commit `e7b206e1`; they do not change its selection
or scoring rules. Do not interpret the results as two independent series.
