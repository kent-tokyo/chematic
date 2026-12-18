# Exploratory three-way comparison on 200 difficult structures

This is an exposed, non-holdout sample: 100 macrocyclic and 100 flexible
molecules, each attempted once with seed 42. `select_inputs.py` builds the
pinned input from the following sources (random seed 20261219):

- Macrocycles: the [MacroCycle Benchmark](https://github.com/dptech-corp/MacroCycle-Benchmark)
  index at commit `6afbb010770f8adaadb9db7f83f7a86538757a62`, copyright 2026
  MacroCycle Benchmark contributors, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  The original unmodified index and its [licensing notice](MACROCYCLE-LICENSE.txt)
  are retained here. The sample is an adaptation selecting 100 unique structures
  from the existing Chematic development split and uses each index entry's
  unprotonated SMILES. The development split excludes certain known scaffolds,
  but has already been used for Chematic development; it is not a holdout.
- Flexible compounds: 100 unique structures selected from the exposed
  `rdkit-js-browser-10k-v1.smi`, excluding the selected macrocycle graphs,
  with RDKit's `Lipinski.NumRotatableBonds` of at least eight.

Selection requires sanitized single-fragment structures with at most 60 heavy
atoms, containing H/C/N/O/F/P/S/Cl/Br/I only. It deduplicates isomeric SMILES
within each candidate set. Eligible counts were 161 macrocycles and 1,751
flexible molecules. The selected macrocycles have 21–60 heavy atoms and 0–16
rotatable bonds; flexible structures have 13–57 heavy atoms and 8–35 rotatable
bonds. The selection does not establish representativeness or independent
scaffolds. The pinned input SHA-256 is
`f9ebdbbf6083e9e915e151ccb40eba59d0781f828428e5ca41fd11e3feb77ffa`.

RDKit 2025.09.3 ETKDGv3, unreleased Chematic 1.3.9 from commit `3d42552c7`
with macrocycle torsion and 1-4 options enabled, and sci-form 3.3.0 defaults
each attempt one unoptimized structure. The Chematic wheel SHA-256 is
`6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`.
Settings and implementations are not demonstrated to be equivalent. Four
workers execute one molecule per process with a 120-second process timeout;
a timeout loses all three results for that molecule and is reported as such.
Timing is not a speed comparison.

The graph, stereo, severe-overlap and RDKit-reference RMSD checks use the
method and limitations documented in the [5,000-molecule comparison](../2026-12-18-sci-form-exposed5000/README.md).
RDKit is the stereochemical and graph-normalization oracle, and sci-form formal
charges are not independently checked. RMSD is against one generated RDKit
conformer, not a crystal pose or an absolute accuracy measurement. One sample
cannot evaluate ensemble coverage, force-field convergence, or general quality.

Reproduce with pinned packages and wheel:

```sh
python select_inputs.py > input.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python compare.py > results.json
```

Per-case results and failures are retained in `results.json.gz`; worker stderr
and native stdout are suppressed.

## Observed results

All 200 processes returned, with 200 unique molecules and no process timeout.
Each method passed the graph and coordinate checks for all 100 macrocycles and
all 100 flexible molecules. In each method the macrocycle outputs had all 369
specified stereocenters and eight specified E/Z bonds assigned and matching the
input by the RDKit geometry oracle; the flexible outputs matched all 71 centers
and 13 E/Z bonds. No accepted output had a nonbonded heavy-atom pair below 0.5 Å.
These are checks of specified labels and extreme overlaps, not a comprehensive
geometry or force-field validation.

The uncompressed `results.json.gz` SHA-256 is `7111782e432f14718c313c5cf9828fbb59612ab1e7057b267eefe230cc81d3f6`.
