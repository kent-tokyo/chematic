# Preregistered 3DCS stereochemistry evaluation

This protocol is committed before downloading or inspecting the source parquet
records. It uses a fixed published chematic wheel, not a development build. It
is a prospective fixed-candidate evaluation with a scoped exposure screen;
private, untracked, external or historical data remain outside that screen, so
passing the screen cannot establish universal non-exposure.

## Fixed inputs

- Candidate: published chematic 1.3.3 CPython 3.13 macOS arm64 wheel, SHA-256
  `daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d`.
- Comparator and common scorer: RDKit 2025.09.3, macOS arm64 CPython 3.13
  PyPI wheel SHA-256 `b3fae0bb33296426c33d7094bd5cd1bb754047c6ace0461c182457f8e5e48b4b`.
  Verify installed native/package files against both wheels.
- Source: [3DCS chirality dataset](https://huggingface.co/datasets/EscheWang/3dcs-chirality),
  revision `b877dd661469358e8fe0aa40f09ef87a75dec929`, file
  `data/train-00000-of-00001.parquet`, expected SHA-256
  `bc805c523bbb96ed018c8dc859d190caf2730b5137dbe8f40bbce35aee7e44ee`
  and 96,007,912 bytes. Record the upstream CC BY-SA 4.0 license, source and
  ChEMBL attribution; do not include the full parquet in this repository.
- Screen the fixed trees at `e98b6f1ee9a0d70080a150b30bc2f86de2ff2366`
  and `56e73e028ac12223ce237d3cfb06b94df9501b71` (the current OpenBind
  evaluation branch), and the two previously used pinned RDKit Book SDFs.

The source authors state that the released structures are xTB-derived
conformers with added perturbations. They are not experimental crystal poses
or energy-minimized ground truth. No RMSD-to-experiment or thermodynamic
ranking claim is supported by this protocol.

## Selection, locked before source download

1. Read all rows, using only `key`, `mol_id`, `en_id`, `n_conformers`, and the
   **first** MolBlock. Validate unique keys and consistency of the conformer
   count. Parse the first block with RDKit 2025.09.3, retain explicit H for
   coordinate and stereo inference, and require finite coordinates.
2. After removing H and sanitizing, require a single component, 8–60 heavy
   atoms, elements from C/H/N/O/F/P/S/Cl/Br/I, and at least one specified
   tetrahedral or double-bond stereochemical feature. Require the first 3D
   conformer to agree with all specified atom and bond stereo labels according
   to the fixed scorer. Explicitly report parse, stereo and unsupported cases;
   do not inspect candidate behavior in selection.
3. Compute the RDKit canonical **non-isomeric** SMILES for each eligible row.
   Screen those keys against every tracked SDF/SMI file, including gzip, and
   every named `smi` or `*smiles` field in tracked CSV/TSV/JSONL files,
   including gzip, in both fixed trees; also screen both pinned RDKit Book
   SDFs. Track source file hashes, missing/unparseable values and errors.
   Exclude a candidate if its non-isomeric key is found in any parsed source;
   this excludes known stereoisomers of a seen connectivity as well. An
   unparseable source value is not evidence of non-exposure. Record the
   remaining blind spots, including unsupported formats and private history.
4. Order the remaining rows by SHA-256 of UTF-8
   `chematic-3dcs-holdout-v1|` concatenated with `key`. Keep the first row per
   distinct `mol_id` and distinct non-isomeric key, and take the first 100.
   If fewer than 100 are eligible, report the count and stop; do not relax the
   rules after looking at outcomes. Retain selected keys, source hashes and
   all exclusions; do not select based on candidate or comparator performance.

## Fixed execution and reporting

Run both arms for each selected SMILES in separate processes with seed 42, one
thread, five conformers and 1,000 MMFF94 iterations; permit explicit UFF fallback
only if MMFF parameters are unavailable. Use the pre-existing published 3D
worker and common scorer; 45-second timeout per arm. Validate the candidate's
indexed atom/bond graph against the scoring graph before using its coordinates.
Report parse/embedding/timeout/optimization errors, FF selection, numbers of
conformers, convergence flags and per-conformer specified stereo inversions or
unassigned stereo for both arms, with explicit denominators and paired counts.
Add the existing broad UFF bond/angle/heavy-atom overlap screen with its exact
thresholds, term coverage and per-conformer counts. For converged MMFF outputs,
record common RDKit MMFF energy and gradient as diagnostics; the comparator and
candidate use version-dependent stopping rules. Do not equate convergence with
stereochemical or chemical correctness.

Freeze candidate and protocol before observing outcomes. Do not tune selection,
implementation, thresholds or budget using this evaluation. This set was drawn
from ChEMBL-derived, externally perturbed geometries and is neither a random
sample of all molecules nor an experimental-structure benchmark. A separate
private or historically comprehensive exposure audit would be needed for a
stronger claim that the data were never used during development.
