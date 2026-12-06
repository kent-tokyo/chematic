# Experimental torsion parameter versions

`RdkitEmbedOptions::et_version` selects experimental torsion parameters for the RDKit-compatible embedding APIs. Versions 1 and 2 use cosine-series parameters. Version 4 uses sequential Gaussian torsions and supports experimental torsions and basic knowledge independently. The sequential path corresponds to RDKit's `useLegacyImplementation=True` and is **not** RDKit's all-in-one `ETKDGv4` preset. Nonempty coordinate maps are rejected for version 4. Internal bond-length, angle and torsion constraints are incorporated into the bounds matrix before smoothing and retained as soft pair-distance restraints during the Gaussian stage. They do not guarantee that final distances lie inside the intervals, and a torsion constraint fixes a cosine-equivalent distance, not its sign. Python selects this path with `mol.rdkit_embed_with_constraints(..., et_version=4)`; WASM uses `rdkit_embed_with_constraints_and_version_json(..., 4)`. A separate experimental all-in-one path is available for one explicit-hydrogen fragment; coordinate maps and internal constraints are unsupported.


The all-in-one experiment is exposed as `etkdg_v4_aio_embed_molecule` in Rust,
`mol.etkdg_v4_aio_embed()` in Python, and
`mol.etkdg_v4_aio_embed_json(seed, max_iterations, corrected_gradient)` in WASM.
It generates seeded initial coordinates, applies the all-in-one field and
checks the resulting geometry. The default gradient follows the compatibility
mode; the energy-derived base gradient is opt-in. Success and coordinates may
vary by platform. These names are separate from the sequential APIs, and the
[fixed-corpus measurement](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-06-etkdg-v4-python-wasm/README.md)
does not establish general parity or conformer quality.

Rust `etkdg_v4_aio_embed_seeds`, Python `mol.etkdg_v4_aio_embed_seeds`, and
WASM `mol.etkdg_v4_aio_embed_seeds_json` take explicit nonnegative seeds and
return results in the same order, retaining failed attempts as missing
coordinates (`None` or `null` in the bindings). They share molecular
preparation; duplicate seeds repeat the result. The seed schedule is not
RDKit's ensemble schedule. These calls do not rank conformers, perform MMFF
minimization, or apply RMS pruning. WASM accepts at most 64 seeds.

The checked MMFF variants `etkdg_v4_aio_embed_seeds_mmff_checked` (Rust and
Python) and `etkdg_v4_aio_embed_seeds_mmff_checked_json` (WASM) additionally
minimize and check declared tetrahedral/E-Z stereochemistry. Results stay in
seed order, with a named outcome for every seed. `best_index` points to the
lowest finite-energy converged result, or is absent/`None`/`null` if none
qualifies. Unfinished and MMFF-unavailable results remain visible but are not
ranked. Enhanced stereo groups, allenes and other non-tetrahedral atom stereo
are rejected because they are not checked. A low MMFF energy is not a promise
of experimental-pose accuracy; no RMS pruning is applied.

For a bounded continuation of unfinished MMFF minima, Python provides
`mol.etkdg_v4_aio_embed_seeds_mmff_continued` and WASM provides
`mol.etkdg_v4_aio_embed_seeds_mmff_continued_json`. Rust exposes
`continue_aio_seed_mmff_report` for an existing report from the same molecule.
Only `not_converged` coordinates are optimized again; embeddings are not
repeated. The result retains both the initial and final reports and lists the
input indices attempted and accepted. A continuation that fails stereo checks,
returns a line-search failure, lacks a finite energy, or raises energy by more
than 1e-9 kcal/mol leaves the original entry intact. Other outcomes are not
retried. Zero additional iterations is a no-op. Each retry starts a fresh
optimizer and adds up to the specified iteration budget per unfinished
candidate; it need not follow the same trajectory as one longer run. WASM
limits each iteration budget to 10,000, seeds to 64 and atoms to 512. A
converged minimum does not guarantee an experimental pose. See the
[exposed development comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-06-v4-mmff-continuation/README.md).

To select a compact set separately, use Rust `select_energy_ranked_diverse`,
Python `mol.select_energy_ranked_diverse`, or WASM
`mol.select_energy_ranked_diverse_json`. Supply atom-ordered coordinates and
comparable finite energies only after filtering convergence and any required
stereochemistry. Candidates are sorted by energy, with ties in input order,
and aligned duplicates closer than the threshold are removed; returned indices
refer to the supplied candidate list. Ordinary hydrogens are excluded from the
RMS calculation and symmetry matching is capped at 1,000 mappings. A zero
threshold disables pruning. WASM accepts at most 64 conformers and 512 atoms.
Increasing the threshold can remove an experimentally useful pose. See the
[development comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-06-energy-ranked-diversity/README.md).

An additional `fused_distances=True` Python option, Rust
`etkdg_v4_aio_embed_molecule_fused_distances`, and WASM
`etkdg_v4_aio_embed_fused_json` opt into fused random-distance interpolation.
It reproduces the pinned macOS arm64 RDKit wheel's interpolation rounding,
but can change conformers substantially; other platforms have not been
compared to their RDKit wheels. The default remains separate rounding. See the
[paired 492-case results](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-06-etkdg-v4-attempt-diagnostics/README.md)
before choosing it.

The opt-in `etkdg_embed_molecule_corrected` path uses a more stable inversion gradient for nearly collinear bonds and can therefore return different coordinates or fail on a seed that the compatibility path embeds. Python exposes this with `mol.etkdg_embed_corrected(et_version=4)`, and WASM with `etkdg_embed_corrected_version_json(seed, max_iterations, 4)`. See the [numerical and embedding measurements](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-near-linear-inversion/README.md) before choosing it.

For bounded retries without switching back to the compatibility gradient, use `etkdg_embed_corrected_with_retries` in Rust, `mol.etkdg_embed_corrected_retry(et_version=4, max_seeds=2)` in Python, or `etkdg_embed_corrected_retry_json(seed, max_iterations, 4, 2)` in WASM. These report the actual seed and number of attempts, and return no conformer when the seed budget is exhausted. Seeds use the documented ensemble schedule; a later seed produces a different conformer and may multiply the computational work. See the [retry measurements](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-corrected-embedding-retry/README.md).

For a corrected-gradient ensemble followed by stereo-checked MMFF94 minimization, Python accepts `mol.etkdg_embed_multiple_confs_mmff_corrected_report(1, et_version=4, max_mmff_iters=1000)`. Inspect each conformer's `outcome`: a returned coordinate set is not necessarily a converged minimum. The default `et_version=2` is unchanged. MMFF minimization may improve local geometry while moving the conformer away from an experimental pose; see the [targeted angle diagnostics](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-platinum-angle-diagnostics/README.md).

For experimental ring-junction geometry, Rust provides `etkdg_embed_corrected_relaxed_ring_nitrogen`; Python provides `mol.etkdg_embed_corrected_relaxed_ring_nitrogen(et_version=4)` and WASM provides `etkdg_embed_corrected_relaxed_ring_nitrogen_json(seed, max_iterations, 4)`. For a neutral three-coordinate SP2 nitrogen shared by a four-membered lactam ring and another ring with two known ring angles, this uses a 120° working angle and widens the remaining angle's initial distance interval to 100–165°. This is an empirical heuristic, not a guarantee that the final angle lies in that range or that stereo, energy, and geometry are valid. It accepts one connected component. It can return a different conformer and does not alter the RDKit-compatible or ordinary corrected paths. See the [development comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-relaxed-ring-nitrogen/README.md).

To minimize an already generated conformer without embedding again, pass a list of atom-ordered conformers to `mol.optimize_embedded_mmff_checked_report([coords], max_mmff_iters=1000)` in Python, or to `optimize_embedded_mmff_checked_report_json(conformers_json, max_mmff_iters, repair_mmff_iters)` in WASM. Rust exposes `optimize_embedded_checked_report`. For explicit-hydrogen MMFF calculations, add hydrogens before embedding and include their coordinates in the same atom order. Inspect the per-conformer `outcome`: a coordinate set can be unoptimized or unconverged. Declared tetrahedral and double-bond stereo is checked; enhanced groups, allenes and other non-tetrahedral atom stereo are rejected. An MMFF minimum is not a guarantee of experimental geometry. WASM accepts at most 64 conformers, at most 512 atoms, and at most 10,000 iterations in each budget.

For an additional opt-in screening step, Rust provides `etkdg_embed_corrected_checked`; Python provides `mol.etkdg_embed_corrected_checked(et_version=4, max_seeds=2)` and WASM provides `etkdg_embed_corrected_checked_json(seed, max_iterations, 4, 2)`. Each attempt is rejected if coordinates are non-finite, a supported bond differs from the library's ideal length by more than 50%, declared tetrahedral or double-bond stereo is violated or unevaluable, or heavy atoms more than two bonds apart are closer than 0.65 times their summed van der Waals radii. The result reports the accepted seed and attempt count, plus embedding failures, geometry rejections, stereo violations and unevaluable stereo; exhaustion returns no coordinates. These fixed thresholds are a heuristic, not a guarantee of chemical stability. Bond angles, energy and experimental agreement are not screened.

The checked path accepts one connected component of 1–2048 atoms and 1–16 nonnegative scheduled seeds. It supports H, B, C, N, O, F, Si, P, S, Cl, Se, Br and I, and ordinary or aromatic bond types. Unsupported elements, bond types, enhanced stereo groups, allenes and non-tetrahedral atom stereo produce an error rather than a screened result. The radii use the RDKit 2026.09.3 periodic table; the bond-length references are chematic's own. A retry can return a different conformation and increase computational cost.


In chematic 1.2.13, Rust embedding silently used table 2 for any value other than 1. If a saved workflow used an unsupported value, explicitly select 2 only when reproducing that earlier behavior is intended. It is not equivalent to running the originally requested version.

The existing low-level `rdkit_embed::etk::get_experimental_torsions` helper retains the historical fallback for API compatibility. New Rust callers needing cosine tables should use `try_get_experimental_torsions`, which returns `UnsupportedTorsionVersion` for unsupported versions. Version 4 experimental Gaussian patterns have a separate `match_v4_experimental_torsions` API; that matcher does not include basic-knowledge terms. See the [sequential comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-05-etdg-v4-sequential/README.md) for measured bounds and exclusions.
