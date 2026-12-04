# Checked MMFF for previously embedded conformers

The new `optimize_embedded_checked_report` accepts coordinates in molecule atom order, checks their dimensions and finiteness, runs the existing checked MMFF94 optimizer, and reports named outcomes. It supports conformers from the experimental relaxed beta-lactam embedding without re-embedding. It rejects enhanced stereo groups, allenes and other non-tetrahedral atom stereo because those classes are not verified. A report can contain unoptimized, unfinished or rejected candidates; it is not a guarantee of chemical or experimental quality.

On 34 retained beta-lactam molecules from the exposed browser corpus, we generated four relaxed sequential-v4 conformers per molecule (136 total). Input graphs and indexed atom/bond identity were verified; two larger candidates and other excluded inputs are recorded in the [selection report](../2026-12-05-beta-lactam-scope/README.md). Each same initial coordinate array was separately passed to chematic's public checked-MMFF report and RDKit's MMFF94 minimizer, with up to 1,000 iterations. No embeddings failed, all 136 chematic outputs reported `converged`, and RDKit also reported convergence for all 136.

| Measurement | Before optimization | chematic MMFF | RDKit MMFF |
| --- | ---: | ---: | ---: |
| External heuristic geometry flags | 49/136 | 0/136 | 0/136 |
| RDKit-reassigned specified stereo inverted or unassigned | 0/136 | 0/136 | 0/136 |

The geometry screen is UFF-based and heuristic; it is not a proof of stability or experimental accuracy. The largest absolute final energy difference between the two minimizers was 1.55e-6 kcal/mol on these inputs, not a general equivalence claim. The 34 molecules are an exposed development subset, four seeds from each are correlated, and the browser corpus has no experimental poses.

For the five previously exposed Platinum reference structures, all 20 relaxed conformers also reported MMFF convergence. Heavy-atom experimental RMSD improved for nine and worsened for 11. For example, `4KR_4KOR_A` at seed 42 moved from 0.489 Å to 0.883 Å, while `J01_2XF3_A` moved from 0.711 Å to 0.164 Å. These selected development examples show why a converged MMFF result should not be treated as necessarily closer to the experimental pose.

The candidate is a local macOS arm64 CPython 3.12 wheel, SHA-256 `8085efdbebba59d7a8b2e84d0986fc2bc8453c41c50c8284ef0a2bb9319afcc9`; the pinned reference is RDKit 2026.09.3. The selection, wheel and helper identities, per-conformer scores, status and energies are recorded in [browser-corpus.json.gz](browser-corpus.json.gz) and [platinum-reference.json.gz](platinum-reference.json.gz). Reproduce with `scripts/validation/beta_lactam_relaxed_mmff.py --public-report` and `platinum_beta_lactam_probe.py --relaxed --checked-mmff`. Neither Linux, published chematic wheels, independent holdout performance nor runtime were measured.
