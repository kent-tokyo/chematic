# UFF terminal-angle retry on exposed PDB ligands

This diagnostic tests the experimental operation from source commit `8f43162a` on the previously exposed 300-row PDB ligand manifest. It is not a holdout, a comparison with RDKit, or a crystal-pose quality test. We explicitly use UFF for every row, including molecules that a production workflow might normally optimize with MMFF. SMILES were taken from the manifest; for each, one explicit-H ETKDG candidate was generated with seed 42 and submitted to the retry with at most 200 optimizer iterations, raw-gradient tolerance 0.01 and at most 16 trial optimizations.

| Initial outcome | Rows |
| --- | ---: |
| Baseline passed status, gradient and bounded screen | 177 |
| Baseline status nonzero; no accepted trial | 118 |
| Baseline status zero but gradient above tolerance; no accepted trial | 4 |
| Operation rejected input | 1 |

No terminal-angle trial was made in any returned case. The rejected input (`9U45/A1EN2`) produced `unsupported atropisomer or missing UFF parameters`; that combined error does not by itself distinguish the two causes. The 122 cases that did not pass were regenerated from the same SMILES and seed and independently run with 1,000 iterations, using the same extension and other options. Of those, 114 passed and eight returned status zero with maximum gradient between approximately 0.0137 and 0.0226, above the specified 0.01 threshold. No terminal-angle trial was made in the follow-up either. These are separate fresh optimizations, not continuations; initial generated coordinates were not stored, so exact equality of the regenerated starting coordinates was not independently checked. The eight failures are threshold failures, not proof of incorrect geometries or experimental structures.

In this unisolated macOS arm64 run with a debug Python extension, the initial operation (including baseline optimization and screening, excluding embedding) took a median 0.083 s and nearest-rank p95 0.341 s over 299 returned rows. The follow-up took median 0.212 s and p95 0.942 s over its selected 122 rows. These distributions describe different selected sets and iteration limits; they are not a matched timing comparison and do not establish release-build performance. No physical stability, stereochemistry of unspecified centers, 1 Å recovery, or effect on compact ensembles was evaluated. The results support neither an improvement nor a regression in conformer quality.

The source-built CPython 3.13 debug wheel SHA-256 was `5821ca0940032f7945fd760e51bb6923ee2aa7d63b064f3eb0d4761ec2f1369e`; the extension and manifest digests and runtime details are in the initial metadata record. Raw JSONL captures every row, report, returned coordinates, and elapsed time. The follow-up metadata links to the SHA-256 of the **uncompressed** initial JSONL. Compressed file SHA-256 values: initial `cf8251a9e55a0e7eb287fe737ea7ccd6e99366b82d1e103c1eef28b381de528a`; follow-up `6243bcc705de617c1f6f8b6e1b635249c853cee28bf0f880e57fc60734f5653f`.

Reproduce from the repository root with the source-built wheel installed and a single Rayon thread:

```sh
RAYON_NUM_THREADS=1 python scripts/validation/uff_terminal_rescue_pdb_probe.py /tmp/initial.jsonl
RAYON_NUM_THREADS=1 python scripts/validation/uff_terminal_rescue_pdb_followup.py /tmp/initial.jsonl /tmp/followup.jsonl
python scripts/validation/uff_terminal_rescue_pdb_summary.py /tmp/initial.jsonl
python scripts/validation/uff_terminal_rescue_pdb_followup_summary.py /tmp/initial.jsonl /tmp/followup.jsonl
```
