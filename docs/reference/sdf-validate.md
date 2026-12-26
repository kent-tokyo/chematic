# Validating SDF files record by record

`chematic validate` and `chematic.validate_sdf` read an SDF file (plain or
gzip) one record at a time and report, for every record, whether it was
accepted, accepted with warnings, or rejected, and why. A bad record never
stops the run, memory use does not grow with the number of records, and the
exact source text of every record is kept, so accepted and rejected records
can be written to separate files that together reproduce the input byte for
byte.

## Command line

```console
$ chematic validate library.sdf.gz \
    --accepted ok.sdf --rejected bad.sdf \
    --records issues.jsonl --report report.json
Records                       1,000,000
Accepted                        998,712
  with warnings                  12,045
Rejected                          1,288
...
```

| Option | Meaning |
| --- | --- |
| `--accepted PATH`, `--rejected PATH` | Exact source of accepted / rejected records. |
| `--records PATH` | One line per record with issues (`.csv` for CSV, otherwise JSON Lines). `--all-records` lists every record. |
| `--report PATH` | JSON summary (`chematic-sdf-validate-report/1`) with counts by cause and up to 20 rejected examples. |
| `--no-chemistry` | Only check that records parse; skip the RDKit-style valence and kekulization checks. |
| `--max-record-bytes N` | Reject records longer than `N` bytes (default 16 MiB). |
| `--checkpoint PATH`, `--checkpoint-every N`, `--resume` | Save progress every `N` records; `--resume` continues from the checkpoint and cuts the output files back to their size at that point, so no record is written twice. See [Resuming](#resuming). |
| `--compression auto\|plain\|gzip` | Input compression (default: detect gzip). |
| `--json` | Print the report instead of the text table. |

Exit status: `0` every record accepted, `1` at least one record rejected, `2`
argument error, `3` I/O error.

Each JSON Lines record has `index` (0-based), `first_line` (1-based line in
the decompressed input), `byte_offset`, `byte_length`, `name`, `status` and
`issues`. Each issue has `severity` (`error` or `warning`), `code`, `detail`,
`message`, `line`, `atoms` and `bonds` (0-based).

## Resuming

A checkpoint records a SHA-256 digest of the input file, the options that
change the outputs (gzip decoding, `--no-chemistry`, `--max-record-bytes`,
`--all-records`) and the resolved output paths. `--resume` checks these and the
output lengths before it touches an output, and refuses when anything differs.
`--checkpoint` needs a regular input file, which it reads once more to hash it.
Outputs are synced to disk before each checkpoint counts them. Checkpoints
written by 1.3.15 and earlier cannot be resumed; start a new run.

## Issue codes

| Code | Severity | Meaning |
| --- | --- | --- |
| `malformed_record` | error | The record does not parse. `detail` is `invalid_header`, `invalid_counts_line`, `invalid_atom_line`, `invalid_bond_line`, `invalid_property_line`, `unknown_element`, `unexpected_end`, `v3000`, `invalid_utf8` or `io`. |
| `resource_limit` | error | The record exceeds a size limit. |
| `invalid_valence` | error | An atom exceeds its allowed valence (RDKit `AtomValenceException`). |
| `kekulization_failure` | error | Aromatic bonds cannot be kekulized (RDKit `AtomKekulizeException` / `KekulizeException`). |
| `unsupported_feature` | error | The record uses a feature the reader refuses. |
| `empty_structure` | warning | The record has no atoms. |
| `stereo_wedge_rejected` | warning | A wedge or hash bond could not be turned into tetrahedral stereo. |
| `ez_bond_rejected` | warning | A stereogenic double bond's drawn geometry could not be read (degenerate geometry, missing coordinates, conflicting carriers). |
| `geometry_mismatch` | warning | 3D coordinates disagree with the declared stereo. |
| `missing_terminator` | warning | The last record has no `$$$$` line. |

## Python

```python
import chematic

validator = chematic.validate_sdf("library.sdf.gz")
with open("ok.sdf", "wb") as ok, open("bad.sdf", "wb") as bad:
    for record in validator:
        (ok if record.accepted else bad).write(record.raw)
        if not record.accepted:
            print(record.index, record.line, [i["code"] for i in record.issues])
print(validator.summary)
```

`validate_sdf(path, *, compression="auto", chemistry=True,
max_record_bytes=None, keep_records=False)` yields `ValidatedSdfRecord`
objects with `index`, `line`, `byte_offset`, `raw` (bytes), `name`,
`status`, `accepted`, `issues` and, with `keep_records=True`, the parsed
`record`.

## Rust

`chematic_mol::sdf_validate::SdfValidator` wraps any `BufRead`; use
`SdfValidator::resume` with a saved `SdfCheckpoint` to continue a run.
