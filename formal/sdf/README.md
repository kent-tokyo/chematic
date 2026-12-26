# SDF record splitting and resumed runs

`chematic validate` splits its input into records and can stop and resume at a
checkpoint. This project proves that the split loses nothing and that a resumed
run yields the same records, and compares the model with the Rust
`SdfValidator`.

## Model

[`lean/Sdf/Split.lean`](lean/Sdf/Split.lean) works on a list of lines. A block
ends after a `$$$$` line; a block of blank lines joins the record before it.
The theorems hold for any test of which lines terminate and which are blank, as
long as a terminator is not blank.

| Theorem | Statement |
| --- | --- |
| `records_flatten` | The records of an input, joined, are the input: no line is lost or repeated (an all-blank input yields none). |
| `resume_eq` | Resuming at the checkpoint after any number of records yields exactly the remaining records. |

Not modelled: parsing and chemistry checks of a record, the record size limit,
gzip decoding, the output files and the checkpoint file. A resumed run's files
are modelled in [`../tla/Resume.tla`](../tla/Resume.tla).

## Run

```sh
formal/sdf/run.sh
```

| File | Role |
| --- | --- |
| `harness/` | Random inputs through the Rust `SdfValidator`: record bounds, line numbers, checkpoints and a resumed run from each checkpoint |
| `lean/Main.lean` | `sdf-check` judges them against the model |
| `run.sh`, `mutate.sh`, `mutants.py` | Driver and mutation check (five wrong steps, each must be caught) |
