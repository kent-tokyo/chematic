# Normalize a molecular table

`chematic normalize input.csv --output result.csv --smiles-column smiles`
appends molecular values and preserves all input columns and rows. Use
`--format tsv` for tab-separated files and `-` for stdin or stdout. CSV
quoting supports embedded delimiters, quotes and newlines. The file must have
a header and the same number of fields on each row.

For a line-oriented SMILES file, use `--format smi`. Each physical line is
retained in `original_line`, and its first whitespace-delimited token is the
SMILES. Output is TSV with a header. Blank lines are retained as error rows.

`--fields canonical_smiles,identity_key` selects output columns. The available
fields are `canonical_smiles`, `parent_smiles`, `tautomer_smiles`, and
`identity_key`. Status and diagnostics are always included. Invalid SMILES
produce empty result fields and an error on the same row. A missing stable
identity key produces a warning. Structural table errors stop the command.
When output is a file, it is replaced only after the entire input succeeds.
Output to stdout can be partial if a later record fails.

`parent_smiles` is the default fragment parent, without charge neutralization.
`tautomer_smiles` applies the default bounded tautomer procedure to that parent.
It is not a universal tautomer identity key. `identity_key` uses
`canonical_smiles_stable_key` on the original molecule and inherits its
documented limitations; an empty value is not an identity. Neither canonical
SMILES nor this key is a universal identity guarantee.
