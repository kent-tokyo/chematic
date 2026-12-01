# Format-specific records in the CLI

`chematic format-record` exposes bounded format-specific records without
projecting them into a generic molecule. It is separate from `chematic convert`:
the selected record API determines which fields are represented and which
edits are allowed.

```sh
chematic format-record --format pc --input compound.xml --inspect --output record.json
# Edit permitted coordinate values in record.json.
chematic format-record --format pc --input record.json --from-json --output updated.xml
```

Without `--inspect` or `--from-json`, the command reads and rewrites one record
in the selected format. `--inspect` emits JSON; `--from-json` reads that JSON
and writes the format. Unrepresented JSON fields and invalid edits are refused.
Standard input and output are used when paths are omitted. The default input
limit is 16 MiB and can be adjusted with `--max-input-bytes`, up to the CLI's
64 MiB ceiling; individual format limits still apply. Output is limited to
64 MiB. Format parsing and writing finish before an output path is opened, so a
parse or validation failure does not overwrite an existing output file.

Supported format IDs are `qcin`, `adf`, `jin`, `pqs`, `dalmol`, `crk2d`,
`crk3d`, `bs`, `caccrt`, `mmd`, `mmod`, `pcm`, `feat`, `mdff`, `mdff-labeled`, `pc`, `cmlr`,
`fps` and `pos`. The [capability matrix](format-capabilities.md) and individual
format pages specify the bounded field and interoperability coverage. Notable
command-specific boundaries:

- `pos` is **inspect only**; rewriting POS source is not implemented.
- `mdff` handles element-based POSFF/CONTFF records; `mdff-labeled` retains
  generic labels and supported extra numeric columns. Both handle the primary
  geometry only. JSON containing IONS.POT
  masses or charges is refused rather than silently dropping the companion data.
- `pc` applies only permitted coordinate edits to the original PubChem XML.
  Other structural edits are refused, and coordinate-derived metadata is not
  recalculated.
- `crk2d` and `crk3d` require their respective structure kinds. `mmd` and `mmod`
  use the same MacroModel record implementation.
- `cmlr` uses the coordinate-aware CML Reaction API, including its supported
  metadata and spectator distinctions; unsupported molecular features refuse.

The actual CLI was tested on one fixture per writable ID, with separate tests
for POS inspection, FPS JSON roundtrip, PC coordinate editing, MDFF companion
refusal, input limits, invalid JSON and output-file preservation on error.
