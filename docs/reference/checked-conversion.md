# Chemical comparison and checked conversion

Two Rust APIs in `chematic-mol` answer "did this conversion keep the
chemistry?":

* `chem_diff::diff_molecules(source, target)` compares two molecules aspect
  by aspect.
* `hub_convert_checked(input, input_format, output_format, options, policy)`
  converts through the format hub, writing every record on its own, reading
  it back with chematic's reader for the output format, and comparing it
  with the source.

## Aspects and statuses

| Aspect | Compared |
| --- | --- |
| `atoms` | Heavy-atom element counts |
| `connectivity` | Bond graph (elements and bonds, no orders) |
| `bond_orders` | Bond orders; aromatic and Kekulé spellings of the same structure are `normalized` |
| `charges` | Formal charges per atom |
| `hydrogens` | Total hydrogen count per heavy atom; explicit H atoms vs counts are `normalized` |
| `isotopes` | Isotope labels |
| `tetrahedral_stereo` | Tetrahedral centres (CIP R/S, and centres CIP does not label such as S=O) |
| `double_bond_stereo` | E/Z double bonds |
| `atom_maps` | Atom-map numbers |

| Status | Meaning |
| --- | --- |
| `preserved` | The same on both sides |
| `normalized` | The same chemistry written differently |
| `inferred` | Present in the target only (for example stereo perceived from 3D coordinates) |
| `unverified` | Could not be compared (no atom correspondence) |
| `lost` | Present in the source, missing from the target |
| `changed` | Present on both sides and different |

Verdicts come from canonical forms of hydrogen-suppressed graphs, so atom
order and SMILES spelling do not matter. The atoms listed for an aspect
come from a canonical atom correspondence and are diagnostic.

## Policies

| Policy | Rejects |
| --- | --- |
| `strict` (default) | `changed`, `lost`, `unverified` |
| `allow_loss` | `changed`, `unverified` |
| `report_only` | nothing |

These policies apply to chemical aspects. For compatibility, `strict` alone
continues to report title, properties and coordinates without rejecting their
loss. To require fields, append any combination of `+title`, `+properties`
and `+coordinates` to the chemical policy, for example
`strict+properties+coordinates`. A required field rejects `lost` or `changed`;
`inferred` is accepted when the source did not contain the field. Coordinates
are compared by atom order with a 0.001 Å tolerance. These are chematic
read-back checks, not a guarantee of how another reader interprets the file.

Existing strict users who need to retain SDF identifiers stored in data fields
can use `strict+properties` and handle newly rejected records. The same
policy syntax works in Python, WASM and the checked CLI. In Rust, pass
`HubCheckOptions::parse("strict+properties")` (or construct
`HubCheckOptions` directly) to `hub_convert_checked_with_options`. The
reported Rust `policy` is the chemical policy; each record's acceptance
also accounts for the required fields.

For MOL/SDF input, Python can additionally request
`convert_checked(text, "sdf", "smi", check_input_stereo=True)`. The Rust
equivalent is `hub_convert_checked_with_input_stereo`. These opt-in checks
report unresolved source 2D wedge/hash or double-bond geometry as unverified;
`strict` and `allow_loss` reject the affected record, while `report_only`
reports it. Ordinary checked conversion retains its existing behavior.
The check does not determine unspecified stereo. Records containing 3D
coordinates and non-MOL/SDF inputs are rejected rather than silently treated
as verified. The source is parsed twice.

## What it catches

On the first 1,000 molecules of the RDKit-JS browser corpus written from
SMILES and converted to SDF, MOL, SMILES, CML, MRV, CDXML and CDX, every
record read back with every aspect preserved; plain MOL2 lost a tetrahedral centre in 180
records (MOL2 written without coordinates cannot carry it; use
`hub_convert_to_mol2_checked`, which falls back to a 3D conformer or a MOL
block). Starting from 300 3D PDB ligands (SDF), the check found chematic's
own losses: 10 CDXML records with a lost or changed stereocentre, one MOL2
record with a dropped `[S-]` charge, and one double bond whose E/Z changes
on an SDF round trip. These checks are in-process: another program may
still read the output differently.

The comparison engine was checked on all 10,000 corpus molecules against a
random respelling, the canonical SMILES and a MOL round trip (0 false
differences), and against a flipped stereocentre (0 missed).

## Python and JavaScript

```python
import chematic

diff = chematic.diff_molecules(chematic.from_smiles("C[C@H](N)O"), chematic.from_smiles("CC(N)O"))
diff["worst"]  # "lost"

result = chematic.convert_checked(open("in.sdf").read(), "sdf", "cdxml", policy="strict")
result["accepted"], result["rejected"]
for record in result["records"]:
    if not record["accepted"]:
        print(record["index"], record["title"], record["diff"]["worst"], record["error"])
```

WASM: `diff_molecules_json(sourceHandle, targetHandle)` and
`convert_checked_json(text, inputFormat, outputFormat, policy, fileName,
allFrames, perceiveBonds)` return the same documents as JSON (CDX output is
not available in WASM).
## Command line

### `chematic diff`

```console
$ chematic diff original.sdf roundtrip.sdf
record 12 CHEMBL1234
  tetrahedral_stereo   lost       0 changed, 1 lost, 0 added
2000 records compared, 1 different
```

Compares record `i` of the first file with record `i` of the second (any
readable formats, detected from the file names unless `--first-format` /
`--second-format` are given). `--json` prints one document
(`chematic-diff/1`), `--all` lists identical records too. Exit status: `0`
all identical, `1` some record differs or the record counts differ, `2`
argument error, `3` I/O error.

### `chematic convert --checked`

```console
$ chematic convert --input-format auto --output-format auto --checked \
    -i library.sdf.gz -o library.smi \
    --on-error continue --report report.jsonl --rejected rejected.sdf
{"schema":"chematic-convert-checked/1","stopped_early":false,"totals":{...}}
```

| Option | Meaning |
| --- | --- |
| `--policy POLICY` | Which differences reject a record (default `strict`). |
| `--on-error stop\|continue` | Stop at the first rejected record (default) or keep going. |
| `--report PATH` | One JSON line per record: `index`, `line`, `title`, `status`, `worst`, `differences`, `fields`, `error`. |
| `--rejected PATH` | Rejected records as their exact source text (SDF and SMILES input) or rewritten in the input format. |
| `--checkpoint PATH`, `--resume` | SDF / SMILES input with `--output`: save progress after every 256 records; `--resume` continues and cuts outputs back to the checkpoint. |
| `--jobs N` | Worker threads (default: all cores). Output order is always input order. |

Checkpoints record the chemical policy and a SHA-256 digest of the complete
input file (including compressed bytes), formats, conversion options and
resolved output/report/rejected paths in their native platform encoding. Resume checks these before opening
output files. Checkpointed runs read the input once for hashing before
conversion; files must not change during a run. Older checkpoints without a
policy or digest cannot be resumed; start a new conversion. Outputs are synced
to disk before each checkpoint counts them.

SDF and SMILES input (plain or gzip) is streamed; other formats are read
whole (`--max-input-bytes`). Accepted records are written to `--output` (or
stdout), the summary goes to stdout when `--output` is a file and to stderr
otherwise. Exit status: `0` every record accepted, `1` some record
rejected, `2` argument error, `3` I/O error.

With MOL2 output and no batch option, `--checked` keeps writing the MOL2
checked-conversion JSON (3D MOL2 or V2000 fallback per record) as before.
