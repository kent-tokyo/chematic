# Convert trajectory files with the CLI

`chematic trajectory-convert` reads XTC, TRR, DCD or a JSON frame array and
writes XTC, TRR, DCD or JSON. `--input-format auto` detects the three binary
formats by header; use `--input-format json` for JSON.

```sh
chematic trajectory-convert --input-format auto --output-format json \
  --input simulation.xtc --output frames.json
```

Positions and cells use Å; velocities use Å/ps, forces use kJ/(mol Å), and
per-frame time uses ps. A format that cannot store velocities or forces is
rejected. DCD cannot retain per-frame step or time: by default conversion
refuses to write if either field would be omitted. When that loss is intended,
acknowledge it explicitly:

```sh
chematic trajectory-convert --input-format json --output-format dcd \
  --input frames.json --output frames.dcd --allow-metadata-loss
```

Each omitted field is reported on stderr with its zero-based frame index. No
output is written when conversion is rejected. This metadata check does not
report floating-point rounding or XTC quantization. DCD stores cell lengths
and angles; a cell outside its standard orientation is rejected. Use
`--dcd-cell-angles degrees` for a DCD input storing angles in degrees, or the
default `cosines` for cosine-form cells. The CLI currently reads and writes
whole files with a 64 MiB input limit; it is not a streaming converter.

TRR input carries additional per-frame data that the common frame does not
represent: lambda is always present, and virial and pressure may be present.
Their omission also requires `--allow-metadata-loss`, including when the
output is JSON or TRR. Reports identify field presence rather than its value.
When writing TRR, lambda is reset to the writer default (zero), and virial and
pressure are omitted. The loss report is not a complete audit of binary header
fields or numeric precision.
