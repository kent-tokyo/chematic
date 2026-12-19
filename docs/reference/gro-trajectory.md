# GRO trajectory reading and writing

`GroTrajectoryReader` reads concatenated GRO frames with explicit input,
line, atom and frame limits. Each result contains both a common `Frame` and
the source `GroFrame`, including the title and atom/residue labels and numbers.
The reader checks that those labels and numbers remain in the same order;
repeated labels cannot independently establish topology identity. It converts
positions and cell vectors from nm to Å and velocities from nm/ps to Å/ps.

`GroTrajectoryWriter` writes concatenated `GroFrame` records, or common
`Frame` geometry with `write_projected` and a GRO template supplying labels
and title. Both paths use caller-specified per-frame and total byte, line,
atom and frame limits. Validation errors write none of the current frame;
an I/O error can leave a partial frame and disables subsequent writes.

```rust,ignore
use chematic_mol::GroParseLimits;
use chematic_trajectory::gro::GroTrajectoryReader;
use chematic_trajectory::gro_write::GroTrajectoryWriter;

// Reader and writer operate on caller-supplied BufRead and Write streams.
let limits = GroParseLimits::default();
let reader = GroTrajectoryReader::new(input, limits, 1_000_000_000, 10_000);
let mut writer = GroTrajectoryWriter::new(output, limits, 3, 1_000_000_000, 10_000)?;
for item in reader {
    writer.write_frame(&item?.source)?;
}
let output = writer.into_inner();
```

The writer uses 1–9 requested coordinate decimal places in nm, one more for
velocities, and ten decimal places for box components. Numeric values can
therefore be rounded; reproduction is not byte-identical. It retains 3- or
9-value box form, requires the source box values and matrix to agree, and
rejects a nonzero cell that becomes invalid after rounding. Partial velocities,
nonfinite values, values too wide for the fixed fields, changing labels, and
caller-supplied element annotations are refused. GRO names are not treated as
element identities.

`write_projected` converts Å and Å/ps back to GRO units. Forces, per-frame
time and step in the common model are refused, since this API does not define
how to encode them. The template title is copied verbatim: any time written
in the title is not interpreted or synchronized with the common frame. An
absent common cell is written as a zero box. See
[the independent-reader checks](https://github.com/kent-tokyo/chematic/blob/main/validation/gro-write-2026-12/README.md)
for tested fixtures and limits.

Python's `read_gro_trajectory(text)` returns a list of records containing a
common `frame` dictionary and that frame's `source_text`. Pass these records
to `write_gro_trajectory(records, precision=3)`; the source text supplies
each frame's labels and title. Both functions operate on whole files, limited
to 64 MiB and 100,000 frames. Unknown record or frame keys are rejected.

With the WASM `trajectory` feature, `read_gro_trajectory_json(text)` and
`write_gro_trajectory(records_json, precision)` use the same record shape.
Each input, output and JSON document is limited to 16 MiB; each frame is
limited to 10,000 atoms. These functions are not streaming APIs.

The CLI uses the same records when converting GRO to and from JSON:

```sh
chematic trajectory-convert --input-format gro --output-format json -i input.gro -o frames.json
chematic trajectory-convert --input-format json --output-format gro -i frames.json -o output.gro --gro-precision 3
```

The whole-file input and output limit is 64 MiB. GRO-to-GRO is also supported.
Direct conversion between GRO and binary trajectories is refused because the
common frame does not carry GRO labels and titles, while binary formats may
carry fields GRO cannot encode. Convert and inspect records explicitly if an
application has a policy for those differences.
