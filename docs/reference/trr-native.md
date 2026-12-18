# TRR-specific frames in Python and WebAssembly

`read_trr_native` and `write_trr_native` preserve TRR fields that the common
trajectory frame does not represent: per-frame lambda, virial, pressure and
single/double precision. They also allow frames without positions if another
atom-vector block is present.

```python
import chematic
frames = chematic.read_trr_native(open('simulation.trr', 'rb').read())
print(frames[0]['lambda'], frames[0]['precision'])
output = chematic.write_trr_native(frames)
```

Frames are dictionaries. Positions and cell are in Å, velocities in Å/ps,
forces in kJ/(mol nm); virial and pressure are returned as stored by the TRR
reader. `step`, `time_ps`, `lambda` and `precision` (`single` or `double`)
are required for writing; missing array blocks are represented by `None`.
The writer rejects unknown and non-string dictionary keys to avoid silently
discarding fields.
All frames must have a consistent atom count. Input and output use the
whole-file trajectory limits, including 256 MiB; these functions are not a
streaming API. The writer validates the frames and may round values when
writing single precision. It does not promise byte-identical reproduction:
unsupported legacy blocks are rejected and the source `nre` header value is
not retained. Use the common trajectory APIs for formats other than TRR.

With the WebAssembly `trajectory` feature, `read_trr_native_json(bytes)`
returns a JSON array with the same field names and units, and
`write_trr_native(framesJson)` writes it back. These whole-file functions
limit input, output, and frame JSON to 16 MiB and each frame to 10,000 atoms.
The writer rejects unknown fields and requires the same scalar fields as the
Python API. Missing optional array fields are treated as absent.
