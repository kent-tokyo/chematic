# Reporting TRR fields omitted by common trajectory frames

The common trajectory `Frame` contains positions, cell, velocities, forces,
step and time. A TRR frame can also contain lambda, virial and pressure, which
are not represented in `Frame`. Existing `read_trajectory` returns the common
frames. To learn which of these TRR fields were omitted, use:

```python
import chematic

frames, losses = chematic.read_trajectory_with_source_losses(data, 'auto')
# Example: [(0, 'lambda'), (0, 'virial'), (1, 'lambda')]
```

The first entry of each pair is a zero-based frame index. Every TRR frame stores
lambda, even if it is zero; virial and pressure are reported when their blocks
are present. The result reports presence, not the original values. Use the
Rust `TrrReader` when those values must be preserved. A malformed
input returns an error rather than a partial report.

Rust provides `bytes_io::read_frames_with_source_losses` and the
`TrrSourceField` enum. This API uses the same whole-file input limits as the
existing reader. In a WebAssembly build with the `trajectory` feature, use:

```javascript
const result = JSON.parse(wasm.read_trajectory_with_source_losses_json(
  bytes, 'auto', 'cosines',
));
// result.frames contains common frames; result.losses contains [index, field] pairs.
```

The WebAssembly API has the same whole-buffer input and output limits as the
existing WASM trajectory reader. An empty report for XTC or DCD only means that it found no
TRR-specific fields: it is not a complete audit of their headers, numerical
precision, quantization or all possible information loss. The existing
`trajectory_metadata_losses` reports a separate issue: per-frame step and time
that DCD output cannot preserve.
