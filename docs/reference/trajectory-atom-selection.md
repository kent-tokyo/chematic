# Extracting atoms from a trajectory

Use `AtomSelection` to project ordered frames onto zero-based atom indices.
Output atoms follow the requested index order. Positions, velocities and
forces use the same mapping; the cell, time and step are retained. An empty,
duplicate or out-of-range selection is rejected, as are inconsistent array
lengths or non-finite values in any input frame.

```rust
use chematic_trajectory::selection::AtomSelection;

// `reader` is any iterator of Result<Frame, E>, such as a FrameReader.
// let selection = AtomSelection::new(atom_count, vec![5, 2, 9])?;
// for frame in selection.frames(reader) {
//     let frame = frame?;
//     // Process or write this frame before reading the next one.
// }
```

The adapter does not collect the trajectory. Each call to `next` reads one
input frame and produces at most one projected frame; the caller's reader and
consumer can impose their own buffering. Read errors and projection errors are
distinguishable as `SelectionStreamError::Input` and `::Projection`. After an
error the iterator may be called again, but whether the underlying reader can
continue is specific to that reader.

The indices refer to the input trajectory's atom order. The caller must verify
that correspondence and perform any required periodic unwrapping; the
selection does not infer topology or chemical identity. For an explicit mmCIF
source-row mapping, use `topology::MappedSelection`. A destination format may
be unable to preserve all retained metadata, so inspect the conversion loss
report before writing.

PDB selections can also be mapped explicitly. In Rust, pass a
`chematic_mol::select_pdb_atoms` report and the trajectory-to-PDB row order to
`MappedSelection::from_pdb`. Rows count zero-based ATOM/HETATM records in the
selected single-model PDB input, not PDB serial numbers. The mapping may
contain a subset of source rows but must include every selected row.

In Python, the same operation is available with the `trajectory` feature:

```python
from chematic import TrajectorySelection

# text is the PDB source; entry i in frame_to_row is the PDB source row
# corresponding to atom i in every trajectory frame.
mapping = TrajectorySelection.from_pdb(text, [0, 2], frame_to_row=[2, 1, 0])
selected_frame = mapping.project(frame)
```

The PDB selection rejects metadata loss unless `allow_metadata_loss=True` is
explicitly supplied. Neither parser nor mapping verifies the trajectory's
chemical identity, model correspondence, or atom order. The caller must do so
and unwrap coordinates where needed before analysis.

Python provides `chematic.TrajectoryAtomSelection(atom_count, indices)` with a
`project(frame)` method accepting the same frame dictionaries returned by the
trajectory reader. Apply it to each frame as it is read to avoid collecting
the entire trajectory. The object checks array shapes, not atom identities.
