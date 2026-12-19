# Reading four-dimensional DCD

Some DCD files contain a fourth coordinate record. Its meaning and units are
specific to the producing program; it is preserved as stored and is not assumed
to be a Cartesian coordinate. The normal three-dimensional trajectory readers
reject these files rather than silently dropping the fourth record.

Python reads frames sequentially from a path, keeping one frame in memory:

```python
from chematic import DcdFourDimensionalReader

with DcdFourDimensionalReader('simulation.dcd', dcd_cell_angles='cosines') as frames:
    for frame in frames:
        positions = frame['positions']  # NumPy array, shape (atoms, 3), Å
        fourth = frame['fourth']        # NumPy array, shape (atoms,)
        cell = frame['cell']            # 3x3 NumPy array in Å, or None
```

The reader is a single-pass iterator. Closing it, exiting the context manager,
or reaching EOF releases the file. The default atom and frame limits are the
same as the other Python streaming reader. DCD cell conventions are `cosines`,
`degrees`, `charmm-matrix`, and heuristic `auto`; specify the source convention
when known because `auto` may misclassify ambiguous data.

In a trajectory-enabled WebAssembly build, a complete byte buffer can be read:

```js
const frames = JSON.parse(read_dcd_four_dimensional_json(bytes, 'cosines'));
console.log(frames[0].positions, frames[0].fourth, frames[0].cell);
```

The WASM API bounds input and output by its configured output limit and returns
an error if that limit is exceeded. It materializes the complete JSON result;
use Python or Rust streaming for large files. Both APIs reject files without a
fourth record and files combining fourth coordinates with fixed atoms. They do
not provide fourth-coordinate writing or indexed/chunked 4D access.
