"""chematic descriptors and fingerprints in Polars and Arrow.

pip install chematic numpy polars pyarrow
python examples/polars_arrow.py
"""

import chematic
import numpy as np
import polars as pl
import pyarrow as pa

smiles = ["CCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O"]

# One row of descriptors per input, in input order.
frame = pl.DataFrame(chematic.bulk.descriptors(smiles), infer_schema_length=None)
frame = frame.insert_column(0, pl.Series("smiles", smiles))
print(frame.select("smiles", "mw", "logp", "tpsa"))

# ECFP4 as a fixed-size list column: 2048 values of 0 or 1 per molecule.
bits = chematic.bulk.ecfp4(smiles)
fingerprints = pa.FixedSizeListArray.from_arrays(pa.array(bits.ravel()), bits.shape[1])
table = frame.to_arrow().append_column("ecfp4", fingerprints)
print(table.num_rows, "rows,", table.schema.field("ecfp4").type)

# And back to NumPy.
again = table["ecfp4"].combine_chunks().values.to_numpy(zero_copy_only=False)
assert np.array_equal(again.reshape(bits.shape), bits)
