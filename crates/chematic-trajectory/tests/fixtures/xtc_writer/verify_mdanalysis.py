"""Read CHEMATIC_XTC_EXPORT outputs using MDAnalysis 2.11.0."""
import sys
import numpy as np
from MDAnalysis.coordinates.XTC import XTCReader

for label, n, wide in [('small', 2, False), ('ten', 10, False), ('fifty', 50, False), ('wide', 12, True)]:
    expected = np.array([[i*.137-.2, i*(-.213)+.1, 200000. if wide and i == n-1 else i*.019] for i in range(n)])
    with XTCReader(f'{sys.argv[1]}-{label}.xtc') as reader:
        assert len(reader) == 2 and reader.n_atoms == n
        for ts in reader:
            assert ts.time == 1.25 and ts.data['step'] == 42
            # Quantization is 1000 per nm, or 0.01 Å per step; large
            # values also incur float32 rounding in the independent reader.
            np.testing.assert_allclose(ts.positions, expected, atol=.006 if not wide else .02, rtol=0)
            np.testing.assert_allclose(ts.triclinic_dimensions, [[20,0,0],[2,21,0],[0,0,22]], atol=1e-4)
