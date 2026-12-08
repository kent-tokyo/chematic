"""Generate a skewed XSF datagrid with ASE 3.30.0 and NumPy."""
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.io import write

atoms = Atoms('CO', positions=[[0, 0, 0], [1, 0, 0]], cell=[[3,0,0],[1,4,0],[0,0,5]], pbc=True)
data = np.fromfunction(lambda i,j,k: 100*i + 10*j + k, (2,3,4), dtype=float)
spans = np.array([[2,0,0],[1,4,0],[0,0,6]], dtype=float)
write(Path(__file__).with_name('ase.xsf'), atoms, format='xsf', data=data, origin=[1.,2.,3.], span_vectors=spans)
