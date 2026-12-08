"""Generate bounded MRC maps using mrcfile 1.5.4 and NumPy 2.5.5."""
from pathlib import Path
import numpy as np
import mrcfile

root = Path(__file__).parent
for code in ("i1", "<i2", "<u2", "<f4", ">i2", ">u2", ">f4"):
    name = code.replace("<", "le-").replace(">", "be-")
    with mrcfile.new(root / (name + ".mrc"), overwrite=True) as f:
        f.set_data(np.arange(24, dtype=code).reshape(4, 3, 2))
        f.header.mx, f.header.my, f.header.mz = 3, 4, 2
        f.header.cella = (6., 12., 8.)
        f.header.cellb = (90., 90., 90.)
        f.header.mapc, f.header.mapr, f.header.maps = 3, 1, 2
        f.header.nxstart, f.header.nystart, f.header.nzstart = 1, 2, 3
        f.header.origin = (10., 20., 30.)
