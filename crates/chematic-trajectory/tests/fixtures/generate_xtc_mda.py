"""Generate XTC boundary fixtures with MDAnalysis 2.11.0 / libmdaxdr."""
import json
from pathlib import Path

import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

root = Path(__file__).parent
oracle = {}
for n in (9, 10, 11):
    path = root / f"mda-{n}.xtc"
    rng = np.random.default_rng(4100 + n)
    with XTCFile(str(path), "w") as writer:
        for i in range(4):
            xyz = (rng.normal(size=(n, 3)) * 0.8 + i * 0.02).astype(np.float32)
            writer.write(xyz, np.diag([4., 5., 6.]).astype(np.float32), i * 50, i * 0.5, 1000.)
    with XTCFile(str(path)) as reader:
        oracle[str(n)] = [
            {"positions": (f.x.astype(np.float64) * 10).tolist(), "step": f.step, "time": f.time}
            for f in reader
        ]
(root / "mda-boundary.json").write_text(json.dumps(oracle, indent=2) + "\n")
