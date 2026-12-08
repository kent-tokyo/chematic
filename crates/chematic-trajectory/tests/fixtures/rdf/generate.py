"""Generate reference with MDAnalysis 2.11.0 distances, not chematic."""
from pathlib import Path
import numpy as np
from MDAnalysis.lib.distances import distance_array

points = np.array([[0.2, 0.3, 0.4], [3.0, 3.5, 3.2],
                   [9.5, 0.4, 0.5], [2.8, 2.9, 3.0], [6.0, 6.0, 6.0]])
a, b = points[:2], points[2:]
dist = distance_array(a, b, box=np.array([10, 10, 10, 90, 90, 90], dtype=np.float32))
counts, _ = np.histogram(dist, bins=np.arange(5.))
shell = 4 * np.pi / 3 * (np.arange(1, 5.) ** 3 - np.arange(4.) ** 3)
g = counts / (6 * shell / 1000)
Path(__file__).with_name('reference.txt').write_text(' '.join(map(str, counts)) + '\n' + ' '.join(f'{x:.15g}' for x in g) + '\n')
