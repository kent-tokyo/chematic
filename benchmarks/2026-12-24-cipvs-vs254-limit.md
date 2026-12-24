# CIP Validation Suite VS254: a known limit (2026-12-24)

On the rewrite conditions of the CIP Validation Suite (6,378), chematic gets
6,366 correct (99.81 %) with no flips and no false assignments. The other 12
are all VS254, an inositol-type ring whose drawing was projected from the 3D
record and has two bonds about 1 degree apart at a stereocentre.

chematic reads no configuration there, and keeps doing so by decision: RDKit
and the official InChI software also read this drawing as having no stereo.
Both switch to "no stereo" when the bonds are within about 1.7 degrees. The
suite's own published drawing uses a regular hexagon and is read correctly.
