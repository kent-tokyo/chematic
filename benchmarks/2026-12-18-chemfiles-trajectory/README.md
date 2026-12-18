# Exploratory trajectory reads with chemfiles 0.10.4

This comparison reads all 21 XTC, TRR and DCD files in the MDAnalysisTests 2.11.0 source archive. The archive SHA-256 is `5edeb5b01805da728b202103aa8d2b5974a37f1005ab1fe0150ed7d59702d2ea`. The corpus overlaps the prior trajectory validation and is not an independent holdout. Per-file hashes and outcomes are in `results.json`.

The run used a local chematic 1.3.9 wheel built from commit `3d42552c7`, SHA-256 `6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`, chemfiles 0.10.4, NumPy 2.5.3 and Python 3.13 on macOS arm64. Both libraries receive the same files. Chematic reads complete files in memory and uses cosine DCD cell angles by default. On DCD failure the script also tries explicitly specified degrees. Chemfiles exposes lattice vectors as columns and chematic as rows, so cell comparison uses their Gram matrices.

Both libraries returned equal frame and atom counts for 18 files, totaling 482 frames. Maximum coordinate difference was 1.06e-5 Å and maximum difference in compared cell Gram matrices was 2.28e-13 Å². In `xyz_random_walk.xtc`, chematic represents the all-zero matrix as a present cell while chemfiles represents it as an infinite cell. This difference is recorded separately.

Chematic rejected `empty.dcd` as truncated and `tip125_tric_C36.dcd` with invalid cell angles under both attempted conventions. For `coordinates/test.dcd`, chematic read with explicit degrees while chemfiles rejected the header on this host. Chemfiles is not called on files that chematic rejects, so this record does not establish its behavior on those files. Chemfiles warned that the `adk_dims.dcd` header advertises 500 frames while 98 are present. Details are in the JSON.

Run `python compare.py PATH_TO_MDAnalysisTests/data > results.json` with the versions above. This record does not test 50 files, speed, memory, writing, topology, force fields, all metadata, or browser behavior. Those remain open.
