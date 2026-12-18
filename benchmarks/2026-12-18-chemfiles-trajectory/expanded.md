# Expanded trajectory fixture comparison

This exploratory comparison covers 53 distinct byte hashes from three existing test suites, not 53 independent simulations. It includes malformed and intentionally unsupported inputs. Chematic was built from PR #2282 commit `047b7929ddcdf60bb4c45fe026ca9a0780f1d8bc` (unreleased 1.3.9), with DCD `auto` cell decoding. The reference is Python chemfiles 0.10.4. See `expanded-results.json` for environment, input hashes, frame counts, errors, and per-file differences.

Inputs were obtained separately and are not redistributed here:

* MDAnalysisTests 2.11.0, source archive SHA-256 `5edeb5b01805da728b202aa8d2b5974a37f1005ab1fe0150ed7d59702d2ea`, 21 files.
* [chemfiles/tests-data](https://github.com/chemfiles/tests-data/tree/1bad409f515c7da958ac8a372b525941b9f4e3c2), commit `1bad409f515c7da958ac8a372b525941b9f4e3c2`, 22 files outside `bad` directories. Its README states CC0.
* [MDTraj test archive](https://github.com/mdtraj/mdtraj/blob/6e1a2ee1f36e8d410ef1d7837748bfdc6a97d09e/tests/data.tar.gz), archive SHA-256 `26a427b97020f2831dd863ccc00e1b4b752584b834fa7896a1bfb81ec5b2ab79`, 10 files. Archive fixture provenance was not independently established.

Run `python expanded.py mda=/path/to/MDAnalysisTests/data chemfiles=/path/to/tests-data mdtraj=/path/to/extracted-mdtraj > expanded-results.json` with the indicated builds installed. Chemfiles is independently opened and read even if Chematic rejects a file. Compare positions in angstroms and cell-vector Gram matrices in square angstroms. This does not compare velocities, forces, times, topology, or correctness against the producing simulator.

Both libraries read all frames in 46 files (3,384 frames), with matching frame counts and array shapes. Four chemfiles fixtures were rejected by Chematic only, one MDAnalysis fixture by chemfiles only, and two inputs by both. The largest position difference was 0.25 Å in `xtc/large_diff.xtc`; the largest cell Gram matrix difference was 9.716643 Å² in `dcd/triclinic-octane-vectors.dcd`. Two XTC files differed on whether a zero/infinite cell is present. The maximum is a raw absolute difference, without judging relative error or identifying a correct decoder. The fixture set is not an independent holdout and the results do not establish general compatibility or performance.
