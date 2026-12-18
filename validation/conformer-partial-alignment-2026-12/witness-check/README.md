# Independent checks of three new symmetry outcomes

For IDs 11, 27 and 112, a diagnostic build records the actual atom mapping
and both coordinate sets whenever a candidate is pruned as a duplicate. The
instrumented output hashes match the corresponding candidate results in the
parent directory. An unpruned run provides coordinates of all ten attempts,
allowing each trace to be associated with its attempt and representative.

Using RDKit 2025.09.3 to independently build the explicit-hydrogen graphs,
`verify.py` checks atom-indexed element, charge, isotope and bond order
against Chematic and verifies each mapping is a bijection preserving that
graph. It then uses NumPy 2.5.3 SVD to compute an independent proper-rotation,
all-atom RMSD. All 23 pruned attempts (7, 8 and 8 respectively) have a valid
checked witness below 0.5 Å. The maximum absolute difference from
Chematic's reported witness RMSD was 3.89e-16 Å; the largest independently
computed witness RMSD was 0.496992 Å. `captured.json.gz` retains the
coordinates and mappings; `results.json` contains the verified values.

This confirms those positive duplicate witnesses, not the absence of other
valid mappings for retained conformers or full correctness of the pruning
bound. These inputs have no specified stereocenters; the graph check is not
a general stereochemistry oracle. An exploratory RDKit search capped at
10,000 automorphisms did not find a witness for these pairs. Since each graph
has more than 100,000 mappings, that capped result cannot disprove the
recorded witnesses and is not an exhaustive reference.

The diagnostic wheel was built from commit
`a165f410a58272e151ac795fa17180e9316aed90` plus the decompressed
`trace.patch.gz`; its SHA-256 is
`c1452cb8f0166fb0081879b854d278ae8f0087db3aead2c23f6ae6a552373250`.
The patch only emits successful witness data to stderr when
`CHEMATIC_TRACE_WITNESS` is set; it is not part of production code. With that
wheel, RDKit and NumPy installed, replay verification of the capture:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python \
  validation/conformer-partial-alignment-2026-12/witness-check/verify.py
```

To regenerate the capture, decompress `trace.patch.gz`, apply it to that
commit, build the diagnostic wheel, reverse the patch, and run
`capture.py /tmp/captured.json` with the wheel installed. Compress the
capture with `gzip -n` before running the verifier.
