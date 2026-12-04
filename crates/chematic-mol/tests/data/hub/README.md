# Conversion hub fixtures

Inputs for `src/hub/tests_fixtures.rs`.

| Files | Source |
|---|---|
| `water.*`, `nh3.adfout`, `co-.mopac.out`, `dvb_opt.xtb.out`, `dvb_gopt.dalton.out`, `water.g09.fchk` | cclib regression data (BSD-3-Clause), <https://github.com/cclib/cclib/tree/master/data> |
| `dvb_gopt.gamess-uk.out` | cclib `GAMESS-UK/basicGAMESS-UK8.0/dvb_gopt_ks.out`, cut to the banner and the first two geometries |
| `small.castep`, `relax.pwscf.out` | copies of the inline outputs in `src/castep/tests.rs` and `src/pwscf/tests.rs` |
| `ma.sdf`, `ions.xyz`, `ma-cell.car` | methyl acrylate and small ions, 3D coordinates from Open Babel 3.1.0 `--gen3d`; the cell of `ma-cell.car` is made up |
| `ma.ob.*`, `cell.ob.*` | `ma.sdf` / `ma-cell.car` written by Open Babel 3.1.0 (`obabel ma.sdf -o<id>`); includes dalmol, gzmat, pcm, pcjson, orcainp, lmpdat, mdff, mmd, cdjson, fract, lpmd |
| `1ubq.pdb` | wwPDB entry 1UBQ (CC0), ATOM/HETATM records only |
| `cod-9015328.cif` | Crystallography Open Database entry 9015328 (CC0) |
| `cbz.prepi`, `cbz.prepc`, `cbz.msi` | 2-ammoniopropyl 4-chlorobenzoate (RDKit 2026.09.3 embed + MMFF), written as antechamber-style Amber PREP (GAFF-like types, Gasteiger charges) and as a Cerius2 MSI model by our own scripts |
