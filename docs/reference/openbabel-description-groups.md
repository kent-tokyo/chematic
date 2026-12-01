# Open Babel 3.2.1 format object groups

The IDs in each group resolved to the same `OBFormat` object in one local
Open Babel 3.2.1 process. The [flag snapshot](openbabel-321-flags.tsv) and
[probe source](https://github.com/kent-tokyo/chematic/blob/b077d1e77c21a3d2710010c89b77f3b85380c17c/tools/format_audit/openbabel_flags.cpp) record how this
was obtained. Shared object identity does not guarantee identical behavior:
an implementation can inspect the ID, file extension, or file name.

Reproduce by compiling the probe using the command in its source, then feeding
the IDs from the inventory in table order, one ID per line. The TSV's group
numbers are assigned during that run and have meaning only within the same
snapshot. `readable` and `writable` reflect `NOTREADABLE` and `NOTWRITABLE`
flags, not successful conversion or supported chemical features.

For example, `MDFF`, `POSFF`, and `CONTFF` share an object, yet the filename
affects IONS.POT lookup. `cml` and `mrv` share the installed CML object; that
does not establish Marvin XML support. `mdl`/`mol` and `sd`/`sdf` have the
same listing description but resolve to different objects.

| Listing description | IDs resolving to the same object |
|---|---|
| Accelrys/MSI Biosym/Insight II CAR format | `arc`, `car` |
| XCrySDen Structure Format | `axsf`, `xsf` |
| CAChe MolStruct format | `cac`, `cache` |
| Chemical Markup Language | `cml`, `mrv` |
| Gaussian Input | `com`, `gau`, `gjc`, `gjf` |
| VASP format | `CONTCAR`, `POSCAR`, `VASP` |
| MDFF format | `CONTFF`, `MDFF`, `POSFF` |
| Gaussian cube format | `cub`, `cube` |
| Generic Output file format | `dat`, `log`, `out`, `output` |
| DMol3 coordinates format | `dmol`, `outmol` |
| Protein Data Bank format | `ent`, `pdb` |
| FASTA format | `fa`, `fasta`, `fsa` |
| Gaussian formatted checkpoint file format | `fch`, `fchk`, `fck` |
| Gaussian Output | `g03`, `g09`, `g16`, `g92`, `g94`, `g98`, `gal` |
| GAMESS Output | `gam`, `gamess`, `gamout` |
| GAMESS Input | `gamin`, `inp` |
| ShelX format | `ins`, `res` |
| Macromolecular Crystallographic Info | `mcif`, `mmcif` |
| MDL MOL format | `mdl`, `mol` |
| Sybyl Mol2 format | `ml2`, `mol2`, `sy2` |
| MacroModel format | `mmd`, `mmod` |
| Molden format | `mold`, `molden`, `molf` |
| MOPAC Output format | `moo`, `mopout` |
| MOPAC Cartesian format | `mop`, `mopcrt`, `mpc` |
| MDL MOL format | `sd`, `sdf` |
| SMILES format | `smi`, `smiles` |
| Thermo format | `tdd`, `therm` |
