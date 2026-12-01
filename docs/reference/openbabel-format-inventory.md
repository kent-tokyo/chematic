# Open Babel 3.2.1 format inventory

The installed `obabel -L formats` lists 191 format IDs. The listing identifies read-only and write-only formats; an unannotated entry has not been independently checked for direction. chematic columns copy the [capability matrix](format-capabilities.md) for matching names and IDs. `Unmapped` means the entry has not yet been matched, not that support is absent. Similar names do not establish equivalent data preservation.

| Open Babel ID | Format | Open Babel listing | chematic Rust | chematic Python | chematic WASM |
|---|---|---|---|---|---|
| `abinit` | ABINIT Output Format | read-only | unmapped | unmapped | unmapped |
| `acesin` | ACES input format | write-only | unmapped | unmapped | unmapped |
| `acesout` | ACES output format | read-only | unmapped | unmapped | unmapped |
| `acr` | ACR format | read-only | unmapped | unmapped | unmapped |
| `adf` | ADF cartesian input format | write-only | W | W | W |
| `adfband` | ADF Band output format | read-only | unmapped | unmapped | unmapped |
| `adfdftb` | ADF DFTB output format | read-only | unmapped | unmapped | unmapped |
| `adfout` | ADF output format | read-only | R | R | R |
| `alc` | Alchemy format | unannotated | R/W | R/W | R/W |
| `aoforce` | Turbomole AOFORCE output format | read-only | unmapped | unmapped | unmapped |
| `arc` | Accelrys/MSI Biosym/Insight II CAR format | read-only | unmapped | unmapped | unmapped |
| `ascii` | ASCII format | write-only | unmapped | unmapped | unmapped |
| `axsf` | XCrySDen Structure Format | read-only | unmapped | unmapped | unmapped |
| `bgf` | MSI BGF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `box` | Dock 3.5 Box format | unannotated | unmapped | unmapped | unmapped |
| `bs` | Ball and Stick format | unannotated | unmapped | unmapped | unmapped |
| `c09out` | Crystal 09 output format | read-only | unmapped | unmapped | unmapped |
| `c3d1` | Chem3D Cartesian 1 format | unannotated | R/W | R/W | R/W |
| `c3d2` | Chem3D Cartesian 2 format | unannotated | R/W | R/W | R/W |
| `cac` | CAChe MolStruct format | write-only | unmapped | unmapped | unmapped |
| `caccrt` | Cacao Cartesian format | unannotated | unmapped | unmapped | unmapped |
| `cache` | CAChe MolStruct format | write-only | unmapped | unmapped | unmapped |
| `cacint` | Cacao Internal format | write-only | unmapped | unmapped | unmapped |
| `can` | Canonical SMILES format | unannotated | R/W | R/W | R/W |
| `car` | Accelrys/MSI Biosym/Insight II CAR format | read-only | R/W | R/W | R/W |
| `castep` | CASTEP format | read-only | R | R | R |
| `ccc` | CCC format | read-only | unmapped | unmapped | unmapped |
| `cdjson` | ChemDoodle JSON | unannotated | bounded R/W | bounded R/W | — |
| `cdx` | ChemDraw binary format | read-only | unmapped | unmapped | unmapped |
| `cdxml` | ChemDraw CDXML format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `cht` | Chemtool format | write-only | unmapped | unmapped | unmapped |
| `cif` | Crystallographic Information File | unannotated | R/W | R | — |
| `cjson` | Chemical JSON | unannotated | R/W | R/W | R/W |
| `ck` | ChemKin format | unannotated | unmapped | unmapped | unmapped |
| `cml` | Chemical Markup Language | unannotated | R/W | R/W | R/W |
| `cmlr` | CML Reaction format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `cof` | Culgi object file format | unannotated | unmapped | unmapped | unmapped |
| `com` | Gaussian Input | write-only | unmapped | unmapped | unmapped |
| `confabreport` | Confab report format | write-only | unmapped | unmapped | unmapped |
| `CONFIG` | DL-POLY CONFIG | unannotated | unmapped | unmapped | unmapped |
| `CONTCAR` | VASP format | unannotated | unmapped | unmapped | unmapped |
| `CONTFF` | MDFF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `copy` | Copy raw text | write-only | unmapped | unmapped | unmapped |
| `crk2d` | Chemical Resource Kit diagram(2D) | unannotated | unmapped | unmapped | unmapped |
| `crk3d` | Chemical Resource Kit 3D format | unannotated | unmapped | unmapped | unmapped |
| `csr` | Accelrys/MSI Quanta CSR format | write-only | unmapped | unmapped | unmapped |
| `cssr` | CSD CSSR format | write-only | R/W | R/W | R/W |
| `ct` | ChemDraw Connection Table format | unannotated | unmapped | unmapped | unmapped |
| `cub` | Gaussian cube format | unannotated | R/W | R/W | R/W |
| `cube` | Gaussian cube format | unannotated | R/W | R/W | R/W |
| `dallog` | DALTON output format | read-only | unmapped | unmapped | unmapped |
| `dalmol` | DALTON input format | unannotated | unmapped | unmapped | unmapped |
| `dat` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `dmol` | DMol3 coordinates format | unannotated | unmapped | unmapped | unmapped |
| `dx` | OpenDX cube format for APBS | unannotated | R/W | R/W | R/W |
| `ent` | Protein Data Bank format | unannotated | R/W | R/W | R/W |
| `exyz` | Extended XYZ cartesian coordinates format | unannotated | R/W | R/bounded W | R/W |
| `fa` | FASTA format | unannotated | R/W | R/W | R/W |
| `fasta` | FASTA format | unannotated | R/W | R/W | R/W |
| `fch` | Gaussian formatted checkpoint file format | read-only | unmapped | unmapped | unmapped |
| `fchk` | Gaussian formatted checkpoint file format | read-only | R/W | R/W | R/W |
| `fck` | Gaussian formatted checkpoint file format | read-only | unmapped | unmapped | unmapped |
| `feat` | Feature format | unannotated | unmapped | unmapped | unmapped |
| `fh` | Fenske-Hall Z-Matrix format | write-only | unmapped | unmapped | unmapped |
| `fhiaims` | FHIaims XYZ format | unannotated | unmapped | unmapped | unmapped |
| `fix` | SMILES FIX format | write-only | unmapped | unmapped | unmapped |
| `fps` | FPS text fingerprint format (Dalke) | write-only | unmapped | unmapped | unmapped |
| `fpt` | Fingerprint format | write-only | unmapped | unmapped | unmapped |
| `fract` | Free Form Fractional format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `fs` | Fastsearch format | unannotated | unmapped | unmapped | unmapped |
| `fsa` | FASTA format | unannotated | R/W | R/W | R/W |
| `g03` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `g09` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `g16` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `g92` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `g94` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `g98` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `gal` | Gaussian Output | read-only | unmapped | unmapped | unmapped |
| `gam` | GAMESS Output | read-only | unmapped | unmapped | unmapped |
| `gamess` | GAMESS Output | read-only | unmapped | unmapped | unmapped |
| `gamin` | GAMESS Input | unannotated | unmapped | unmapped | unmapped |
| `gamout` | GAMESS Output | read-only | R | R | R |
| `gau` | Gaussian Input | write-only | unmapped | unmapped | unmapped |
| `gjc` | Gaussian Input | write-only | unmapped | unmapped | unmapped |
| `gjf` | Gaussian Input | write-only | unmapped | unmapped | unmapped |
| `got` | GULP format | read-only | unmapped | unmapped | unmapped |
| `gpr` | Ghemical format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `gr96` | GROMOS96 format | write-only | unmapped | unmapped | unmapped |
| `gro` | GRO format | unannotated | unmapped | unmapped | unmapped |
| `gukin` | GAMESS-UK Input | unannotated | unmapped | unmapped | unmapped |
| `gukout` | GAMESS-UK Output | unannotated | unmapped | unmapped | unmapped |
| `gzmat` | Gaussian Z-Matrix Input | unannotated | unmapped | unmapped | unmapped |
| `hin` | HyperChem HIN format | unannotated | bounded R/source W | bounded R/source W | inspect/source W |
| `HISTORY` | DL-POLY HISTORY | read-only | unmapped | unmapped | unmapped |
| `inchi` | InChI format | unannotated | unmapped | unmapped | unmapped |
| `inchikey` | InChIKey | write-only | unmapped | unmapped | unmapped |
| `inp` | GAMESS Input | unannotated | unmapped | unmapped | unmapped |
| `ins` | ShelX format | read-only | R (source W) | R | R |
| `jin` | Jaguar input format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `jout` | Jaguar output format | read-only | R | R | R |
| `k` | Compare molecules using InChI | write-only | unmapped | unmapped | unmapped |
| `ket` | Ketcher KET JSON format | unannotated | unmapped | unmapped | unmapped |
| `lmpdat` | The LAMMPS data format | write-only | unmapped | unmapped | unmapped |
| `log` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `lpmd` | LPMD format | unannotated | unmapped | unmapped | unmapped |
| `mcdl` | MCDL format | unannotated | unmapped | unmapped | unmapped |
| `mcif` | Macromolecular Crystallographic Info | unannotated | unmapped | unmapped | unmapped |
| `MDFF` | MDFF format | unannotated | unmapped | unmapped | unmapped |
| `mdl` | MDL MOL format | unannotated | unmapped | unmapped | unmapped |
| `ml2` | Sybyl Mol2 format | unannotated | unmapped | unmapped | unmapped |
| `mmcif` | Macromolecular Crystallographic Info | unannotated | unmapped | unmapped | unmapped |
| `mmd` | MacroModel format | unannotated | unmapped | unmapped | unmapped |
| `mmod` | MacroModel format | unannotated | unmapped | unmapped | unmapped |
| `mna` | Multilevel Neighborhoods of Atoms (MNA) | write-only | unmapped | unmapped | unmapped |
| `mol` | MDL MOL format | unannotated | unmapped | unmapped | unmapped |
| `mol2` | Sybyl Mol2 format | unannotated | R/W | R/W | R/W |
| `mold` | Molden format | unannotated | unmapped | unmapped | unmapped |
| `molden` | Molden format | unannotated | unmapped | unmapped | unmapped |
| `molf` | Molden format | unannotated | unmapped | unmapped | unmapped |
| `molreport` | Open Babel molecule report | write-only | unmapped | unmapped | unmapped |
| `moo` | MOPAC Output format | read-only | unmapped | unmapped | unmapped |
| `mop` | MOPAC Cartesian format | unannotated | unmapped | unmapped | unmapped |
| `mopcrt` | MOPAC Cartesian format | unannotated | unmapped | unmapped | unmapped |
| `mopin` | MOPAC Internal | unannotated | unmapped | unmapped | unmapped |
| `mopout` | MOPAC Output format | read-only | unmapped | unmapped | unmapped |
| `mp` | Molpro input format | write-only | W | W | W |
| `mpc` | MOPAC Cartesian format | unannotated | unmapped | unmapped | unmapped |
| `mpd` | MolPrint2D format | write-only | unmapped | unmapped | unmapped |
| `mpo` | Molpro output format | read-only | R | R | R |
| `mpqc` | MPQC output format | read-only | unmapped | unmapped | unmapped |
| `mpqcin` | MPQC simplified input format | write-only | unmapped | unmapped | unmapped |
| `mrv` | Chemical Markup Language | unannotated | unmapped | unmapped | unmapped |
| `msi` | Accelrys/MSI Cerius II MSI format | read-only | unmapped | unmapped | unmapped |
| `msms` | M.F. Sanner's MSMS input format | write-only | unmapped | unmapped | unmapped |
| `nul` | Outputs nothing | write-only | unmapped | unmapped | unmapped |
| `nw` | NWChem input format | write-only | bounded R/W | bounded R/W | bounded R/W |
| `nwo` | NWChem output format | read-only | R | R | R |
| `orca` | ORCA output format | read-only | unmapped | unmapped | unmapped |
| `orcainp` | ORCA input format | write-only | unmapped | unmapped | unmapped |
| `out` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `outmol` | DMol3 coordinates format | unannotated | unmapped | unmapped | unmapped |
| `output` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `paint` | Painter format | write-only | unmapped | unmapped | unmapped |
| `pc` | PubChem format | read-only | unmapped | unmapped | unmapped |
| `pcjson` | PubChem JSON | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `pcm` | PCModel Format | unannotated | unmapped | unmapped | unmapped |
| `pdb` | Protein Data Bank format | unannotated | R/W | R/W | R/W |
| `pdbqt` | AutoDock PDBQT format | unannotated | R/W | R/W | R/W |
| `png` | PNG 2D depiction | unannotated | unmapped | unmapped | unmapped |
| `pointcloud` | Point cloud on VDW surface | write-only | unmapped | unmapped | unmapped |
| `pos` | POS cartesian coordinates format | read-only | unmapped | unmapped | unmapped |
| `POSCAR` | VASP format | unannotated | unmapped | unmapped | unmapped |
| `POSFF` | MDFF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `pov` | POV-Ray input format | write-only | unmapped | unmapped | unmapped |
| `pqr` | PQR format | unannotated | R/W | R/W | R/W |
| `pqs` | Parallel Quantum Solutions format | unannotated | unmapped | unmapped | unmapped |
| `prep` | Amber Prep format | read-only | unmapped | unmapped | unmapped |
| `pwscf` | PWscf format | read-only | R | R | R |
| `qcin` | Q-Chem input format | write-only | W | W | W |
| `qcout` | Q-Chem output format | read-only | R | R | R |
| `report` | Open Babel report format | write-only | unmapped | unmapped | unmapped |
| `res` | ShelX format | read-only | R (source W) | R | R |
| `rinchi` | RInChI | write-only | unmapped | unmapped | unmapped |
| `rsmi` | Reaction SMILES format | unannotated | unmapped | unmapped | unmapped |
| `rxn` | MDL RXN format | unannotated | unmapped | unmapped | unmapped |
| `sd` | MDL MOL format | unannotated | unmapped | unmapped | unmapped |
| `sdf` | MDL MOL format | unannotated | unmapped | unmapped | unmapped |
| `siesta` | SIESTA format | read-only | unmapped | unmapped | unmapped |
| `smi` | SMILES format | unannotated | R/W | R/W | R/W |
| `smiles` | SMILES format | unannotated | unmapped | unmapped | unmapped |
| `smy` | SMILES format using Smiley parser | read-only | unmapped | unmapped | unmapped |
| `stl` | STL 3D-printing format | write-only | unmapped | unmapped | unmapped |
| `svg` | SVG 2D depiction | write-only | unmapped | unmapped | unmapped |
| `sy2` | Sybyl Mol2 format | unannotated | unmapped | unmapped | unmapped |
| `t41` | ADF TAPE41 format | read-only | unmapped | unmapped | unmapped |
| `tdd` | Thermo format | unannotated | unmapped | unmapped | unmapped |
| `text` | Read and write raw text | unannotated | unmapped | unmapped | unmapped |
| `therm` | Thermo format | unannotated | unmapped | unmapped | unmapped |
| `tmol` | TurboMole Coordinate format | unannotated | unmapped | unmapped | unmapped |
| `txt` | Title format | unannotated | unmapped | unmapped | unmapped |
| `txyz` | Tinker XYZ format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `unixyz` | UniChem XYZ format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `VASP` | VASP format | unannotated | unmapped | unmapped | unmapped |
| `vmol` | ViewMol format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `wln` | Wiswesser Line Notation | read-only | unmapped | unmapped | unmapped |
| `xed` | XED format | write-only | unmapped | unmapped | unmapped |
| `xml` | General XML format | read-only | unmapped | unmapped | unmapped |
| `xsf` | XCrySDen Structure Format | read-only | unmapped | unmapped | unmapped |
| `xyz` | XYZ cartesian coordinates format | unannotated | R/W | R/bounded W | R/W |
| `yob` | YASARA.org YOB format | unannotated | unmapped | unmapped | unmapped |
| `zin` | ZINDO input format | write-only | unmapped | unmapped | unmapped |
