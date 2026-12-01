# Open Babel 3.2.1 format inventory

The installed `obabel -L formats` lists 191 format IDs. The listing identifies read-only and write-only formats; an unannotated entry has not been independently checked for direction. chematic columns copy the [capability matrix](format-capabilities.md) for matching names and IDs. `Unmapped` means the entry has not yet been matched, not that support is absent. Similar names do not establish equivalent data preservation. The FPS entry was verified separately against Open Babel output; see [FPS interchange](fps-interchange.md). The remaining entries are grouped by work area in the [unmapped audit](openbabel-unmapped-audit.md). Open Babel maps `mrv` to CML in this build; it is not evidence that its MRV ID implements the Marvin XML profile.

IDs with identical listing descriptions are collected as [candidate alias groups](openbabel-description-groups.md).
For the original expansion targets, [API and test pointers](openbabel-plan-evidence.md)
identify the actual entry points, fixtures and remaining interoperability limits.
[Core existing-format pointers](openbabel-existing-evidence.md) cover additional
IDs. Other entries below are a capability-level index, not yet a per-ID audit of
public API names and tests.

| Open Babel ID | Format | Open Babel listing | chematic Rust | chematic Python | chematic WASM |
|---|---|---|---|---|---|
| `abinit` | ABINIT Output Format | read-only | unmapped | unmapped | unmapped |
| `acesin` | ACES input format | write-only | unmapped | unmapped | unmapped |
| `acesout` | ACES output format | read-only | unmapped | unmapped | unmapped |
| `acr` | ACR format | read-only | unmapped | unmapped | unmapped |
| `adf` | ADF cartesian input format | write-only | bounded R/W | bounded R/W | bounded R/W |
| `adfband` | ADF Band output format | read-only | unmapped | unmapped | unmapped |
| `adfdftb` | ADF DFTB output format | read-only | unmapped | unmapped | unmapped |
| `adfout` | ADF output format | read-only | R | R | R |
| `alc` | Alchemy format | unannotated | R/W | R/W | R/W |
| `aoforce` | Turbomole AOFORCE output format | read-only | unmapped | unmapped | unmapped |
| `arc` | Accelrys/MSI Biosym/Insight II CAR format | read-only | bounded R/W | bounded R/W | bounded R/W |
| `ascii` | ASCII format | write-only | unmapped | unmapped | unmapped |
| `axsf` | XCrySDen Structure Format | read-only | R/W | R/W | R/W |
| `bgf` | MSI BGF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `box` | Dock 3.5 Box format | unannotated | unmapped | unmapped | unmapped |
| `bs` | Ball and Stick format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `c09out` | Crystal 09 output format | read-only | unmapped | unmapped | unmapped |
| `c3d1` | Chem3D Cartesian 1 format | unannotated | R/W | R/W | R/W |
| `c3d2` | Chem3D Cartesian 2 format | unannotated | R/W | R/W | R/W |
| `cac` | CAChe MolStruct format | write-only | unmapped | unmapped | unmapped |
| `caccrt` | Cacao Cartesian format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `cache` | CAChe MolStruct format | write-only | unmapped | unmapped | unmapped |
| `cacint` | Cacao Internal format | write-only | unmapped | unmapped | unmapped |
| `can` | Canonical SMILES format | unannotated | R/W | R/W | R/W |
| `car` | Accelrys/MSI Biosym/Insight II CAR format | read-only | bounded R/W | bounded R/W | bounded R/W |
| `castep` | CASTEP format | read-only | R | R | R |
| `ccc` | CCC format | read-only | unmapped | unmapped | unmapped |
| `cdjson` | ChemDoodle JSON | unannotated | bounded R/W | bounded R/W | — |
| `cdx` | ChemDraw binary format | read-only | bounded R | bounded R | bounded R |
| `cdxml` | ChemDraw CDXML format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `cht` | Chemtool format | write-only | unmapped | unmapped | unmapped |
| `cif` | Crystallographic Information File | unannotated | R/W | R | — |
| `cjson` | Chemical JSON | unannotated | R/W | R/W | R/W |
| `ck` | ChemKin format | unannotated | unmapped | unmapped | unmapped |
| `cml` | Chemical Markup Language | unannotated | R/W | R/W | R/W |
| `cmlr` | CML Reaction format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `cof` | Culgi object file format | unannotated | unmapped | unmapped | unmapped |
| `com` | Gaussian Input | write-only | R/W | R/W | bounded |
| `confabreport` | Confab report format | write-only | unmapped | unmapped | unmapped |
| `CONFIG` | DL-POLY CONFIG | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `CONTCAR` | VASP format | unannotated | bounded R/W | bounded R/W | — |
| `CONTFF` | MDFF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `copy` | Copy raw text | write-only | unmapped | unmapped | unmapped |
| `crk2d` | Chemical Resource Kit diagram(2D) | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `crk3d` | Chemical Resource Kit 3D format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `csr` | Accelrys/MSI Quanta CSR format | write-only | unmapped | unmapped | unmapped |
| `cssr` | CSD CSSR format | write-only | R/W | R/W | R/W |
| `ct` | ChemDraw Connection Table format | unannotated | unmapped | unmapped | unmapped |
| `cub` | Gaussian cube format | unannotated | R/W | R/W | R/W |
| `cube` | Gaussian cube format | unannotated | R/W | R/W | R/W |
| `dallog` | DALTON output format | read-only | unmapped | unmapped | unmapped |
| `dalmol` | DALTON input format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `dat` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `dmol` | DMol3 coordinates format | unannotated | R/W | R/W | — |
| `dx` | OpenDX cube format for APBS | unannotated | R/W | R/W | R/W |
| `ent` | Protein Data Bank format | unannotated | R/W | R/W | R/W |
| `exyz` | Extended XYZ cartesian coordinates format | unannotated | R/W | R/bounded W | R/W |
| `fa` | FASTA format | unannotated | R/W | R/W | R/W |
| `fasta` | FASTA format | unannotated | R/W | R/W | R/W |
| `fch` | Gaussian formatted checkpoint file format | read-only | R/W | R/W | R/W |
| `fchk` | Gaussian formatted checkpoint file format | read-only | R/W | R/W | R/W |
| `fck` | Gaussian formatted checkpoint file format | read-only | R/W | R/W | R/W |
| `feat` | Feature format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `fh` | Fenske-Hall Z-Matrix format | write-only | unmapped | unmapped | unmapped |
| `fhiaims` | FHIaims XYZ format | unannotated | R/W | R/W | — |
| `fix` | SMILES FIX format | write-only | unmapped | unmapped | unmapped |
| `fps` | FPS text fingerprint format (Dalke) | write-only | bounded R/W | bounded R/W | bounded R/W |
| `fpt` | Fingerprint format | write-only | unmapped | unmapped | unmapped |
| `fract` | Free Form Fractional format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `fs` | Fastsearch format | unannotated | unmapped | unmapped | unmapped |
| `fsa` | FASTA format | unannotated | R/W | R/W | R/W |
| `g03` | Gaussian Output | read-only | R | R | bounded |
| `g09` | Gaussian Output | read-only | R | R | bounded |
| `g16` | Gaussian Output | read-only | R | R | bounded |
| `g92` | Gaussian Output | read-only | R | R | bounded |
| `g94` | Gaussian Output | read-only | R | R | bounded |
| `g98` | Gaussian Output | read-only | R | R | bounded |
| `gal` | Gaussian Output | read-only | R | R | bounded |
| `gam` | GAMESS Output | read-only | R | R | R |
| `gamess` | GAMESS Output | read-only | R | R | R |
| `gamin` | GAMESS Input | unannotated | bounded W | bounded W | — |
| `gamout` | GAMESS Output | read-only | R | R | R |
| `gau` | Gaussian Input | write-only | R/W | R/W | bounded |
| `gjc` | Gaussian Input | write-only | R/W | R/W | bounded |
| `gjf` | Gaussian Input | write-only | R/W | R/W | bounded |
| `got` | GULP format | read-only | unmapped | unmapped | unmapped |
| `gpr` | Ghemical format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `gr96` | GROMOS96 format | write-only | bounded R/W | bounded R/W | bounded R/W |
| `gro` | GRO format | unannotated | bounded R | bounded R | — |
| `gukin` | GAMESS-UK Input | unannotated | unmapped | unmapped | unmapped |
| `gukout` | GAMESS-UK Output | unannotated | unmapped | unmapped | unmapped |
| `gzmat` | Gaussian Z-Matrix Input | unannotated | bounded W | bounded W | — |
| `hin` | HyperChem HIN format | unannotated | bounded R/source W | bounded R/source W | inspect/source W |
| `HISTORY` | DL-POLY HISTORY | read-only | bounded R/W | bounded R/W | bounded R/W |
| `inchi` | InChI format | unannotated | bounded R / optional W | bounded R / optional W | — |
| `inchikey` | InChIKey | write-only | optional W | optional W | — |
| `inp` | GAMESS Input | unannotated | bounded W | bounded W | — |
| `ins` | ShelX format | read-only | R (source W) | R | R |
| `jin` | Jaguar input format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `jout` | Jaguar output format | read-only | R | R | R |
| `k` | Compare molecules using InChI | write-only | unmapped | unmapped | unmapped |
| `ket` | Ketcher KET JSON format | unannotated | bounded R/W | — | — |
| `lmpdat` | The LAMMPS data format | write-only | R/W | R/W | R/W |
| `log` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `lpmd` | LPMD format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `mcdl` | MCDL format | unannotated | unmapped | unmapped | unmapped |
| `mcif` | Macromolecular Crystallographic Info | unannotated | R/W | R/W | R/W |
| `MDFF` | MDFF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `mdl` | MDL MOL format | unannotated | R/W | R/W | R/W |
| `ml2` | Sybyl Mol2 format | unannotated | R/W | R/W | R/W |
| `mmcif` | Macromolecular Crystallographic Info | unannotated | R/W | R/W | R/W |
| `mmd` | MacroModel format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `mmod` | MacroModel format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `mna` | Multilevel Neighborhoods of Atoms (MNA) | write-only | unmapped | unmapped | unmapped |
| `mol` | MDL MOL format | unannotated | R/W | R/W | R/W |
| `mol2` | Sybyl Mol2 format | unannotated | R/W | R/W | R/W |
| `mold` | Molden format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `molden` | Molden format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `molf` | Molden format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `molreport` | Open Babel molecule report | write-only | unmapped | unmapped | unmapped |
| `moo` | MOPAC Output format | read-only | unmapped | unmapped | unmapped |
| `mop` | MOPAC Cartesian format | unannotated | R/W | R/W | — |
| `mopcrt` | MOPAC Cartesian format | unannotated | R/W | R/W | — |
| `mopin` | MOPAC Internal | unannotated | unmapped | unmapped | unmapped |
| `mopout` | MOPAC Output format | read-only | unmapped | unmapped | unmapped |
| `mp` | Molpro input format | write-only | bounded W | bounded W | bounded W |
| `mpc` | MOPAC Cartesian format | unannotated | R/W | R/W | — |
| `mpd` | MolPrint2D format | write-only | unmapped | unmapped | unmapped |
| `mpo` | Molpro output format | read-only | R | R | R |
| `mpqc` | MPQC output format | read-only | unmapped | unmapped | unmapped |
| `mpqcin` | MPQC simplified input format | write-only | unmapped | unmapped | unmapped |
| `mrv` | Chemical Markup Language | unannotated | R/W | R/W | R/W |
| `msi` | Accelrys/MSI Cerius II MSI format | read-only | unmapped | unmapped | unmapped |
| `msms` | M.F. Sanner's MSMS input format | write-only | unmapped | unmapped | unmapped |
| `nul` | Outputs nothing | write-only | unmapped | unmapped | unmapped |
| `nw` | NWChem input format | write-only | bounded R/W | bounded R/W | bounded R/W |
| `nwo` | NWChem output format | read-only | R | R | R |
| `orca` | ORCA output format | read-only | R | R | R |
| `orcainp` | ORCA input format | write-only | W | W | W |
| `out` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `outmol` | DMol3 coordinates format | unannotated | R/W | R/W | — |
| `output` | Generic Output file format | read-only | unmapped | unmapped | unmapped |
| `paint` | Painter format | write-only | unmapped | unmapped | unmapped |
| `pc` | PubChem format | read-only | bounded R/W | bounded R/W | bounded R/W |
| `pcjson` | PubChem JSON | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `pcm` | PCModel Format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `pdb` | Protein Data Bank format | unannotated | R/W | R/W | R/W |
| `pdbqt` | AutoDock PDBQT format | unannotated | R/W | R/W | R/W |
| `png` | PNG 2D depiction | unannotated | optional W | — | — |
| `pointcloud` | Point cloud on VDW surface | write-only | unmapped | unmapped | unmapped |
| `pos` | POS cartesian coordinates format | read-only | bounded R | bounded R | bounded R |
| `POSCAR` | VASP format | unannotated | bounded R/W | bounded R/W | — |
| `POSFF` | MDFF format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `pov` | POV-Ray input format | write-only | unmapped | unmapped | unmapped |
| `pqr` | PQR format | unannotated | R/W | R/W | R/W |
| `pqs` | Parallel Quantum Solutions format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `prep` | Amber Prep format | read-only | unmapped | unmapped | unmapped |
| `pwscf` | PWscf format | read-only | R | R | R |
| `qcin` | Q-Chem input format | write-only | bounded R/W | bounded R/W | bounded R/W |
| `qcout` | Q-Chem output format | read-only | R | R | R |
| `report` | Open Babel report format | write-only | unmapped | unmapped | unmapped |
| `res` | ShelX format | read-only | R (source W) | R | R |
| `rinchi` | RInChI | write-only | unmapped | unmapped | unmapped |
| `rsmi` | Reaction SMILES format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `rxn` | MDL RXN format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `sd` | MDL MOL format | unannotated | R/W | R/W | R/W |
| `sdf` | MDL MOL format | unannotated | R/W | R/W | R/W |
| `siesta` | SIESTA format | read-only | unmapped | unmapped | unmapped |
| `smi` | SMILES format | unannotated | R/W | R/W | R/W |
| `smiles` | SMILES format | unannotated | R/W | R/W | R/W |
| `smy` | SMILES format using Smiley parser | read-only | R/W | R/W | R/W |
| `stl` | STL 3D-printing format | write-only | unmapped | unmapped | unmapped |
| `svg` | SVG 2D depiction | write-only | W | W | W |
| `sy2` | Sybyl Mol2 format | unannotated | R/W | R/W | R/W |
| `t41` | ADF TAPE41 format | read-only | unmapped | unmapped | unmapped |
| `tdd` | Thermo format | unannotated | unmapped | unmapped | unmapped |
| `text` | Read and write raw text | unannotated | unmapped | unmapped | unmapped |
| `therm` | Thermo format | unannotated | unmapped | unmapped | unmapped |
| `tmol` | TurboMole Coordinate format | unannotated | bounded R/W | bounded R/W | — |
| `txt` | Title format | unannotated | unmapped | unmapped | unmapped |
| `txyz` | Tinker XYZ format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `unixyz` | UniChem XYZ format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `VASP` | VASP format | unannotated | bounded R/W | bounded R/W | — |
| `vmol` | ViewMol format | unannotated | bounded R/W | bounded R/W | bounded R/W |
| `wln` | Wiswesser Line Notation | read-only | unmapped | unmapped | unmapped |
| `xed` | XED format | write-only | unmapped | unmapped | unmapped |
| `xml` | General XML format | read-only | unmapped | unmapped | unmapped |
| `xsf` | XCrySDen Structure Format | read-only | R/W | R/W | R/W |
| `xyz` | XYZ cartesian coordinates format | unannotated | R/W | R/bounded W | R/W |
| `yob` | YASARA.org YOB format | unannotated | unmapped | unmapped | unmapped |
| `zin` | ZINDO input format | write-only | unmapped | unmapped | unmapped |
