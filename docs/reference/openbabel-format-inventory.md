# Open Babel 3.2.1 format inventory

The `obabel -L formats` direction is recorded by the installed 3.2.1 build. Candidate source matches are pointers for review, not a semantic support claim. Every entry requires review against read/write direction, bindings and preservation tests. The separately assessed additions are recorded in the capability matrix.

| Open Babel ID | Open Babel name | Directions | Candidate Rust source paths |
|---|---|---|---|
| `abinit` | ABINIT Output Format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `acesin` | ACES input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `acesout` | ACES output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `acr` | ACR format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `adf` | ADF cartesian input format [Write-only] | \| Open Babel ADF (`adf`) \| — \| W \| W \| Open Babel ADF Cartesian record with total charge and unpaired spins \| |
| `adfband` | ADF Band output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `adfdftb` | ADF DFTB output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `adfout` | ADF output format [Read-only] | \| [ADF output (`adfout`)](adf-output.md) \| R \| R \| R \| `ATOMS` table, optimization steps, step and bonding energies, charge and multiplicity; no bonds; no writer \| |
| `alc` | Alchemy format | \| [Alchemy (`alc`)](alchemy.md) \| R/W \| R/W \| R/W \| Typed atoms with charges and typed bonds; Open Babel columns, byte-identical rewrite \| |
| `aoforce` | Turbomole AOFORCE output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `arc` | Accelrys/MSI Biosym/Insight II CAR format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `ascii` | ASCII format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `axsf` | XCrySDen Structure Format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `bgf` | MSI BGF format | No exact matrix entry; inspect candidate source paths. |
| `box` | Dock 3.5 Box format | No exact matrix entry; inspect candidate source paths. |
| `bs` | Ball and Stick format | No exact matrix entry; inspect candidate source paths. |
| `c09out` | Crystal 09 output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `c3d1` | Chem3D Cartesian 1 format | \| [Chem3D Cartesian (`c3d1`, `c3d2`)](chem3d.md) \| R/W \| R/W \| R/W \| Atoms with type numbers and neighbor lists; Open Babel columns, byte-identical rewrite; no bond orders \| |
| `c3d2` | Chem3D Cartesian 2 format | \| [Chem3D Cartesian (`c3d1`, `c3d2`)](chem3d.md) \| R/W \| R/W \| R/W \| Atoms with type numbers and neighbor lists; Open Babel columns, byte-identical rewrite; no bond orders \| |
| `cac` | CAChe MolStruct format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `caccrt` | Cacao Cartesian format | No exact matrix entry; inspect candidate source paths. |
| `cache` | CAChe MolStruct format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `cacint` | Cacao Internal format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `can` | Canonical SMILES format | No exact matrix entry; inspect candidate source paths. |
| `car` | Accelrys/MSI Biosym/Insight II CAR format [Read-only] | \| [Biosym / Materials Studio CAR (`car`)](biosym-car.md) \| R/W \| R/W \| R/W \| Header, PBC cell, molecules of atoms with residue, potential type, element and charge; Materials Studio columns \| |
| `castep` | CASTEP format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `ccc` | CCC format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `cdjson` | ChemDoodle JSON | No exact matrix entry; inspect candidate source paths. |
| `cdx` | ChemDraw binary format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `cdxml` | ChemDraw CDXML format | No exact matrix entry; inspect candidate source paths. |
| `cht` | Chemtool format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `cif` | Crystallographic Information File | No exact matrix entry; inspect candidate source paths. |
| `cjson` | Chemical JSON | No exact matrix entry; inspect candidate source paths. |
| `ck` | ChemKin format | No exact matrix entry; inspect candidate source paths. |
| `cml` | Chemical Markup Language | No exact matrix entry; inspect candidate source paths. |
| `cmlr` | CML Reaction format | \| CML Reaction (`cmlr`) \| bounded R/W \| bounded R/W \| bounded R/W \| Single-step molecular graph; unrepresented coordinates and metadata refuse \| |
| `cof` | Culgi object file format | No exact matrix entry; inspect candidate source paths. |
| `com` | Gaussian Input [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `confabreport` | Confab report format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `CONFIG` | DL-POLY CONFIG | No exact matrix entry; inspect candidate source paths. |
| `CONTCAR` | VASP format | No exact matrix entry; inspect candidate source paths. |
| `CONTFF` | MDFF format | \| MDFF (`POSFF`, `CONTFF`) \| bounded R/W \| bounded R/W \| bounded R/W \| Cartesian/fractional coordinates and cells, optional per-type IONS.POT through separate API \| |
| `copy` | Copy raw text [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `crk2d` | Chemical Resource Kit diagram(2D) | No exact matrix entry; inspect candidate source paths. |
| `crk3d` | Chemical Resource Kit 3D format | No exact matrix entry; inspect candidate source paths. |
| `csr` | Accelrys/MSI Quanta CSR format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `cssr` | CSD CSSR format [Write-only] | \| [CSSR (`cssr`)](cssr.md) \| R/W \| R/W \| R/W \| Cell, space-group text, titles, fractional or Cartesian atoms with neighbor lists and charges; CCDC columns \| |
| `ct` | ChemDraw Connection Table format | No exact matrix entry; inspect candidate source paths. |
| `cub` | Gaussian cube format | No exact matrix entry; inspect candidate source paths. |
| `cube` | Gaussian cube format | No exact matrix entry; inspect candidate source paths. |
| `dallog` | DALTON output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `dalmol` | DALTON input format | No exact matrix entry; inspect candidate source paths. |
| `dat` | Generic Output file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `dmol` | DMol3 coordinates format | No exact matrix entry; inspect candidate source paths. |
| `dx` | OpenDX cube format for APBS | No exact matrix entry; inspect candidate source paths. |
| `ent` | Protein Data Bank format | No exact matrix entry; inspect candidate source paths. |
| `exyz` | Extended XYZ cartesian coordinates format | No exact matrix entry; inspect candidate source paths. |
| `fa` | FASTA format | No exact matrix entry; inspect candidate source paths. |
| `fasta` | FASTA format | No exact matrix entry; inspect candidate source paths. |
| `fch` | Gaussian formatted checkpoint file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `fchk` | Gaussian formatted checkpoint file format [Read-only] | \| [Gaussian formatted checkpoint (`fchk`)](gaussian-fchk.md) \| R/W \| R/W \| R/W \| Every section kept, reals as source tokens, byte-identical round trip; geometry in Å; no bonds \| |
| `fck` | Gaussian formatted checkpoint file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `feat` | Feature format | No exact matrix entry; inspect candidate source paths. |
| `fh` | Fenske-Hall Z-Matrix format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `fhiaims` | FHIaims XYZ format | No exact matrix entry; inspect candidate source paths. |
| `fix` | SMILES FIX format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `fps` | FPS text fingerprint format (Dalke) [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `fpt` | Fingerprint format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `fract` | Free Form Fractional format | \| Free Form Fractional (`fract`) \| bounded R/W \| bounded R/W \| bounded R/W \| [Single-cell decimal/uncertainty record](fract-preservation.md); CLI also available \| |
| `fs` | Fastsearch format | No exact matrix entry; inspect candidate source paths. |
| `fsa` | FASTA format | No exact matrix entry; inspect candidate source paths. |
| `g03` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `g09` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `g16` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `g92` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `g94` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `g98` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `gal` | Gaussian Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `gam` | GAMESS Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `gamess` | GAMESS Output [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `gamin` | GAMESS Input | No exact matrix entry; inspect candidate source paths. |
| `gamout` | GAMESS Output [Read-only] | \| [GAMESS / Firefly output (`gamout`)](gamess-output.md) \| R \| R \| R \| Input geometry, every optimization step with its SCF energy, charge and multiplicity; no bonds; no writer \| |
| `gau` | Gaussian Input [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `gjc` | Gaussian Input [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `gjf` | Gaussian Input [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `got` | GULP format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `gpr` | Ghemical format | \| Ghemical (`gpr`) \| bounded R/W \| bounded R/W \| bounded R/W \| [Version 100, one nm coordinate set and optional partial charges](gpr-preservation.md); CLI also available \| |
| `gr96` | GROMOS96 format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `gro` | GRO format | No exact matrix entry; inspect candidate source paths. |
| `gukin` | GAMESS-UK Input | No exact matrix entry; inspect candidate source paths. |
| `gukout` | GAMESS-UK Output | No exact matrix entry; inspect candidate source paths. |
| `gzmat` | Gaussian Z-Matrix Input | No exact matrix entry; inspect candidate source paths. |
| `hin` | HyperChem HIN format | No exact matrix entry; inspect candidate source paths. |
| `HISTORY` | DL-POLY HISTORY [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `inchi` | InChI format | No exact matrix entry; inspect candidate source paths. |
| `inchikey` | InChIKey [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `inp` | GAMESS Input | No exact matrix entry; inspect candidate source paths. |
| `ins` | ShelX format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `jin` | Jaguar input format | \| Jaguar input (`jin`) \| bounded R/W \| bounded R/W \| bounded R/W \| Cartesian `&zmat` and selected `&gen` keywords, checked charge and multiplicity \| |
| `jout` | Jaguar output format [Read-only] | \| [Jaguar output (`jout`)](jaguar-output.md) \| R \| R \| R \| Input, symmetrized, step and final geometries with SCF energies, LMP2, charge and multiplicity; no bonds; no writer \| |
| `k` | Compare molecules using InChI [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `ket` | Ketcher KET JSON format | No exact matrix entry; inspect candidate source paths. |
| `lmpdat` | The LAMMPS data format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `log` | Generic Output file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `lpmd` | LPMD format | No exact matrix entry; inspect candidate source paths. |
| `mcdl` | MCDL format | No exact matrix entry; inspect candidate source paths. |
| `mcif` | Macromolecular Crystallographic Info | No exact matrix entry; inspect candidate source paths. |
| `MDFF` | MDFF format | No exact matrix entry; inspect candidate source paths. |
| `mdl` | MDL MOL format | No exact matrix entry; inspect candidate source paths. |
| `ml2` | Sybyl Mol2 format | No exact matrix entry; inspect candidate source paths. |
| `mmcif` | Macromolecular Crystallographic Info | No exact matrix entry; inspect candidate source paths. |
| `mmd` | MacroModel format | No exact matrix entry; inspect candidate source paths. |
| `mmod` | MacroModel format | No exact matrix entry; inspect candidate source paths. |
| `mna` | Multilevel Neighborhoods of Atoms (MNA) [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `mol` | MDL MOL format | No exact matrix entry; inspect candidate source paths. |
| `mol2` | Sybyl Mol2 format | No exact matrix entry; inspect candidate source paths. |
| `mold` | Molden format | No exact matrix entry; inspect candidate source paths. |
| `molden` | Molden format | No exact matrix entry; inspect candidate source paths. |
| `molf` | Molden format | No exact matrix entry; inspect candidate source paths. |
| `molreport` | Open Babel molecule report [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `moo` | MOPAC Output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `mop` | MOPAC Cartesian format | No exact matrix entry; inspect candidate source paths. |
| `mopcrt` | MOPAC Cartesian format | No exact matrix entry; inspect candidate source paths. |
| `mopin` | MOPAC Internal | No exact matrix entry; inspect candidate source paths. |
| `mopout` | MOPAC Output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `mp` | Molpro input format [Write-only] | \| Molpro input (`mp`) \| — \| W \| W \| Angstrom Cartesian geometry declaration \| |
| `mpc` | MOPAC Cartesian format | No exact matrix entry; inspect candidate source paths. |
| `mpd` | MolPrint2D format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `mpo` | Molpro output format [Read-only] | \| [Molpro output (`mpo`)](molpro-output.md) \| R \| R \| R \| `ATOMIC COORDINATES` and optimization geometries, every `!` energy line, charge and multiplicity; no bonds; no writer \| |
| `mpqc` | MPQC output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `mpqcin` | MPQC simplified input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `mrv` | Chemical Markup Language | No exact matrix entry; inspect candidate source paths. |
| `msi` | Accelrys/MSI Cerius II MSI format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `msms` | M.F. Sanner's MSMS input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `nul` | Outputs nothing [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `nw` | NWChem input format [Write-only] | \| NWChem input (`nw`), Cartesian GEOMETRY block \| bounded R/W \| bounded R/W \| bounded R/W \| [Units, center tags and nuclear attributes](nwchem-geometry.md); full calculation decks refuse \| |
| `nwo` | NWChem output format [Read-only] | \| [NWChem output (`nwo`)](nwchem-output.md) \| R \| R \| R \| Every geometry table with its SCF/DFT energy, total energies, gradient tables, charge and multiplicity; no bonds; no writer \| |
| `orca` | ORCA output format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `orcainp` | ORCA input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `out` | Generic Output file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `outmol` | DMol3 coordinates format | No exact matrix entry; inspect candidate source paths. |
| `output` | Generic Output file format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `paint` | Painter format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `pc` | PubChem format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `pcjson` | PubChem JSON | \| [PubChem compound JSON (`pcjson`)](pubchem-json.md) \| R \| R \| R \| Numeric or named enum codes; atoms, charges, isotopes, radicals, bond orders, all conformers, source object kept; molecule without stereo; no writer \|; \| PubChem compound JSON (`pcjson`) \| bounded R/W \| bounded R/W \| bounded R/W \| Existing conformer-coordinate editing with source metadata retention \| |
| `pcm` | PCModel Format | No exact matrix entry; inspect candidate source paths. |
| `pdb` | Protein Data Bank format | No exact matrix entry; inspect candidate source paths. |
| `pdbqt` | AutoDock PDBQT format | No exact matrix entry; inspect candidate source paths. |
| `png` | PNG 2D depiction | No exact matrix entry; inspect candidate source paths. |
| `pointcloud` | Point cloud on VDW surface [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `pos` | POS cartesian coordinates format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `POSCAR` | VASP format | No exact matrix entry; inspect candidate source paths. |
| `POSFF` | MDFF format | \| MDFF (`POSFF`, `CONTFF`) \| bounded R/W \| bounded R/W \| bounded R/W \| Cartesian/fractional coordinates and cells, optional per-type IONS.POT through separate API \| |
| `pov` | POV-Ray input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `pqr` | PQR format | No exact matrix entry; inspect candidate source paths. |
| `pqs` | Parallel Quantum Solutions format | No exact matrix entry; inspect candidate source paths. |
| `prep` | Amber Prep format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `pwscf` | PWscf format [Read-only] | \| [Quantum ESPRESSO pw.x output (`pwscf`)](pwscf-output.md) \| R \| R \| R \| Every configuration of every run with cell, energy, forces and stress; Å; no bonds; no writer \| |
| `qcin` | Q-Chem input format [Write-only] | \| Q-Chem input (`qcin`) \| W \| W \| W \| Cartesian atoms in angstroms, charge, multiplicity and REM lines. `INPUT_BOHR` overrides refuse \| |
| `qcout` | Q-Chem output format [Read-only] | \| [Q-Chem output (`qcout`)](qchem-output.md) \| R \| R \| R \| Every orientation frame with its SCF energy, charge and multiplicity; no bonds; no writer \| |
| `report` | Open Babel report format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `res` | ShelX format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `rinchi` | RInChI [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `rsmi` | Reaction SMILES format | No exact matrix entry; inspect candidate source paths. |
| `rxn` | MDL RXN format | No exact matrix entry; inspect candidate source paths. |
| `sd` | MDL MOL format | No exact matrix entry; inspect candidate source paths. |
| `sdf` | MDL MOL format | No exact matrix entry; inspect candidate source paths. |
| `siesta` | SIESTA format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `smi` | SMILES format | No exact matrix entry; inspect candidate source paths. |
| `smiles` | SMILES format | No exact matrix entry; inspect candidate source paths. |
| `smy` | SMILES format using Smiley parser [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `stl` | STL 3D-printing format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `svg` | SVG 2D depiction [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `sy2` | Sybyl Mol2 format | No exact matrix entry; inspect candidate source paths. |
| `t41` | ADF TAPE41 format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `tdd` | Thermo format | No exact matrix entry; inspect candidate source paths. |
| `text` | Read and write raw text | No exact matrix entry; inspect candidate source paths. |
| `therm` | Thermo format | No exact matrix entry; inspect candidate source paths. |
| `tmol` | TurboMole Coordinate format | No exact matrix entry; inspect candidate source paths. |
| `txt` | Title format | No exact matrix entry; inspect candidate source paths. |
| `txyz` | Tinker XYZ format | \| [Tinker XYZ (`txyz`)](tinker-xyz.md) \| bounded R/W \| bounded R/W \| bounded R/W \| Single typed frame with explicit connectivity and optional cell; no bond-order perception \| |
| `unixyz` | UniChem XYZ format | \| UniChem XYZ (`unixyz`) \| bounded R/W \| bounded R/W \| bounded R/W \| [Single-record title, atomic numbers and exact coordinate decimals](unixyz-preservation.md); CLI also available \| |
| `VASP` | VASP format | No exact matrix entry; inspect candidate source paths. |
| `vmol` | ViewMol format | \| ViewMol (`vmol`) \| bounded R/W \| bounded R/W \| bounded R/W \| [Raw unit factor, fixed axes, title and explicit Angstrom projection](viewmol-preservation.md); CLI also available \| |
| `wln` | Wiswesser Line Notation [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `xed` | XED format [Write-only] | No exact matrix entry; inspect candidate source paths. |
| `xml` | General XML format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `xsf` | XCrySDen Structure Format [Read-only] | No exact matrix entry; inspect candidate source paths. |
| `xyz` | XYZ cartesian coordinates format | No exact matrix entry; inspect candidate source paths. |
| `yob` | YASARA.org YOB format | No exact matrix entry; inspect candidate source paths. |
| `zin` | ZINDO input format [Write-only] | No exact matrix entry; inspect candidate source paths. |
