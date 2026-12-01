# Open Babel 3.2.1 format inventory

The `obabel -L formats` direction is recorded by the installed 3.2.1 build. Candidate source matches are pointers for review, not a semantic support claim. Every entry requires review against read/write direction, bindings and preservation tests. The separately assessed additions are recorded in the capability matrix.

| Open Babel ID | Open Babel name | Directions | Candidate Rust source paths |
|---|---|---|---|
| `abinit` | ABINIT Output Format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `acesin` | ACES input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `acesout` | ACES output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `acr` | ACR format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `adf` | ADF cartesian input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `adfband` | ADF Band output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `adfdftb` | ADF DFTB output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `adfout` | ADF output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `alc` | Alchemy format | No exact API identifier match; inspect format-specific modules manually. |
| `aoforce` | Turbomole AOFORCE output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `arc` | Accelrys/MSI Biosym/Insight II CAR format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `ascii` | ASCII format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `axsf` | XCrySDen Structure Format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `bgf` | MSI BGF format | `crates/chematic-wasm/src/bgf.rs`, `crates/chematic-py/src/formats.rs`, `crates/chematic-py/src/formats/registration.rs` |
| `box` | Dock 3.5 Box format | No exact API identifier match; inspect format-specific modules manually. |
| `bs` | Ball and Stick format | No exact API identifier match; inspect format-specific modules manually. |
| `c09out` | Crystal 09 output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `c3d1` | Chem3D Cartesian 1 format | No exact API identifier match; inspect format-specific modules manually. |
| `c3d2` | Chem3D Cartesian 2 format | No exact API identifier match; inspect format-specific modules manually. |
| `cac` | CAChe MolStruct format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `caccrt` | Cacao Cartesian format | No exact API identifier match; inspect format-specific modules manually. |
| `cache` | CAChe MolStruct format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `cacint` | Cacao Internal format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `can` | Canonical SMILES format | No exact API identifier match; inspect format-specific modules manually. |
| `car` | Accelrys/MSI Biosym/Insight II CAR format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `castep` | CASTEP format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `ccc` | CCC format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `cdjson` | ChemDoodle JSON | `crates/chematic-py/src/formats/cdjson.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/cdjson.rs` |
| `cdx` | ChemDraw binary format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `cdxml` | ChemDraw CDXML format | `crates/chematic-wasm/src/tests.rs`, `crates/chematic-wasm/src/mol_io/common_formats.rs`, `crates/chematic-py/src/mol_methods/identity.rs` |
| `cht` | Chemtool format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `cif` | Crystallographic Information File | `crates/chematic-py/src/lammps.rs`, `crates/chematic-py/src/volumetric.rs`, `crates/chematic-py/src/formats/materials.rs` |
| `cjson` | Chemical JSON | `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-wasm/src/tests.rs`, `crates/chematic-py/src/mol_methods/fingerprints.rs` |
| `ck` | ChemKin format | No exact API identifier match; inspect format-specific modules manually. |
| `cml` | Chemical Markup Language | `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-wasm/src/tests.rs`, `crates/chematic-wasm/src/mol_io/common_formats.rs` |
| `cmlr` | CML Reaction format | `crates/chematic-wasm/src/cml_reaction.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/cml.rs` |
| `cof` | Culgi object file format | No exact API identifier match; inspect format-specific modules manually. |
| `com` | Gaussian Input [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `confabreport` | Confab report format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `CONFIG` | DL-POLY CONFIG | No exact API identifier match; inspect format-specific modules manually. |
| `CONTCAR` | VASP format | `crates/chematic-crystal/src/poscar.rs`, `crates/chematic-crystal/src/lib.rs`, `crates/chematic-crystal/src/poscar_boundary_contract_tests.rs` |
| `CONTFF` | MDFF format | `crates/chematic-wasm/src/mdff.rs`, `crates/chematic-py/src/formats/mdff.rs`, `crates/chematic-py/src/formats/registration.rs` |
| `copy` | Copy raw text [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `crk2d` | Chemical Resource Kit diagram(2D) | No exact API identifier match; inspect format-specific modules manually. |
| `crk3d` | Chemical Resource Kit 3D format | No exact API identifier match; inspect format-specific modules manually. |
| `csr` | Accelrys/MSI Quanta CSR format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `cssr` | CSD CSSR format [Write-only] | `crates/chematic-wasm/src/cssr.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/cssr.rs` |
| `ct` | ChemDraw Connection Table format | No exact API identifier match; inspect format-specific modules manually. |
| `cub` | Gaussian cube format | No exact API identifier match; inspect format-specific modules manually. |
| `cube` | Gaussian cube format | `crates/chematic-wasm/src/format_io.rs`, `crates/chematic-py/src/volumetric.rs`, `crates/chematic-mol/src/lib.rs` |
| `dallog` | DALTON output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `dalmol` | DALTON input format | No exact API identifier match; inspect format-specific modules manually. |
| `dat` | Generic Output file format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `dmol` | DMol3 coordinates format | No exact API identifier match; inspect format-specific modules manually. |
| `dx` | OpenDX cube format for APBS | No exact API identifier match; inspect format-specific modules manually. |
| `ent` | Protein Data Bank format | No exact API identifier match; inspect format-specific modules manually. |
| `exyz` | Extended XYZ cartesian coordinates format | `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/exyz.rs`, `crates/chematic-mol/src/lib.rs` |
| `fa` | FASTA format | No exact API identifier match; inspect format-specific modules manually. |
| `fasta` | FASTA format | No exact API identifier match; inspect format-specific modules manually. |
| `fch` | Gaussian formatted checkpoint file format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `fchk` | Gaussian formatted checkpoint file format [Read-only] | `crates/chematic-wasm/src/fchk.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/fchk.rs` |
| `fck` | Gaussian formatted checkpoint file format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `feat` | Feature format | No exact API identifier match; inspect format-specific modules manually. |
| `fh` | Fenske-Hall Z-Matrix format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `fhiaims` | FHIaims XYZ format | `crates/chematic-py/src/formats/fhiaims.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/lib.rs` |
| `fix` | SMILES FIX format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `fps` | FPS text fingerprint format (Dalke) [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `fpt` | Fingerprint format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `fract` | Free Form Fractional format | `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/fract.rs`, `crates/chematic-mol/src/lib.rs` |
| `fs` | Fastsearch format | No exact API identifier match; inspect format-specific modules manually. |
| `fsa` | FASTA format | No exact API identifier match; inspect format-specific modules manually. |
| `g03` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `g09` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `g16` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `g92` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `g94` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `g98` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gal` | Gaussian Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gam` | GAMESS Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gamess` | GAMESS Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gamin` | GAMESS Input | No exact API identifier match; inspect format-specific modules manually. |
| `gamout` | GAMESS Output [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gau` | Gaussian Input [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gjc` | Gaussian Input [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gjf` | Gaussian Input [Write-only] | `crates/chematic-py/src/formats.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/lib.rs` |
| `got` | GULP format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `gpr` | Ghemical format | `crates/chematic-py/src/formats/gpr.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/lib.rs` |
| `gr96` | GROMOS96 format [Write-only] | `crates/chematic-py/src/formats/gromos96.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/gromos96.rs` |
| `gro` | GRO format | `crates/chematic-py/src/formats/gro_lammps.rs`, `crates/chematic-py/src/formats/gro.rs`, `crates/chematic-mol/src/lib.rs` |
| `gukin` | GAMESS-UK Input | No exact API identifier match; inspect format-specific modules manually. |
| `gukout` | GAMESS-UK Output | No exact API identifier match; inspect format-specific modules manually. |
| `gzmat` | Gaussian Z-Matrix Input | `crates/chematic-py/src/formats/gzmat.rs`, `crates/chematic-mol/src/lib.rs`, `crates/chematic-mol/src/gzmat.rs` |
| `hin` | HyperChem HIN format | No exact API identifier match; inspect format-specific modules manually. |
| `HISTORY` | DL-POLY HISTORY [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `inchi` | InChI format | `crates/chematic-inchi/src/parser_boundary_contract_tests.rs`, `crates/chematic-inchi/src/lib.rs`, `crates/chematic-inchi/src/parser.rs` |
| `inchikey` | InChIKey [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `inp` | GAMESS Input | No exact API identifier match; inspect format-specific modules manually. |
| `ins` | ShelX format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `jin` | Jaguar input format | `crates/chematic-wasm/src/jaguar_input.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/jaguar_input.rs` |
| `jout` | Jaguar output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `k` | Compare molecules using InChI [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `ket` | Ketcher KET JSON format | `crates/chematic-mol/src/lib.rs`, `crates/chematic-mol/src/format_limit_contract_tests.rs`, `crates/chematic-mol/src/ket.rs` |
| `lmpdat` | The LAMMPS data format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `log` | Generic Output file format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `lpmd` | LPMD format | `crates/chematic-py/src/formats/lpmd.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-mol/src/lpmd.rs` |
| `mcdl` | MCDL format | No exact API identifier match; inspect format-specific modules manually. |
| `mcif` | Macromolecular Crystallographic Info | No exact API identifier match; inspect format-specific modules manually. |
| `MDFF` | MDFF format | `crates/chematic-wasm/src/mdff.rs`, `crates/chematic-py/src/formats/mdff.rs`, `crates/chematic-py/src/formats/registration.rs` |
| `mdl` | MDL MOL format | No exact API identifier match; inspect format-specific modules manually. |
| `ml2` | Sybyl Mol2 format | No exact API identifier match; inspect format-specific modules manually. |
| `mmcif` | Macromolecular Crystallographic Info | `crates/chematic-wasm/src/format_io.rs`, `crates/chematic-wasm/src/tests.rs`, `crates/chematic-py/src/formats/materials.rs` |
| `mmd` | MacroModel format | No exact API identifier match; inspect format-specific modules manually. |
| `mmod` | MacroModel format | No exact API identifier match; inspect format-specific modules manually. |
| `mna` | Multilevel Neighborhoods of Atoms (MNA) [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mol` | MDL MOL format | `crates/chematic-smarts/src/tests.rs`, `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-wasm/src/tests.rs` |
| `mol2` | Sybyl Mol2 format | `crates/chematic-wasm/src/tests.rs`, `crates/chematic-wasm/src/mol_io/common_formats.rs`, `crates/chematic-py/src/formats.rs` |
| `mold` | Molden format | No exact API identifier match; inspect format-specific modules manually. |
| `molden` | Molden format | `crates/chematic-wasm/src/molden.rs`, `crates/chematic-py/src/formats.rs`, `crates/chematic-py/src/formats/molden.rs` |
| `molf` | Molden format | No exact API identifier match; inspect format-specific modules manually. |
| `molreport` | Open Babel molecule report [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `moo` | MOPAC Output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mop` | MOPAC Cartesian format | No exact API identifier match; inspect format-specific modules manually. |
| `mopcrt` | MOPAC Cartesian format | No exact API identifier match; inspect format-specific modules manually. |
| `mopin` | MOPAC Internal | No exact API identifier match; inspect format-specific modules manually. |
| `mopout` | MOPAC Output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mp` | Molpro input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mpc` | MOPAC Cartesian format | No exact API identifier match; inspect format-specific modules manually. |
| `mpd` | MolPrint2D format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mpo` | Molpro output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mpqc` | MPQC output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mpqcin` | MPQC simplified input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `mrv` | Chemical Markup Language | `crates/chematic-py/src/formats.rs`, `crates/chematic-py/src/mol_methods/identity.rs`, `crates/chematic-mol/src/mrv.rs` |
| `msi` | Accelrys/MSI Cerius II MSI format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `msms` | M.F. Sanner's MSMS input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `nul` | Outputs nothing [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `nw` | NWChem input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `nwo` | NWChem output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `orca` | ORCA output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `orcainp` | ORCA input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `out` | Generic Output file format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `outmol` | DMol3 coordinates format | No exact API identifier match; inspect format-specific modules manually. |
| `output` | Generic Output file format [Read-only] | `crates/chematic-cli/src/dispatch.rs`, `crates/chematic-cli/src/main.rs`, `crates/chematic-cli/src/tests.rs` |
| `paint` | Painter format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `pc` | PubChem format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `pcjson` | PubChem JSON | `crates/chematic-wasm/src/pubchem_json.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/pubchem_json.rs` |
| `pcm` | PCModel Format | No exact API identifier match; inspect format-specific modules manually. |
| `pdb` | Protein Data Bank format | `crates/chematic-wasm/src/mol_3d.rs`, `crates/chematic-wasm/src/workflow.rs`, `crates/chematic-wasm/src/mol_io.rs` |
| `pdbqt` | AutoDock PDBQT format | `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-wasm/src/tests.rs`, `crates/chematic-wasm/src/mol_io/common_formats.rs` |
| `png` | PNG 2D depiction | No exact API identifier match; inspect format-specific modules manually. |
| `pointcloud` | Point cloud on VDW surface [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `pos` | POS cartesian coordinates format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `POSCAR` | VASP format | `crates/chematic-py/src/crystal.rs`, `crates/chematic-crystal/src/poscar.rs`, `crates/chematic-crystal/src/lib.rs` |
| `POSFF` | MDFF format | `crates/chematic-wasm/src/mdff.rs`, `crates/chematic-py/src/formats/mdff.rs`, `crates/chematic-py/src/formats/registration.rs` |
| `pov` | POV-Ray input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `pqr` | PQR format | `crates/chematic-wasm/src/format_io.rs`, `crates/chematic-py/src/formats/materials.rs`, `crates/chematic-py/src/formats/pqr_pdbqt.rs` |
| `pqs` | Parallel Quantum Solutions format | No exact API identifier match; inspect format-specific modules manually. |
| `prep` | Amber Prep format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `pwscf` | PWscf format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `qcin` | Q-Chem input format [Write-only] | `crates/chematic-wasm/src/qchem_input.rs`, `crates/chematic-py/src/formats.rs`, `crates/chematic-py/src/formats/qchem_input.rs` |
| `qcout` | Q-Chem output format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `report` | Open Babel report format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `res` | ShelX format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `rinchi` | RInChI [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `rsmi` | Reaction SMILES format | No exact API identifier match; inspect format-specific modules manually. |
| `rxn` | MDL RXN format | No exact API identifier match; inspect format-specific modules manually. |
| `sd` | MDL MOL format | No exact API identifier match; inspect format-specific modules manually. |
| `sdf` | MDL MOL format | `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-mol/src/lib.rs`, `crates/chematic-mol/src/stream_boundary_contract_tests.rs` |
| `siesta` | SIESTA format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `smi` | SMILES format | No exact API identifier match; inspect format-specific modules manually. |
| `smiles` | SMILES format | `crates/chematic-smarts/src/mol_query.rs`, `crates/chematic-smiles/src/smi_file.rs`, `crates/chematic-smiles/src/parser.rs` |
| `smy` | SMILES format using Smiley parser [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `stl` | STL 3D-printing format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `svg` | SVG 2D depiction [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `sy2` | Sybyl Mol2 format | No exact API identifier match; inspect format-specific modules manually. |
| `t41` | ADF TAPE41 format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `tdd` | Thermo format | No exact API identifier match; inspect format-specific modules manually. |
| `text` | Read and write raw text | No exact API identifier match; inspect format-specific modules manually. |
| `therm` | Thermo format | No exact API identifier match; inspect format-specific modules manually. |
| `tmol` | TurboMole Coordinate format | No exact API identifier match; inspect format-specific modules manually. |
| `txt` | Title format | No exact API identifier match; inspect format-specific modules manually. |
| `txyz` | Tinker XYZ format | No exact API identifier match; inspect format-specific modules manually. |
| `unixyz` | UniChem XYZ format | `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/unixyz.rs`, `crates/chematic-mol/src/lib.rs` |
| `VASP` | VASP format | No exact API identifier match; inspect format-specific modules manually. |
| `vmol` | ViewMol format | No exact API identifier match; inspect format-specific modules manually. |
| `wln` | Wiswesser Line Notation [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `xed` | XED format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
| `xml` | General XML format [Read-only] | No exact API identifier match; inspect format-specific modules manually. |
| `xsf` | XCrySDen Structure Format [Read-only] | `crates/chematic-wasm/src/xsf.rs`, `crates/chematic-py/src/formats/registration.rs`, `crates/chematic-py/src/formats/xsf.rs` |
| `xyz` | XYZ cartesian coordinates format | `crates/chematic-wasm/src/mol_io.rs`, `crates/chematic-wasm/src/tests.rs`, `crates/chematic-py/src/io.rs` |
| `yob` | YASARA.org YOB format | No exact API identifier match; inspect format-specific modules manually. |
| `zin` | ZINDO input format [Write-only] | No exact API identifier match; inspect format-specific modules manually. |
