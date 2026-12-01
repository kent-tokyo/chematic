# Existing format API and test pointers

This is a partial audit of entries in the [Open Babel inventory](openbabel-format-inventory.md).
The entry points below are Rust exports from `chematic_mol` unless stated
otherwise. Linked tests establish their stated cases; they do not establish
equivalence for every option or file covered by the Open Babel ID. The
[capability matrix](format-capabilities.md) records the binding directions.

| Open Babel IDs | Corresponding chematic entry points | Evidence and boundaries |
|---|---|---|
| `arc`, `car` | `parse_biosym_car`, `write_biosym_car` | [CAR reference](biosym-car.md) records fixtures and single-frame boundary; multi-frame ARC trajectories are refused. |
| `cml`, `mrv` | `parse_cml`, `write_cml` | [CML retention tests](../../crates/chematic-mol/tests/cml_common_retention.rs). In the inventoried Open Babel build `mrv` reports CML; this does not establish support for Marvin XML. |
| `com`, `gau`, `gjc`, `gjf` | `parse_gjf`, `write_gjf`, `parse_gjf_source_document`, `write_gjf_source_document` | [Cartesian reader](../../crates/chematic-mol/tests/gjf_cartesian.rs), [writer](../../crates/chematic-mol/tests/gjf_cartesian_write.rs), and [source retention](../../crates/chematic-mol/tests/gjf_source_retention.rs) tests cover distinct operations; source re-emission is not arbitrary edited-deck preservation. |
| `g03`, `g09`, `g16`, `g92`, `g94`, `g98`, `gal` | `parse_gaussian_log` | [Gaussian log contract](../../crates/chematic-mol/tests/gaussian_log_contract.rs); same listing description does not establish coverage of every program version or log dialect. |
| `mdl`, `mol` | `parse_mol`, `write_mol`, `parse_mol_v3000`, `write_mol_v3000` | [MOL/SDF matrix](format-capabilities.md); the checked and source routes have different retention guarantees. |
| `sd`, `sdf` | `SdfRecordReader`, `write_sdf_record`, `roundtrip_sdf_source` | [SDF source-document tests](../../crates/chematic-mol/tests/sdf_source_document.rs); exact-source re-emission and edited molecule writing are distinct. |
| `ml2`, `mol2`, `sy2` | `parse_mol2_record`, `write_mol2_record`, `Mol2SourceReader` | [MOL2 numeric preservation tests](../../crates/chematic-mol/tests/mol2_numeric_preservation.rs); exact-source routes and reconstructed records differ. |
| `xyz` | `parse_xyz`, `write_xyz`, `write_xyz_checked` | [XYZ symbol tests](../../crates/chematic-mol/tests/xyz_symbol_case.rs); plain XYZ does not encode bonds. |
| `fch`, `fchk`, `fck` | `parse_fchk`, `write_fchk` | [FCHK tests](../../crates/chematic-mol/src/fchk/tests.rs) distinguish source-token retention and validated edits; [format reference](gaussian-fchk.md) describes the geometry and source boundaries. |
| `pqs` | `parse_pqs`, `write_pqs` | [PQS contract](../../crates/chematic-mol/tests/pqs_contract.rs) checks the Cartesian profile; calculation execution is not verified. |
| `dalmol` | `parse_dalton_input`, `write_dalton_input` | [DALTON contract](../../crates/chematic-mol/tests/dalton_input_contract.rs); molecular geometry profile, not general calculation input. |
| `crk2d`, `crk3d` | `parse_crk`, `write_crk` | [CRK contract](../../crates/chematic-mol/tests/crk_contract.rs); dimensional variants share these entry points. |
| `bs` | `parse_ball_stick`, `write_ball_stick` | [Ball and Stick contract](../../crates/chematic-mol/tests/ball_stick_contract.rs); see its fixture-specific limits. |
| `caccrt` | `parse_cacao`, `write_cacao` | [Cacao contract](../../crates/chematic-mol/tests/cacao_contract.rs) covers Cartesian records, not `cacint` internal coordinates. |
| `mmd`, `mmod` | `parse_macromodel`, `write_macromodel` | [MacroModel contract](../../crates/chematic-mol/tests/macromodel_contract.rs) covers the documented fixed-column record subset. |
| `pcm` | `parse_pcmodel`, `write_pcmodel` | [PCModel contract](../../crates/chematic-mol/tests/pcmodel_contract.rs) covers explicit ATOMTYPES 1 and charges. |
| `feat` | `parse_feat`, `write_feat` | [Feature contract](../../crates/chematic-mol/tests/feat_contract.rs) covers one coordinate frame. |
| `pos` | `parse_pos` | [POS contract](../../crates/chematic-mol/tests/pos_contract.rs); read only, with units left uninterpreted. |
| `pc` | `parse_pubchem_xml`, `write_pubchem_xml` | [PubChem XML writer contract](../../crates/chematic-mol/tests/pubchem_xml_write_contract.rs); coordinate edits use a retained source document. |
| `fps` | `chematic_fp::fps::FpsReader`, `chematic_fp::fps::FpsWriter` | [Open Babel FPS contract](../../crates/chematic-fp/tests/openbabel_fps_contract.rs); record interchange does not imply fingerprint algorithm equivalence. |
| `CONFIG` | `parse_dlpoly_config`, `write_dlpoly_config` | [CONFIG contract](../../crates/chematic-mol/tests/dlpoly_config_contract.rs) covers a single configuration and represented fields. |
| `HISTORY` | `parse_dlpoly_history`, `write_dlpoly_history` | [HISTORY tests](../../crates/chematic-mol/tests/dlpoly_history.rs) cover a separate trajectory representation. |
| `dmol`, `outmol` | `parse_dmol3`, `write_dmol3` | [DMol3 contract](../../crates/chematic-mol/tests/dmol3_contract.rs). |
| `exyz` | `parse_exyz`, `write_exyz` | [EXYZ contract](../../crates/chematic-mol/tests/exyz_contract.rs); this is distinct from the extended XYZ column APIs. |
| `fhiaims` | `parse_fhiaims`, `write_fhiaims` | [FHI-aims contract](../../crates/chematic-mol/tests/fhiaims_contract.rs). |
| `fract` | `parse_fract`, `write_fract` | [Fractional format contract](../../crates/chematic-mol/tests/fract_contract.rs) checks decimal and uncertainty retention. |
| `gpr` | `parse_gpr`, `write_gpr` | [Ghemical contract](../../crates/chematic-mol/tests/gpr_contract.rs) covers the documented version 100 subset. |
| `mold`, `molden`, `molf` | `parse_molden`, `write_molden` | [Molden tests](../../crates/chematic-mol/tests/molden.rs) cover geometry and vibrational records, not all orbital sections. |
| `mop`, `mopcrt`, `mpc` | `parse_mopac_cartesian`, `write_mopac_cartesian` | [MOPAC Cartesian contract](../../crates/chematic-mol/tests/mopac_cartesian_contract.rs); internal-coordinate `mopin` is separate. |
| `rxn` | `parse_rxn_document`, `write_rxn_document`, `parse_rxn_v3000`, `write_rxn_v3000` | [RXN rejection contract](../../crates/chematic-mol/tests/rxn_document_invalid_write_contract.rs) and [CML/RXN exchange test](../../crates/chematic-mol/tests/cml_reaction_contract.rs); V2000 has no agent or condition channel. |
| `txyz` | `parse_tinker_xyz`, `write_tinker_xyz` | [Tinker tests](../../crates/chematic-mol/tests/tinker_xyz.rs) retain atom types and connectivity, without inferring bond orders. |
| `unixyz` | `parse_unixyz`, `write_unixyz` | [UniChem XYZ contract](../../crates/chematic-mol/tests/unixyz_contract.rs) covers a single record. |
| `adfout` | `parse_adf_output` | [ADF output tests](../../crates/chematic-mol/src/adf/tests.rs); no writer. |
| `alc` | `parse_alchemy`, `write_alchemy` | [Alchemy tests](../../crates/chematic-mol/src/alchemy/tests.rs) and [record scope](alchemy.md). |
| `axsf`, `xsf` | `parse_xsf`, `write_xsf` | [XSF tests](../../crates/chematic-mol/src/xsf/tests.rs) cover structures and frame records. |
| `bgf` | `parse_bgf`, `write_bgf` | [BGF tests](../../crates/chematic-mol/tests/bgf_preservation.rs); nonperiodic profile. |
| `c3d1`, `c3d2` | `parse_chem3d`, `write_chem3d` | [Chem3D tests](../../crates/chematic-mol/src/chem3d/tests.rs); no bond-order inference. |
| `castep` | `parse_castep_output` | [CASTEP tests](../../crates/chematic-mol/src/castep/tests.rs); output reader only. |
| `cdjson` | `parse_cdjson`, `write_cdjson_graph` | [CDJSON contract](../../crates/chematic-mol/tests/cdjson_contract.rs); graph projection is bounded. |
| `cdx` | `parse_chemdraw_block` | [ChemDraw binary tests](../../crates/chematic-mol/tests/chemdraw_block_contract.rs); concrete-molecule projection only. |
| `cdxml` | `parse_cdxml`, `write_cdxml` | [CDXML stereo tests](../../crates/chematic-mol/tests/cdxml_stereo_semantics.rs); checked projection limits apply. |
| `cif` | `parse_cif`, `write_cif_checked` | [CIF coordinate contract](../../crates/chematic-mol/tests/cif_coordinate_contract.rs); molecule and periodic profiles are separate. |
| `cjson` | `parse_cjson_record`, `write_cjson_record` | [CJSON retention tests](../../crates/chematic-mol/tests/cjson_preservation.rs); source retention and graph projection are distinct. |
| `cssr` | `parse_cssr`, `write_cssr` | [CSSR tests](../../crates/chematic-mol/src/cssr/tests.rs); see [record scope](cssr.md). |
| `gam`, `gamess`, `gamout` | `parse_gamess_output` | [GAMESS output tests](../../crates/chematic-mol/src/gamess/tests.rs); no writer. |
| `gr96` | `parse_gromos96`, `write_gromos96` | [GROMOS96 contract](../../crates/chematic-mol/tests/gromos96_contract.rs). |
| `gzmat` | `write_gzmat` | [Gaussian Z-matrix tests](../../crates/chematic-mol/src/gzmat.rs); writer is a geometry template. |
| `ins`, `res` | `parse_shelx`, `write_shelx` | [SHELX tests](../../crates/chematic-mol/src/shelx/tests.rs); record and geometry API. |
| `jout` | `parse_jaguar_output` | [Jaguar output tests](../../crates/chematic-mol/src/jaguar/tests.rs); no writer. |
| `ket` | `parse_ket`, `write_ket` | [KET contract](../../crates/chematic-mol/tests/ket_stereo_3d_roundtrip_contract.rs); graph/coordinate profile. |
| `lpmd` | `parse_lpmd`, `write_lpmd` | [LPMD contract](../../crates/chematic-mol/tests/lpmd_contract.rs). |
| `mpo` | `parse_molpro_output` | [Molpro output tests](../../crates/chematic-mol/src/molpro/tests.rs); no writer. |
| `nw` | `parse_nwchem_geometry`, `write_nwchem_geometry` | [NWChem geometry contract](../../crates/chematic-mol/tests/nwchem_geometry.rs); not a full deck parser. |
| `nwo` | `parse_nwchem_output` | [NWChem output tests](../../crates/chematic-mol/src/nwchem_output/tests.rs); no writer. |
| `orca` | `parse_orca_output` | [ORCA output boundary tests](../../crates/chematic-mol/tests/orca_output_boundaries.rs); no writer. |
| `orcainp` | `parse_orca_input`, `write_orca_input_checked` | [ORCA input tests](../../crates/chematic-mol/tests/orca_checked.rs); checked profile. |
| `pdbqt` | `parse_pdbqt`, `write_pdbqt_checked` | [PDBQT contract](../../crates/chematic-mol/tests/pdbqt_checked_contract.rs); rigid checked output. |
| `pqr` | `parse_pqr`, `write_pqr_checked` | [PQR contract](../../crates/chematic-mol/tests/pqr_checked.rs); numeric fields are checked. |
| `pwscf` | `parse_pwscf_output` | [Quantum ESPRESSO output tests](../../crates/chematic-mol/src/pwscf/tests.rs); no writer. |
| `qcout` | `parse_qchem_output` | [Q-Chem output tests](../../crates/chematic-mol/src/qchem_output/tests.rs); no writer. |
| `vmol` | `parse_viewmol`, `write_viewmol` | [ViewMol scope](viewmol-preservation.md) documents source units and fixed axes. |
| `CONTCAR`, `POSCAR`, `VASP` | `chematic_crystal::parse_poscar`, `parse_contcar`, `write_poscar` | [POSCAR boundary tests](../../crates/chematic-crystal/src/poscar_boundary_contract_tests.rs); bounded VASP 5 profile. |
| `cub`, `cube` | `parse_cube`, `write_cube` | [Cube tests](../../crates/chematic-mol/src/cube.rs); volumetric grids, not only molecular geometry. |
| `dx` | `parse_opendx`, `write_opendx` | [OpenDX tests](../../crates/chematic-mol/src/opendx.rs); strict and lossy write routes differ. |
| `ent`, `pdb` | `chematic_smiles::rdkit_mol_from_pdb_block`, `rdkit_pdb_block` | [PDB reader tests](../../crates/chematic-smiles/src/rdkit/pdb_read/tests.rs); [selection contract](../../crates/chematic-mol/tests/pdb_selection_contract.rs) covers a different record surface. |
| `fa`, `fasta`, `fsa` | `read_annotated_fasta`, `write_annotated_fasta` | [FASTA tests](../../crates/chematic-mol/src/fasta/tests.rs); peptide and nucleic-acid sequence profiles. |
| `gamin`, `inp` | `write_gamess_zmat` | [GAMESS Z-matrix contract](../../crates/chematic-mol/tests/gamess_zmat_contract.rs); template only, calculation controls are not inferred. |
| `gro` | `parse_gro` | [GRO contract](../../crates/chematic-mol/tests/gro_contract.rs); no corresponding writer. |
| `hin` | `parse_hin_record`, `write_hin_record` | [HIN source contract](../../crates/chematic-mol/tests/hin_source_and_gro_lammps_units_contract.rs); source output is not an edited-graph writer. |
| `inchi` | `chematic_inchi::parse_inchi`, `standard_inchi` | [Standard InChI tests](../../crates/chematic-inchi/tests/standard_inchi.rs); standard writing requires the native feature. |
| `inchikey` | `chematic_inchi::standard_inchi_key` | [Standard InChI tests](../../crates/chematic-inchi/tests/standard_inchi.rs); native feature required for standard output. |
| `lmpdat` | `parse_lammps_data`, `write_lammps_data` | [LAMMPS data contract](../../crates/chematic-mol/tests/lammps_other_style_and_cube_display_contract.rs); atom style and represented fields constrain output. |
| `mcif`, `mmcif` | `parse_mmcif`, `write_mmcif` | [mmCIF/PDB contract](../../crates/chematic-mol/tests/mmcif_pdb_checked.rs); molecular and crystallographic profiles differ. |
| `png` | `chematic_depict::render_png` | [PNG contract](../../crates/chematic-depict/tests/png_degenerate_layout_contract.rs); optional renderer output, not structure exchange. |
| `rsmi` | `chematic_rxn::parse_reaction`, `write_reaction` | [Reaction boundary tests](../../crates/chematic-rxn/src/reaction_boundary_contract_tests.rs); graph exchange is bounded. |
| `can`, `smi`, `smiles`, `smy` | `chematic_smiles::parse`, `write`, `canonical_smiles` | [SMILES parser tests](../../crates/chematic-smiles/src/parser/tests.rs) and [canonical corpus](../../crates/chematic-smiles/tests/canonical_idempotency_corpus.rs); Open Babel's `smy` uses its Smiley parser, so identical edge behavior is not implied. |
| `svg` | `chematic_depict::depict_svg` | [SVG contract](../../crates/chematic-depict/tests/svg_highlight_out_of_range_contract.rs); depiction output, not structure exchange. |
| `tmol` | `parse_turbomole`, `write_turbomole` | [TURBOMOLE contract](../../crates/chematic-mol/tests/turbomole_contract.rs) covers explicit units and frozen flags. |
