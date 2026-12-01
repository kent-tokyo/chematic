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
