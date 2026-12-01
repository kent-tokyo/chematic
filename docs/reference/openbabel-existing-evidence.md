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
