# Operations shared by the Rust, Python, Node and WASM bindings

Generated from `validation/cross_binding_contract.json` by
`python3 scripts/checks/check_cross_binding_manifest.py --write-table`.
Each operation has fixtures that the binding tests share. Public APIs not
listed here are not covered by a shared fixture.

| Operation | Contract |
| --- | --- |
| `parse_canonical_smiles` | `fixtures` |
| `smiles_validity` | `smiles_validity_contract` |
| `inchi_generation` | `inchi_contract` |
| `fragment_parent` | `fragment_parent_contract` |
| `charge_parent` | `charge_parent_contract` |
| `isotope_parent` | `isotope_parent_contract` |
| `stereo_parent` | `stereo_parent_contract` |
| `canonical_tautomer` | `canonical_tautomer_contract` |
| `neutralize_charges` | `neutralize_charges_contract` |
| `largest_fragment` | `largest_fragment_contract` |
| `tautomer_parent` | `tautomer_parent_contract` |
| `super_parent` | `super_parent_contract` |
| `add_hydrogens` | `hydrogen_contract` |
| `remove_hydrogens` | `hydrogen_contract` |
| `super_parent_report` | `super_parent_report_contract` |
| `canonicalize_smiles_batch` | `batch_canonicalization_contract` |
| `canonicalize_smiles_stream` | `stream_batch_canonicalization_contract` |
| `parse_mol_v2000` | `mol_v2000_contract` |
| `mol_v2000_roundtrip` | `mol_v2000_contract` |
| `parse_mol_v3000` | `mol_v3000_contract` |
| `mol_v3000_roundtrip` | `mol_v3000_contract` |
| `parse_xyz` | `xyz_contract` |
| `xyz_roundtrip` | `xyz_contract` |
| `parse_extxyz` | `extxyz_contract` |
| `extxyz_roundtrip` | `extxyz_contract` |
| `parse_pdb` | `pdb_contract` |
| `parse_mol2` | `mol2_contract` |
| `mol2_roundtrip` | `mol2_contract` |
| `parse_cml` | `cml_contract` |
| `cml_roundtrip` | `cml_contract` |
| `parse_cml_strict` | `cml_strict_contract` |
| `parse_cdxml` | `cdxml_contract` |
| `cdxml_roundtrip` | `cdxml_contract` |
| `parse_mmcif` | `mmcif_contract` |
| `parse_moljson` | `moljson_contract` |
| `moljson_roundtrip` | `moljson_contract` |
| `xyz_batch_recovery` | `xyz_batch_contract` |
| `rxn_document_roundtrip` | `rxn_document_contract` |
| `reaction_application` | `reaction_application_contract` |
| `reaction_balance` | `reaction_balance_contract` |
| `reaction_center` | `reaction_center_contract` |
| `semantic_expansion` | `semantic_expansion_contract` |
| `descriptor_bundle` | `descriptor_contract` |
| `standardization_profile` | `standardization_contract` |
| `fingerprint_shapes` | `fingerprint_contract` |
| `fingerprint_explanations` | `fingerprint_detail_contract` |
| `qcschema_molecule` | `qcschema_contract` |
| `qcschema_atomic_input` | `qcschema_atomic_input_contract` |
| `qcschema_atomic_result` | `qcschema_atomic_result_contract` |
| `orca_input_parse` | `orca_input_contract` |
| `orca_output_parse` | `orca_output_contract` |
| `adversarial_format_rejection` | `adversarial` |
| `parse_cjson` | `cjson_contract` |
| `cjson_roundtrip` | `cjson_contract` |
| `parse_pdb_strict` | `pdb_strict_contract` |
| `parse_pdbqt` | `pdbqt_contract` |
| `smarts_validity` | `smarts_validity_contract` |
| `reaction_smarts_match` | `reaction_smarts_contract` |
| `enumerate_resonance` | `resonance_contract` |
| `gasteiger_report` | `gasteiger_report_contract` |
| `ccd_stereo` | `ccd_stereo_contract` |
