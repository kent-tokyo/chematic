#![forbid(unsafe_code)]
//! `chematic-mol` — SDF/MOL V2000 file format reader and writer for chematic.
//!
//! # Overview
//! - [`mol2000`]: parse and write individual MOL V2000 (Ctab) blocks.
//! - [`sdf`]: iterate over multi-molecule SDF files.
//!
//! # Quick start
//! ```rust
//! use chematic_mol::{parse_mol, write_mol, SdfReader};
//! use chematic_mol::mol2000::MolMetadata;
//!
//! let mol_str = "ethanol\n  prog\n\n  3  2  0  0  0  0  0  0  0  0  0 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    3.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\n  2  3  1  0\nM  END\n";
//! let (mol, meta) = parse_mol(mol_str).unwrap();
//! assert_eq!(mol.atom_count(), 3);
//! let written = write_mol(&mol, &meta);
//! ```

pub mod annotated_io;
pub mod bigsmiles;
pub use bigsmiles::{
    BigSmiles, BigSmilesError, BondDescriptor, DescriptorKind, parse_bigsmiles, read_bigsmiles,
    write_bigsmiles,
};
pub mod bgf;
mod element_symbol;
mod json_bond_order;
pub use bgf::{
    BgfAtom, BgfAtomKind, BgfConnectivity, BgfError, BgfLimits, BgfRecord, bgf_record_from_json,
    parse_bgf, parse_bgf_with_limits, write_bgf,
};

pub mod delphi_phi;
pub mod dlpoly_history;
pub use dlpoly_history::{
    DlpolyHistory, DlpolyHistoryAtom, DlpolyHistoryError, DlpolyHistoryFrame, DlpolyHistoryLimits,
    dlpoly_history_from_json, parse_dlpoly_history, parse_dlpoly_history_with_limits,
    write_dlpoly_history,
};

pub mod adf_input;
pub use adf_input::{AdfInput, parse_adf_input, write_adf_input};

pub mod quantum_geometry;
pub use quantum_geometry::{write_adf_atoms, write_molpro_geometry, write_openbabel_adf};

pub mod qchem_input;
pub use qchem_input::{QchemAtom, QchemInput, parse_qchem_input, write_qchem_input};

pub mod nwchem;
pub use nwchem::{
    NwchemCenter, NwchemError, NwchemGeometry, NwchemLimits, NwchemNucleus, NwchemPrint,
    nwchem_geometry_from_json, parse_nwchem_geometry, parse_nwchem_geometry_with_limits,
    write_nwchem_geometry,
};

pub mod ccd;
pub use ccd::{
    CcdAtom, CcdBond, CcdComponent, CcdCoordinates, CcdError, CcdParseLimits, CcdStereoCheck,
    CcdStereoMode, CcdStereoMolecule, CcdStereoStatus, parse_ccd_component,
    parse_ccd_component_with_limits,
};

pub mod cdjson;
pub mod cdxml;
pub mod cdxml_document;
pub mod chem_diff;
pub mod chemdraw;
mod ctab_atropisomer;
pub use chemdraw::{
    ChemDrawBlock, ChemDrawError, ChemDrawFormat, ChemDrawLimits, ChemDrawMolecule,
    ChemDrawOmission, ChemDrawOptions, parse_chemdraw_block, parse_chemdraw_block_with_limits,
};
pub mod cif;
#[cfg(feature = "crystal")]
pub mod cif_molecules;
#[cfg(feature = "crystal")]
mod cif_symmetry;
pub mod cjson;
pub mod cjson_output;
pub mod cjson_record;
pub mod cml;
pub mod cml_reaction;
pub mod space_group;
pub use cml_reaction::{
    CmlConditionMetadata, CmlQualifiedName, CmlReactionDocument, CmlReactionGeometry,
    parse_cml_reaction, parse_cml_reaction_geometry, write_cml_reaction, write_cml_reaction_direct,
    write_cml_reaction_geometry, write_cml_reaction_geometry_direct,
};
pub mod cml_named;
pub mod conversion;
pub mod cube;
pub mod fract;
pub use fract::{
    FractAtom, FractError, FractNumber, FractParseLimits, FractRecord, parse_fract,
    parse_fract_json, parse_fract_with_limits, write_fract, write_fract_with_limits,
};
pub mod dlpoly;
pub mod dmol3;
pub use dlpoly::{
    DlpolyAtom, DlpolyConfig, DlpolyConfigLimits, DlpolyError, dlpoly_config_from_json,
    parse_dlpoly_config, parse_dlpoly_config_with_limits, write_dlpoly_config,
};
pub mod molden;
pub use molden::{
    MoldenAtom, MoldenAtoms, MoldenError, MoldenIntensity, MoldenLengthUnit, MoldenLimits,
    MoldenNormalMode, MoldenRecord, MoldenVibrationAtom, molden_record_from_json, parse_molden,
    parse_molden_with_limits, write_molden,
};
pub mod error;
pub mod exyz;
mod finite_number;
mod line_cursor;
mod record_json;
pub mod tinker;
pub use tinker::{
    TinkerAtom, TinkerCell, TinkerError, TinkerParseLimits, TinkerXyz, parse_tinker_xyz,
    parse_tinker_xyz_with_limits, tinker_xyz_from_json, write_tinker_xyz,
};
pub mod fasta;
pub use fasta::{
    FastaError, FastaLimits, SequenceFlavor, molecule_to_sequence, read_annotated_fasta,
    read_annotated_fasta_with_limits, sequence_to_molecule, sequence_to_molecule_with_limits,
    write_annotated_fasta,
};
pub mod castep;
pub use castep::{
    CastepError, CastepForces, CastepFrame, CastepLimits, CastepOutput, CastepRun,
    parse_castep_output, parse_castep_output_with_limits,
};
pub mod fchk;
pub use fchk::{
    FCHK_BOHR_ANGSTROM, FchkError, FchkGeometry, FchkLimits, FchkRecord, FchkSection, FchkValue,
    parse_fchk, parse_fchk_json, parse_fchk_with_limits, write_fchk,
};
pub mod gamess;
pub use gamess::{
    GAMESS_BOHR_ANGSTROM, GamessEnergy, GamessError, GamessFrame, GamessFrameSource, GamessLimits,
    GamessOutput, parse_gamess_output, parse_gamess_output_with_limits,
};
pub mod alchemy;
pub use alchemy::{
    AlchemyAtom, AlchemyBond, AlchemyBondKind, AlchemyError, AlchemyLimits, AlchemyRecord,
    alchemy_type_element, parse_alchemy, parse_alchemy_with_limits, write_alchemy,
};
pub mod biosym_car;
pub use biosym_car::{
    BiosymCarAtom, BiosymCarCell, BiosymCarError, BiosymCarLimits, BiosymCarRecord,
    biosym_car_element, parse_biosym_car, parse_biosym_car_with_limits, write_biosym_car,
};
pub mod pubchem_json;
pub use pubchem_json::write_pubchem_json;
pub use pubchem_json::{
    PubchemAtom, PubchemBond, PubchemCompound, PubchemConformer, PubchemJsonError,
    PubchemJsonLimits, parse_pubchem_json, parse_pubchem_json_with_limits,
};
pub mod chem3d;
pub use chem3d::{
    Chem3dAtom, Chem3dError, Chem3dLimits, Chem3dRecord, chem3d_symbol_element, parse_chem3d,
    parse_chem3d_with_limits, write_chem3d,
};
pub mod cssr;
pub use cssr::{
    CssrAtom, CssrCoordinates, CssrError, CssrLimits, CssrRecord, cssr_label_element, parse_cssr,
    parse_cssr_with_limits, write_cssr,
};
pub mod adf;
mod exact_decimal;
mod numeric_token;
pub use adf::{
    AdfError, AdfFrame, AdfFrameSource, AdfLimits, AdfOutput, parse_adf_output,
    parse_adf_output_with_limits,
};
pub mod jaguar;
pub use jaguar::{
    JaguarEnergy, JaguarError, JaguarFrame, JaguarFrameSource, JaguarLimits, JaguarOutput,
    parse_jaguar_output, parse_jaguar_output_with_limits,
};
pub mod hub;
pub use hub::{
    CheckedMol2OrMol, HUB_FORMATS, HubCheckOptions, HubCheckPolicy, HubCheckSpec,
    HubCheckedConversion, HubCheckedMol2Conversion, HubCheckedMol2Record, HubCheckedRecord,
    HubError, HubExtraFields, HubFieldCheck, HubFormat, HubFrames, HubMol2CheckOptions,
    HubMol2ConversionReport, HubMol2StructureReport, HubOptions, HubRequiredFields, HubResidueAtom,
    HubStructure, cdx_to_cdxml, cdxml_to_cdx, hub_check_structure,
    hub_check_structure_with_options, hub_check_structure_with_spec, hub_convert,
    hub_convert_bytes, hub_convert_checked, hub_convert_checked_with_input_stereo,
    hub_convert_checked_with_options, hub_convert_checked_with_spec, hub_convert_to_mol2_checked,
    hub_convert_to_mol2_with_report, hub_detect_format, hub_detect_output_program, hub_format,
    hub_formats_json, hub_read, hub_read_bytes, hub_smiles_to_mol2_3d_checked,
    hub_smiles_to_mol2_or_mol_checked, hub_write, hub_write_bytes,
};
pub mod molpro;
pub use molpro::{
    MOLPRO_BOHR_ANGSTROM, MolproEnergy, MolproError, MolproFrame, MolproFrameSource, MolproLimits,
    MolproOutput, parse_molpro_output, parse_molpro_output_with_limits,
};
pub mod nwchem_output;
pub use nwchem_output::{
    NWCHEM_ANGSTROM_BOHR, NwchemGradient, NwchemOutput, NwchemOutputEnergy, NwchemOutputError,
    NwchemOutputFrame, NwchemOutputLimits, nwchem_tag_element, parse_nwchem_output,
    parse_nwchem_output_with_limits,
};
pub mod pwscf;
pub use pwscf::{
    PWSCF_BOHR_ANGSTROM, PwscfError, PwscfFrame, PwscfFrameSource, PwscfLimits, PwscfOutput,
    PwscfRun, parse_pwscf_output, parse_pwscf_output_with_limits, pwscf_label_element,
};
pub mod qchem_output;
pub use qchem_output::{
    QCHEM_BOHR_ANGSTROM, QchemError, QchemFrame, QchemLimits, QchemOutput, parse_qchem_output,
    parse_qchem_output_with_limits,
};
pub mod shelx;
pub use shelx::{
    ShelxAtom, ShelxCell, ShelxDocument, ShelxError, ShelxGeometry, ShelxLimits, parse_shelx,
    parse_shelx_with_limits, write_shelx,
};
pub mod xsf;
pub mod xsf_grid;
pub use xsf::{
    XsfAtom, XsfCoordinates, XsfError, XsfFrame, XsfGeometry, XsfLimits, XsfPeriodicity, XsfRecord,
    XsfVectors, parse_xsf, parse_xsf_json, parse_xsf_with_limits, write_xsf,
};
pub mod fhiaims;
pub mod gamess_zmat;
pub mod gaussian;
pub mod gpr;
pub mod gro;
pub mod gromos96;
pub use gromos96::{
    Gromos96Block, Gromos96Document, Gromos96Error, Gromos96Geometry, Gromos96Identity,
    Gromos96LengthUnit, Gromos96ParseLimits, parse_gromos96, parse_gromos96_json,
    parse_gromos96_with_limits, write_gromos96, write_gromos96_with_limits,
};
pub mod gro_lammps;
pub mod gzmat;
pub mod unixyz;
mod vector3;
pub mod viewmol;
pub use gamess_zmat::{GamessZmatWriteOptions, write_gamess_zmat, xyz_to_gamess_zmat};
pub mod hin;
pub mod ket;
pub mod lammps_data;
pub mod lammps_dump;
pub mod lpmd;
pub use lpmd::{
    LpmdDocument, LpmdError, LpmdFrame, LpmdParseLimits, parse_lpmd, parse_lpmd_json,
    parse_lpmd_with_limits, write_lpmd, write_lpmd_with_limits,
};
pub mod jaguar_input;
pub use jaguar_input::{JaguarAtom, JaguarInput, parse_jaguar_input, write_jaguar_input};

pub mod pos;
pub use pos::{PosAtom, PosRecord, parse_pos};
pub mod mdff;
pub mod mdff_labeled;
pub use mdff_labeled::{
    MdffLabeledAtom, MdffLabeledRecord, parse_mdff_labeled, parse_mdff_labeled_with_ions,
    write_mdff_labeled, write_mdff_labeled_with_ions,
};
pub mod mmcif;
pub mod mmcif_pdb;
pub use mdff::{
    MdffAtom, MdffRecord, parse_mdff, parse_mdff_with_ions, write_mdff, write_mdff_with_ions,
};

#[cfg(feature = "native-inchi")]
pub mod drawing_inchi;
mod line_limits;
pub mod mol2000;
pub mod mol2_kekule;
pub mod mol2_rmsd;
pub mod mol2_source;
pub mod mol2_stream;
pub mod mol2_tripos;
pub mod mol3000;
mod mol_header;
pub mod moljson;
pub mod mopac;
pub mod mrc;
pub mod mrv;
pub mod nucleic_acid;
pub mod opendx;
pub mod orca;
pub mod pdb_conect;
pub mod pdb_selection;
pub mod pdbqt;
pub mod pqr;
pub mod pqr_pdbqt;
pub mod protein;
pub mod qcschema;
pub mod rdfile;
pub mod reaction_cdxml;
pub mod record;
pub mod rxn;
pub mod rxn_v3000;
pub mod sdf;
pub mod sdf_validate;
pub mod semantic;
pub mod smarts_explain_svg;
pub mod smiles_table;
pub mod stereo_depiction;
pub mod tdt;
pub mod turbomole;
pub mod volumetric;
pub mod xyz;
pub mod xyz_output;

// Convenient re-exports at crate root.
pub use cml_named::{CmlNamedError, write_cml_named_checked};
pub use conversion::{
    ConversionAtomMapping, ConversionBondMapping, ConversionError, ConversionLimits,
    ConversionObservation, ConversionPolicy, ConversionReport, PreservationStatus,
    convert_with_report, convert_with_report_json, convert_with_report_with_limits,
    project_cjson_to_cml, project_cjson_to_cml_with_limits, project_cml_to_cjson,
    project_cml_to_cjson_with_limits, project_mol2_to_cjson, project_mol2_to_cjson_with_limits,
    roundtrip_cml_source, roundtrip_cml_source_with_limits,
};
pub use error::MolParseError;
pub use reaction_cdxml::{ReactionCdxmlError, write_reaction_cdxml_checked};
// Re-export MolParseError under the alias MolError as specified by the public API.
pub use cdjson::{
    CdjsonDocument, CdjsonError, CdjsonMolecule, CdjsonParseLimits, parse_cdjson,
    parse_cdjson_with_limits, write_cdjson_graph,
};
pub use cdxml::{
    CdxmlAbbreviation, CdxmlError, CdxmlParseDiagnostic, CdxmlParseLimits, CdxmlParseOptions,
    CdxmlParseReport, parse_cdxml, parse_cdxml_all, parse_cdxml_all_with_limits,
    parse_cdxml_all_with_options, parse_cdxml_all_with_options_and_limits,
    parse_cdxml_all_with_report, parse_cdxml_with_limits, parse_cdxml_with_options,
    parse_cdxml_with_options_and_limits, write_cdxml,
};
pub use cdxml_document::{
    CdxmlDiagnostic, CdxmlDocument, CdxmlEdit, CdxmlObject, CdxmlObjectKind, CdxmlPage,
    CdxmlTextStyle, CdxmlTransform, CdxmlValue,
};
pub use cif::{
    CifBondWriteError, CifError, CifParseLimits, CifResult, UnitCell, parse_cif,
    parse_cif_with_limits, write_cif, write_cif_checked, write_cif_with_bonds_checked,
};
#[cfg(feature = "crystal")]
pub use cif::{
    CifPeriodicError, CifPeriodicParseOptions, CifPeriodicResult, CifSymmetryError,
    CifSymmetryStatus, parse_cif_periodic_structure, parse_cif_periodic_structure_with_options,
    write_cif_periodic_structure,
};
pub use cjson::{CjsonError, CjsonParseLimits, parse_cjson, parse_cjson_with_limits, write_cjson};
pub use cjson_output::{CjsonWriteError, write_cjson_checked};
pub use cjson_record::{
    CjsonProjection, CjsonRecord, parse_cjson_checked, parse_cjson_checked_with_limits,
    parse_cjson_record, parse_cjson_record_with_limits, write_cjson_record,
};
pub use cml::{
    CmlError, CmlParseLimits, CmlWith3d, parse_cml, parse_cml_strict, parse_cml_strict_with_limits,
    parse_cml_with_3d, parse_cml_with_3d_with_limits, parse_cml_with_limits, write_cml,
};
pub use cube::{
    CubeError, CubeFileReader, CubeParseLimits, parse_cube, parse_cube_with_limits, write_cube,
};
pub use dmol3::{
    DMOL3_BOHR_ANGSTROM, Dmol3Atom, Dmol3Error, Dmol3Geometry, Dmol3ParseLimits, parse_dmol3,
    parse_dmol3_with_limits, write_dmol3,
};
pub use error::MolParseError as MolError;
pub use exyz::{
    ExyzAtom, ExyzCell, ExyzError, ExyzGeometry, ExyzParseLimits, parse_exyz,
    parse_exyz_with_limits, write_exyz,
};
pub use fhiaims::{
    FhiaimsAtom, FhiaimsCoordinates, FhiaimsError, FhiaimsGeometry, FhiaimsLatticeVector,
    FhiaimsParseLimits, parse_fhiaims, parse_fhiaims_with_limits, write_fhiaims,
};
pub use gaussian::{
    GaussianError, GaussianLogResult, GaussianParseLimits, GjfCoordinateUnits, GjfDocumentLimits,
    GjfGeometry, GjfSourceDocument, GjfSourceJob, GjfSourceRecord, GjfWriteError, GjfWriteOptions,
    parse_gaussian_log, parse_gaussian_log_with_limits, parse_gjf, parse_gjf_geometry,
    parse_gjf_geometry_with_limits, parse_gjf_source_document,
    parse_gjf_source_document_with_limits, parse_gjf_source_record,
    parse_gjf_source_record_with_limits, parse_gjf_with_limits, write_gjf, write_gjf_cartesian,
    write_gjf_source_document, write_gjf_source_record,
};
pub use gzmat::{
    GzmatWriteOptions, ZMatrixError, ZMatrixRow, cartesian_to_zmatrix, validate_zmatrix,
    write_gzmat, zmatrix_to_cartesian,
};
pub use hin::{
    HinAtom, HinBond, HinError, HinParseLimits, HinRecord, parse_hin_record,
    parse_hin_record_with_limits, write_hin_record,
};
pub use ket::{
    KetError, KetParseLimits, parse_ket, parse_ket_3d, parse_ket_3d_with_limits,
    parse_ket_with_limits, write_ket, write_ket_3d,
};
pub use lammps_data::{
    LammpsAtom, LammpsAtomStyle, LammpsBond, LammpsBox, LammpsData, LammpsDataError,
    LammpsDataParseLimits, LammpsMass, LammpsVelocity, parse_lammps_data,
    parse_lammps_data_with_limits, write_lammps_data,
};
pub use lammps_dump::{
    LammpsDumpError, LammpsDumpFrame, LammpsDumpParseLimits, LammpsDumpReader, box_bounds_to_true,
    parse_lammps_dump_frame, parse_lammps_dump_frame_with_limits, true_to_box_bounds,
    write_lammps_dump_frame, write_lammps_trajectory,
};
pub use mmcif::{
    MmcifAtomRecord, MmcifError, MmcifParseLimits, MmcifResult, parse_mmcif,
    parse_mmcif_with_limits, write_mmcif,
};
pub use mol2_tripos::{
    Mol2AtomRecord, Mol2BondRecord, Mol2Error, Mol2OpaqueSection, Mol2ParseLimits, Mol2Record,
    Mol2SectionOrder, Mol2UnityAtomAttributes, parse_mol2, parse_mol2_record,
    parse_mol2_record_with_limits, parse_mol2_with_limits, write_mol2, write_mol2_record,
    write_mol2_record_with_section_order, write_mol2_with_section_order,
};
pub use mol2000::{
    CoordinateDimension, GeometryRank, MolFormat, MolMetadata, MolReadReport, MolStereoLoss,
    MolStereoWriteError, SquarePlanarPerceptionDiagnostic, SquarePlanarRejectionReason,
    Stereo3DDiagnostic, UnsupportedStereoReason, parse_mol, parse_mol_with_coords,
    parse_mol_with_coords_3d, parse_sdf_with_coords, read_mol_with_diagnostics,
    read_sdf_with_diagnostics, validate_square_planar_for_write, write_laid_out_mol,
    write_laid_out_sdf_record_into, write_mol, write_mol_with_conformer,
    write_mol_with_conformer_checked, write_mol_with_coords, write_mol_with_stereo_report,
    write_sdf, write_sdf_record, write_sdf_record_v3000, write_sdf_record_with_conformer,
    write_sdf_record_with_conformer_checked, write_sdf_with_charges,
};
pub use mol3000::{
    V3000SGroup, V3000SGroupKind, V3000SourceLimits, parse_mol_v3000, parse_mol_v3000_with_coords,
    parse_mol_v3000_with_coords_3d, parse_v3000_sgroup_line, read_mol_v3000_with_diagnostics,
    roundtrip_mol_v3000_source, roundtrip_mol_v3000_source_with_limits, write_mol_v3000,
    write_mol_v3000_with_conformer, write_mol_v3000_with_conformer_checked,
    write_mol_v3000_with_stereo_report,
};
pub use moljson::{
    MolJsonError, MolJsonParseLimits, parse_moljson, parse_moljson_with_limits, write_moljson,
};
pub use mopac::{
    MopacArchive, MopacArchiveAtom, MopacAtom, MopacCartesianGeometry, MopacCartesianRow,
    MopacError, MopacOptimizationFlag, MopacParseLimits, parse_mopac_archive,
    parse_mopac_archive_with_limits, parse_mopac_cartesian, parse_mopac_cartesian_with_limits,
    write_mopac_cartesian,
};
pub use mrv::{
    MrvError, MrvParseLimits, MrvWriteOptions, parse_mrv, parse_mrv_with_limits, write_mrv,
};
pub use nucleic_acid::{
    NUCLEIC_ACID_SCHEMA, NUCLEIC_ACID_VALIDATION_SCHEMA, NucleicAcidAnnotationTarget,
    NucleicAcidBase, NucleicAcidCommand, NucleicAcidDocument, NucleicAcidError, NucleicAcidLimits,
    NucleicAcidLinkage, NucleicAcidResidue, NucleicAcidStrand, NucleicAcidStrandKind,
    NucleicAcidSugar, apply_nucleic_acid_json_command, validate_nucleic_acid_json,
};
pub use opendx::{
    OpenDxError, OpenDxParseLimits, parse_opendx, parse_opendx_with_limits, write_opendx,
    write_opendx_lossy,
};
pub use orca::{
    GeometryFrame, OrcaAtom, OrcaBlock, OrcaCartesianError, OrcaCartesianGeometry,
    OrcaCoordinateUnits, OrcaCoords, OrcaInput, OrcaInputError, OrcaInputParseLimits,
    OrcaOptConvergence, OrcaOutput, OrcaOutputError, OrcaOutputParseLimits, OrcaTermination,
    OrcaWriteError, OrcaWriteLimits, parse_orca_cartesian, parse_orca_cartesian_with_limits,
    parse_orca_input, parse_orca_input_with_limits, parse_orca_output,
    parse_orca_output_with_limits, write_orca_input, write_orca_input_checked,
    write_orca_input_checked_with_limits, write_orca_input_json_checked,
    write_orca_input_json_checked_with_limits,
};
pub use pdb_selection::{
    PdbSelectedAtom, PdbSelectionError, PdbSelectionLimits, PdbSelectionLoss, PdbSelectionReport,
    select_pdb_atoms, select_pdb_atoms_with_limits,
};
pub use pdbqt::{
    PdbqtError, PdbqtIsotopeLoss, PdbqtIsotopeProjection, PdbqtParseLimits, PdbqtWriteError,
    autodock_atom_type, parse_pdbqt, parse_pdbqt_with_limits, project_pdbqt_isotopes, write_pdbqt,
    write_pdbqt_checked,
};
pub use pqr::{
    PqrAtomRecord, PqrError, PqrParseLimits, PqrResult, PqrWriteError, PqrWriteLimits,
    infer_element, parse_pqr, parse_pqr_with_limits, write_pqr, write_pqr_checked,
    write_pqr_checked_with_limits,
};
pub use protein::{
    ProteinAtom, ProteinChain, ProteinProjection, ProteinProjectionError, ProteinResidue,
    project_protein_from_mmcif, project_protein_from_mmcif_with_limits, project_protein_from_pdb,
    project_protein_from_pdb_with_limits,
};
pub use qcschema::{
    AtomicInput, AtomicResult, Basis, ChematicMoleculeView, ComputeError, Connectivity, Driver,
    JsonObject, Provenance, QcConvertError, QcModel, QcMolecule, QcSchemaError,
    QcSchemaParseLimits, ReturnResult, chematic_to_qc_molecule, parse_atomic_input,
    parse_atomic_input_with_limits, parse_atomic_result, parse_atomic_result_with_limits,
    parse_qcschema_molecule, parse_qcschema_molecule_with_limits, qc_molecule_to_chematic,
    write_atomic_input, write_atomic_result, write_qcschema_molecule,
};
pub use record::MoleculeRecord;
pub use rxn::{
    RxnDocumentError, RxnFileParseLimits, RxnParseError, parse_rxn_document, parse_rxn_file,
    parse_rxn_file_with_limits, write_rxn_document, write_rxn_file,
};
pub use rxn_v3000::{parse_rxn_v3000, parse_rxn_v3000_with_limits, write_rxn_v3000};
pub use sdf::{
    ConformerEnsemble, SdfBatch, SdfBatchProgress, SdfBatchReader, SdfCompression, SdfDataset,
    SdfFileReader, SdfIndexedBatch, SdfInput, SdfParseLimits, SdfRawRecord, SdfReader, SdfRecord,
    SdfRecordMetadata, SdfRecordReader, SdfSelectionError, SdfSelectionLimits, SdfSourceLimits,
    SdfSourceSummary, parse_sdf_with_limits, read_sdf_conformer_ensembles, roundtrip_sdf_source,
    roundtrip_sdf_source_with_limits, single_sdf_mol_block, single_sdf_mol_block_with_limits,
    single_sdf_record, validate_sdf_source_with_limits,
};
pub use semantic::{
    AtomRef, ExpandedSemantic, PolymerEndGroup, PolymerLinkage, PolymerRepeatUnit,
    RGroupDefinition, SemanticCommand, SemanticError, SemanticExpansionLimits, SemanticId,
    SemanticModel, SemanticSGroup,
};
pub use smiles_table::{
    Delimiter, SmilesReaderOptions, SmilesRecordReader, SmilesRecordWriter, SmilesTableError,
    SmilesWriterOptions,
};
pub use tdt::{TdtError, TdtReaderOptions, TdtRecordReader, TdtRecordWriter, TdtWriterOptions};
pub use volumetric::{GridAtom, GridError, GridUnits, VolumetricGrid};
pub use xyz::{
    ExtxyzArrayReader, ExtxyzBlockReader, XyzArrayFrame, XyzColumn, XyzColumnValues,
    parse_extxyz_arrays,
};
pub use xyz::{
    ExtxyzBatch, ExtxyzBatchProgress, ExtxyzBatchReader, ExtxyzFileReader, ExtxyzReader,
    ExtxyzWriter, XyzAtom, XyzBatch, XyzBatchProgress, XyzBatchReader, XyzError, XyzFileReader,
    XyzFrame, XyzParseLimits, XyzProperty, XyzPropertyKind, XyzReader, XyzValue, XyzWriter,
    parse_extxyz, parse_extxyz_all, parse_extxyz_with_limits, parse_xyz, parse_xyz_all,
    parse_xyz_all_with_limits, parse_xyz_with_limits, write_extxyz, write_xyz,
};

pub use xyz_output::{XyzNotation, XyzWriteError, XyzWriteOptions, write_xyz_checked};

#[cfg(test)]
mod semantic_contract_tests;
#[cfg(test)]
mod xyz_contract_tests;

#[cfg(test)]
mod nucleic_acid_boundary_tests;
#[cfg(test)]
mod orca_boundary_tests;

#[cfg(test)]
mod xml_boundary_tests;

#[cfg(test)]
mod lammps_boundary_contract_tests;
#[cfg(test)]
mod mol_boundary_contract_tests;
#[cfg(test)]
mod stream_boundary_contract_tests;

#[cfg(test)]
mod docking_boundary_contract_tests;

#[cfg(test)]
mod cdxml_boundary_contract_tests;

#[cfg(test)]
mod format_limit_contract_tests;

#[cfg(test)]
mod format_bridge_boundary_contract_tests;

pub use mol2_kekule::{Mol2KekuleError, kekulize_mol2_record};
pub use mol2_rmsd::{Mol2ReferenceRmsd, Mol2RmsdError, mol2_reference_rmsds};
pub use mol2_source::{
    Mol2SourceAtomRecord, Mol2SourceBondRecord, Mol2SourceRecord, parse_mol2_source_record,
    parse_mol2_source_record_with_limits, write_mol2_source_record,
};
pub use mol2_stream::{Mol2SourceReader, Mol2StreamError, Mol2StreamLimits};

pub use pqr_pdbqt::{PqrPdbqtError, PqrPdbqtReport, pqr_to_pdbqt};

pub use mmcif::residues::{
    MmcifAtomIdentity, MmcifResidue, MmcifResidueDocument, MmcifResidueError, MmcifResidueIdentity,
    parse_mmcif_residues, parse_mmcif_residues_with_limits,
};

pub use mmcif::structure::polymer::{
    MMCIF_ENVIRONMENT_JSON_SCHEMA, MmcifAlignedResidue, MmcifAlignmentAtomPair,
    MmcifAlignmentObservation, MmcifAlignmentOmission, MmcifAlignmentOptions, MmcifAltLocFilter,
    MmcifAtomSasa, MmcifChainAlignment, MmcifChainContact, MmcifChainInstance, MmcifChainSelection,
    MmcifConnectionEndpoint, MmcifConnectionPartner, MmcifCoordinateSet, MmcifDepositedConnection,
    MmcifEnvironment, MmcifEnvironmentAtom, MmcifEnvironmentConnection, MmcifEnvironmentInstance,
    MmcifEnvironmentOptions, MmcifEnvironmentResidue, MmcifExport, MmcifExportConnection,
    MmcifExportLoss, MmcifMacromolecule, MmcifMoleculeKind, MmcifPolymerChain, MmcifPolymerKind,
    MmcifPolymerPosition, MmcifResidueSasa, MmcifSasa, MmcifSasaOptions, MmcifSasaRadiusSource,
    MmcifSecondaryStructureKind, MmcifSecondaryStructureRange, MmcifSelection, MmcifSelectionQuery,
    MmcifSequenceAlias, parse_mmcif_macromolecule, parse_mmcif_macromolecule_with_limits,
};
pub use mmcif::structure::{
    MmcifLigand, MmcifLigandSdf, MmcifObservation, MmcifResidueContact, MmcifStructure,
    MmcifStructureError, parse_mmcif_structure, parse_mmcif_structure_with_limits,
};
pub use mmcif_pdb::{MmcifPdbError, MmcifPdbReport, PdbNamespace, write_mmcif_pdb_checked};

pub use gro::{
    GroAtomRecord, GroError, GroFrame, GroParseLimits, parse_gro, parse_gro_with_limits,
};

pub use turbomole::{
    TURBOMOLE_BOHR_ANGSTROM, TurbomoleAtom, TurbomoleError, TurbomoleGeometry,
    TurbomoleParseLimits, parse_turbomole, parse_turbomole_with_limits, write_turbomole,
};

pub use rdfile::{
    RdfileData, RdfileDocument, RdfileError, RdfileKind, RdfileParseLimits, RdfileRecord,
    RdfileWriteOptions, parse_rdfile, parse_rdfile_with_limits, write_rdfile,
    write_rdfile_with_options,
};

pub use pdb_conect::{
    PdbConectError, PdbConectFrame, PdbConectLimits, PdbConectOptions, parse_pdb_conect,
    parse_pdb_conect_with_options, parse_pdb_conect_with_options_and_limits,
};

pub use gpr::{
    GprAtom, GprBond, GprBondOrder, GprCoordinate, GprError, GprParseLimits, GprPartialCharge,
    GprRecord, gpr_nominal_value, parse_gpr, parse_gpr_json, parse_gpr_with_limits, write_gpr,
    write_gpr_with_limits,
};
pub use unixyz::{
    UnixyzAtom, UnixyzError, UnixyzParseLimits, UnixyzRecord, parse_unixyz, parse_unixyz_json,
    parse_unixyz_with_limits, unixyz_nominal_value, write_unixyz, write_unixyz_with_limits,
};
pub use viewmol::{
    ViewmolAtom, ViewmolError, ViewmolParseLimits, ViewmolRecord, parse_viewmol,
    parse_viewmol_json, parse_viewmol_with_limits, write_viewmol, write_viewmol_with_limits,
};

/// Parallel Quantum Solutions Cartesian input.
pub mod pqs;
pub use pqs::{PqsAtom, PqsInput, parse_pqs, write_pqs};

/// DALTON molecular input.
pub mod dalton_input;
pub use dalton_input::{
    DaltonAtom, DaltonAtomType, DaltonInput, parse_dalton_input, write_dalton_input,
};

/// Chemical Resource Kit XML structure.
pub mod crk;
pub use crk::{CrkAtom, CrkBond, CrkRecord, parse_crk, write_crk};

/// Ball and Stick structure records.
pub mod ball_stick;
pub use ball_stick::{BallStickAtom, BallStickRecord, parse_ball_stick, write_ball_stick};

/// Cacao Cartesian structure records.
pub mod cacao;
pub use cacao::{CacaoAtom, CacaoRecord, parse_cacao, write_cacao};

/// MacroModel molecular records.
pub mod macromodel;
pub use macromodel::{
    MacroModelAtom, MacroModelConnection, MacroModelRecord, parse_macromodel, write_macromodel,
};

/// PCModel typed molecular records.
pub mod pcmodel;
pub use pcmodel::{PcmodelAtom, PcmodelBond, PcmodelRecord, parse_pcmodel, write_pcmodel};

/// Feature single-frame coordinate records.
pub mod feat;
pub use feat::{FeatAtom, FeatRecord, parse_feat, write_feat};

/// PubChem XML compound structure projection.
pub mod pubchem_xml;
pub use pubchem_xml::{
    PubchemXmlCompound, PubchemXmlConformer, PubchemXmlDocument, parse_pubchem_xml,
    write_pubchem_xml,
};

#[cfg(test)]
mod format_boundary_tests;

/// Compiles the Rust examples in this crate's README as doctests.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
