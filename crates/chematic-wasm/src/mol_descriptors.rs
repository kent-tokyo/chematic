//! Descriptor/ADMET/pKa/QSAR bindings.

use crate::{MolHandle, WASM_MAX_ATOMS, WASM_MAX_INPUT_BYTES, json_error};
use wasm_bindgen::prelude::*;

/// Total hydrogen nuclei: explicit nodes plus attached bracket/inferred H.
/// Isotopic, charged, bridging and disconnected H nodes each count once.
#[wasm_bindgen]
pub fn num_hydrogens(mol: &MolHandle) -> usize {
    chematic_chem::num_hydrogens(&mol.inner)
}

/// Validate a vendor-neutral NMR spectrum JSON document without parsing a
/// vendor-specific raw file or predicting peaks.
#[wasm_bindgen]
pub fn validate_nmr_spectrum_json(json: &str) -> String {
    serde_json::to_string(&chematic_chem::validate_nmr_json(
        json,
        &chematic_chem::NmrLimits::default(),
    ))
    .expect("NMR validation is serializable")
}

/// Fingerprint a serialized `PeriodicStructure`; invalid or oversized input
/// returns a stable JSON error rather than being treated as a retrieval hit.
#[wasm_bindgen]
pub fn periodic_structure_fingerprint_json(json: &str, source: &str) -> String {
    if json.len() > WASM_MAX_INPUT_BYTES {
        return r#"{"error":"input exceeds maximum size"}"#.into();
    }
    match serde_json::from_str::<chematic_crystal::PeriodicStructure>(json) {
        Ok(structure) => match chematic_crystal::geometry_fingerprint(
            Some(&structure),
            source,
            Default::default(),
        ) {
            Ok(result) => serde_json::to_string(&result)
                .unwrap_or_else(|_| r#"{"error":"serialization failed"}"#.into()),
            Err(error) => format!(r#"{{"error":"{error:?}"}}"#),
        },
        Err(error) => format!(
            r#"{{"error":"{}"}}"#,
            crate::escape_json_string(&error.to_string())
        ),
    }
}

/// Per-atom EState values as a JSON array of f64.
///
/// Indices match `mol.atoms()` order.  Hydrogen atoms get 0.0.
#[wasm_bindgen]
pub fn estate_indices_json(mol: &MolHandle) -> String {
    let vals = chematic_chem::estate_indices(&mol.inner);
    let parts: Vec<String> = vals.iter().map(|v| format!("{v:.4}")).collect();
    format!("[{}]", parts.join(","))
}

// ---------------------------------------------------------------------------
// Tanimoto with topological path FP (Sprint P)
// ---------------------------------------------------------------------------

/// Detect pharmacophore features for virtual screening and lead optimization.
/// Returns JSON array of features: [{type, atom_idx, neighbor_count}, ...]
#[wasm_bindgen]
pub fn pharmacophore_features_json(mol: &MolHandle) -> String {
    let features = chematic_perception::detect_features(&mol.inner);
    let parts: Vec<String> = features
        .iter()
        .map(|f| {
            let ftype = match f.ftype {
                chematic_perception::FeatureType::Donor => "Donor",
                chematic_perception::FeatureType::Acceptor => "Acceptor",
                chematic_perception::FeatureType::Aromatic => "Aromatic",
                chematic_perception::FeatureType::Hydrophobic => "Hydrophobic",
                chematic_perception::FeatureType::Positive => "Positive",
                chematic_perception::FeatureType::Negative => "Negative",
            };
            format!(
                "{{\"type\":\"{}\",\"atom\":{},\"neighbors\":{}}}",
                ftype,
                f.atom.0,
                f.neighbors.len()
            )
        })
        .collect();
    format!("[{}]", parts.join(","))
}

/// Compute 2D pharmacophore fingerprint (2048 bits) as a JSON feature count summary.
/// Returns simplified JSON with feature type counts: {Donor, Acceptor, Aromatic, Hydrophobic, Positive, Negative}
#[wasm_bindgen]
pub fn pharmacophore_fp_2d_summary(mol: &MolHandle) -> String {
    let counts = chematic_fp::pharmacophore_feature_counts(&mol.inner);
    format!(
        "{{\"Donor\":{},\"Acceptor\":{},\"Aromatic\":{},\"Hydrophobic\":{},\"Positive\":{},\"Negative\":{}}}",
        counts[0], counts[1], counts[2], counts[3], counts[4], counts[5]
    )
}

/// MQN descriptor (42 integer values: Molecular Quantum Numbers).
#[wasm_bindgen]
pub fn mqn_json(mol: &MolHandle) -> String {
    let desc = chematic_chem::mqn(&mol.inner);
    let values: Vec<String> = desc.iter().map(|&v| v.to_string()).collect();
    format!("[{}]", values.join(","))
}

/// AutoCorr2D descriptor (7 values: topological distance lags 1-7).
#[wasm_bindgen]
pub fn autocorr_2d_json(mol: &MolHandle) -> String {
    let ac = chematic_chem::autocorr_2d(&mol.inner);
    format!(
        "[{:.4},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4}]",
        ac[0], ac[1], ac[2], ac[3], ac[4], ac[5], ac[6]
    )
}

/// XLogP3 partition coefficient (alternative to Crippen LogP).
/// Returns JSON: `{"xlogp3": float}`.
#[wasm_bindgen]
pub fn xlogp3_json(mol: &MolHandle) -> String {
    let v = chematic_chem::xlogp3(&mol.inner);
    format!(r#"{{"xlogp3":{v:.4}}}"#)
}

/// Per-atom XLogP3 contributions.
/// Returns JSON array of floats (one per heavy atom).
#[wasm_bindgen]
pub fn xlogp3_per_atom_json(mol: &MolHandle) -> String {
    let vals = chematic_chem::xlogp3_per_atom(&mol.inner);
    let parts: Vec<String> = vals.iter().map(|v| format!("{v:.4}")).collect();
    format!("[{}]", parts.join(","))
}

/// chematic's approximate Synthetic Accessibility Score (1 = easy, 10 = hard).
/// It is not RDKit's SA score and the values are not comparable. `sa_score`
/// was removed in 1.4.0: the 2.9 MB table behind RDKit's value is not in WASM.
#[wasm_bindgen]
pub fn approximate_sa_score(mol: &MolHandle) -> f64 {
    chematic_chem::approximate_sa_score(&mol.inner)
}

/// RDKit's full 2D descriptor list (`Descriptors.CalcMolDescriptors`,
/// RDKit 2026.09.3) as a JSON object whose keys keep RDKit's order;
/// `null` where RDKit raises.
#[wasm_bindgen]
pub fn rdkit_descriptor_list_json(mol: &MolHandle) -> String {
    let parts: Vec<String> = chematic_chem::rdkit_descriptor_map(&mol.inner)
        .into_iter()
        .map(|(name, value)| {
            let value = serde_json::Number::from_f64(value)
                .map_or_else(|| "null".to_string(), |n| n.to_string());
            format!("\"{name}\":{value}")
        })
        .collect();
    format!("{{{}}}", parts.join(","))
}

/// SlogP_VSA descriptors (12 bins) as a JSON array.
#[wasm_bindgen]
pub fn slogp_vsa_json(mol: &MolHandle) -> String {
    let v = chematic_chem::slogp_vsa(&mol.inner);
    let parts: Vec<String> = v.iter().map(|x| format!("{x:.4}")).collect();
    format!("[{}]", parts.join(","))
}

/// SMR_VSA descriptors (10 bins) as a JSON array.
#[wasm_bindgen]
pub fn smr_vsa_json(mol: &MolHandle) -> String {
    let v = chematic_chem::smr_vsa(&mol.inner);
    let parts: Vec<String> = v.iter().map(|x| format!("{x:.4}")).collect();
    format!("[{}]", parts.join(","))
}

/// PEOE_VSA descriptors (14 bins) as a JSON array.
#[wasm_bindgen]
pub fn peoe_vsa_json(mol: &MolHandle) -> String {
    let v = chematic_chem::peoe_vsa(&mol.inner);
    let parts: Vec<String> = v.iter().map(|x| format!("{x:.4}")).collect();
    format!("[{}]", parts.join(","))
}

// ---------------------------------------------------------------------------
// Sprint T: named functional groups, atom info, per-atom color
// ---------------------------------------------------------------------------

/// All scalar molecular descriptors as a single JSON object.
///
/// Keys use camelCase and match the individual `MolHandle` method names.
/// Drug-likeness rule outcomes are included as boolean fields.
#[wasm_bindgen]
pub fn get_descriptors_json(mol: &MolHandle) -> String {
    let m = &mol.inner;
    format!(
        concat!(
            "{{",
            // Exact mass is an oracle-facing value.  Keep the full f64 text
            // representation here; Explorer formats it only at display time.
            // Rounding this JSON field made the Worker disagree with the
            // native CLI and MolHandle::exact_mass after isotope-table fixes.
            "\"mw\":{mw:.4},\"exactMass\":{em},\"tpsa\":{tpsa:.4},",
            "\"logP\":{logp:.4},\"molarRefractivity\":{mr:.4},",
            "\"hbd\":{hbd},\"hba\":{hba},\"rotatableBonds\":{rb},",
            "\"heavyAtomCount\":{hac},\"ringCount\":{rc},",
            "\"aromaticRingCount\":{arc},\"numHeteroatoms\":{nh},",
            "\"numStereocenters\":{nsc},\"numSpiroAtoms\":{nsp},",
            "\"numBridgeheadAtoms\":{nbh},\"fsp3\":{fsp3:.4},",
            "\"qed\":{qed:.4},\"approximateSaScore\":{sa:.4},",
            "\"formalChargeSum\":{fc},\"labuteASA\":{asa:.4},",
            "\"bertzCT\":{bertz:.4},\"wienerIndex\":{wi:.4},",
            "\"lipinskiPasses\":{lip},\"veberPasses\":{veb},",
            "\"eganPasses\":{egan},\"ghosePasses\":{ghose},",
            "\"reosPasses\":{reos},\"painsPasses\":{pains},",
            "\"bbbScore\":{bbb:.4},\"bbbPasses\":{bbp},",
            "\"caco2\":{caco:.4},\"hergRisk\":{herg:.4},",
            "\"cyp3a4Risk\":{cyp:.4},",
            "\"pkaAcid\":{acid},\"pkaBase\":{base}",
            "}}"
        ),
        mw = chematic_chem::molecular_weight(m),
        em = chematic_chem::exact_mass(m),
        tpsa = chematic_chem::tpsa(m),
        logp = chematic_chem::logp_crippen(m),
        mr = chematic_chem::molar_refractivity(m),
        hbd = chematic_chem::hbd_count(m),
        hba = chematic_chem::hba_count(m),
        rb = chematic_chem::rotatable_bond_count(m),
        hac = chematic_chem::heavy_atom_count(m),
        rc = chematic_chem::ring_count(m),
        arc = chematic_chem::aromatic_ring_count(m),
        nh = chematic_chem::num_heteroatoms(m),
        nsc = chematic_chem::num_stereocenters(m),
        nsp = chematic_chem::num_spiro_atoms(m),
        nbh = chematic_chem::num_bridgehead_atoms(m),
        fsp3 = chematic_chem::fsp3(m),
        qed = chematic_chem::qed(m),
        sa = chematic_chem::approximate_sa_score(m),
        fc = chematic_chem::formal_charge_sum(m),
        asa = chematic_chem::labute_asa(m),
        bertz = chematic_chem::bertz_ct(m),
        wi = chematic_chem::wiener_index(m),
        lip = chematic_chem::lipinski_passes(m),
        veb = chematic_chem::veber_passes(m),
        egan = chematic_chem::egan_passes(m),
        ghose = chematic_chem::ghose_passes(m),
        reos = chematic_chem::reos_passes(m),
        pains = chematic_chem::pains_passes(m),
        bbb = chematic_chem::bbb_score(m),
        bbp = chematic_chem::bbb_passes(m),
        caco = chematic_chem::caco2_permeability(m),
        herg = chematic_chem::herg_risk_score(m),
        cyp = chematic_chem::cyp3a4_inhibition_risk(m),
        acid = chematic_chem::pka_acid(m).map_or("null".to_string(), |v| format!("{v:.2}")),
        base = chematic_chem::pka_base(m).map_or("null".to_string(), |v| format!("{v:.2}")),
    )
}

/// RDKit-compatibility descriptor profile as JSON.
///
/// This is deliberately separate from [`get_descriptors_json`]: the latter is
/// the historical native profile, while this profile uses the opt-in RDKit
/// molecular-weight, HBA, and aromatic-ring implementations.  Keeping the
/// boundary explicit prevents a compatibility correction from silently
/// changing the browser's native descriptor contract.
#[wasm_bindgen]
pub fn get_rdkit_descriptors_json(mol: &MolHandle) -> String {
    let m = &mol.inner;
    serde_json::json!({
        "molecular_weight": chematic_chem::rdkit_molecular_weight(m),
        "hba": chematic_chem::rdkit_hba_count(m),
        "hbd": chematic_chem::hbd_count(m),
        "tpsa": chematic_chem::tpsa(m),
        "logp": chematic_chem::logp_crippen(m),
        "molar_refractivity": chematic_chem::molar_refractivity(m),
        "fsp3": chematic_chem::fsp3(m),
        "aromatic_ring_count": chematic_chem::rdkit_aromatic_ring_count(m),
    })
    .to_string()
}

// ---------------------------------------------------------------------------
// pKa + ADMET JSON functions
// ---------------------------------------------------------------------------

/// Predict pKa for all ionizable sites in a molecule.
///
/// Returns a JSON array: `[{"atom_idx":8,"pka":4.0,"type":"acid","group":"carboxylic_acid"},...]`
///
/// Returns `[]` if no ionizable sites are found, or `{"error":"..."}` on parse failure.
#[wasm_bindgen]
pub fn predict_pka_json(smiles: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return json_error(format!(
            "SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        ));
    }
    let mol = match chematic_smiles::parse(smiles) {
        Ok(m) => m,
        Err(e) => return json_error(e),
    };
    if mol.atom_count() > WASM_MAX_ATOMS {
        return json_error(format!(
            "SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"
        ));
    }
    let sites = chematic_chem::predict_pka(&mol);
    if sites.is_empty() {
        return "[]".to_string();
    }
    let items: Vec<String> = sites
        .iter()
        .map(|s| {
            let type_str = match s.site_type {
                chematic_chem::PkaSiteType::Acid => "acid",
                chematic_chem::PkaSiteType::Base => "base",
            };
            format!(
                r#"{{"atom_idx":{},"pka":{:.2},"type":"{}","group":"{}"}}"#,
                s.atom_idx.0, s.pka, type_str, s.group_name
            )
        })
        .collect();
    format!("[{}]", items.join(","))
}

/// Compute a full ADMET property profile for a molecule.
///
/// Returns a JSON object with fields:
/// `bbb_score`, `bbb_passes`, `caco2`, `herg_risk`, `cyp3a4_risk`,
/// `pka_acid` (null if absent), `pka_base` (null if absent),
/// `esol`, `logd74`, `mw`, `logp`, `tpsa`, `hbd`, `hba`, `rotatable_bonds`
///
/// Returns `{"error":"..."}` on parse failure.
#[wasm_bindgen]
pub fn admet_profile_json(smiles: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return json_error(format!(
            "SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        ));
    }
    let mol = match chematic_smiles::parse(smiles) {
        Ok(m) => m,
        Err(e) => return json_error(e),
    };
    if mol.atom_count() > WASM_MAX_ATOMS {
        return json_error(format!(
            "SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"
        ));
    }
    let p = chematic_chem::admet_profile(&mol);
    let acid_str = p.pka_acid.map_or("null".to_string(), |v| format!("{v:.2}"));
    let base_str = p.pka_base.map_or("null".to_string(), |v| format!("{v:.2}"));
    let egg = chematic_chem::boiled_egg(&mol);
    format!(
        concat!(
            "{{",
            "\"bbb_score\":{bbb:.4},\"bbb_passes\":{bbp},",
            "\"caco2\":{caco:.4},\"herg_risk\":{herg:.4},",
            "\"cyp3a4_risk\":{cyp:.4},",
            "\"pka_acid\":{acid},\"pka_base\":{base},",
            "\"esol\":{esol:.4},\"logd74\":{logd:.4},",
            "\"mw\":{mw:.4},\"logp\":{logp:.4},\"tpsa\":{tpsa:.4},",
            "\"hbd\":{hbd},\"hba\":{hba},\"rotatable_bonds\":{rb},",
            "\"gi_absorbed\":{gi},\"bbb_penetrant\":{bbbp}",
            "}}"
        ),
        bbb = p.bbb_score,
        bbp = p.bbb_passes,
        caco = p.caco2,
        herg = p.herg_risk,
        cyp = p.cyp3a4_risk,
        acid = acid_str,
        base = base_str,
        esol = p.esol,
        logd = p.logd74,
        mw = p.mw,
        logp = p.logp,
        tpsa = p.tpsa,
        hbd = p.hbd,
        hba = p.hba,
        rb = p.rotatable_bonds,
        gi = egg.gi_absorbed,
        bbbp = egg.bbb_penetrant,
    )
}

/// Predict GI absorption and BBB penetration using the BOILED-Egg method
/// (Daina & Zoete 2016).
///
/// Returns JSON: `{"gi_absorbed":bool,"bbb_penetrant":bool,"logp":f64,"tpsa":f64}`
#[wasm_bindgen]
pub fn boiled_egg_json(smiles: &str) -> String {
    if smiles.len() > WASM_MAX_INPUT_BYTES {
        return json_error(format!(
            "SMILES exceeds maximum input size ({} > {WASM_MAX_INPUT_BYTES} bytes)",
            smiles.len()
        ));
    }
    let mol = match chematic_smiles::parse(smiles) {
        Ok(m) => m,
        Err(e) => return json_error(e),
    };
    if mol.atom_count() > WASM_MAX_ATOMS {
        return json_error(format!(
            "SMILES exceeds maximum atom count ({WASM_MAX_ATOMS})"
        ));
    }
    let e = chematic_chem::boiled_egg(&mol);
    format!(
        r#"{{"gi_absorbed":{},"bbb_penetrant":{},"logp":{:.4},"tpsa":{:.4}}}"#,
        e.gi_absorbed, e.bbb_penetrant, e.logp, e.tpsa
    )
}

// ---------------------------------------------------------------------------
// Sprint X: V3000 read, 3D minimization, SDF properties, highlighted grid
// ---------------------------------------------------------------------------

/// PAINS structural alert names matched by `mol` as a JSON array.
///
/// Returns `[]` when no alerts fire, or e.g. `["ene_six_het_A(483)"]`.
/// Use alongside `pains_passes()` to know *which* alerts triggered.
#[wasm_bindgen]
pub fn pains_matches_json(mol: &MolHandle) -> String {
    let names = chematic_chem::pains_matches(&mol.inner);
    let parts: Vec<String> = names
        .iter()
        .map(|n| serde_json::to_string(n).expect("serializing alert name cannot fail"))
        .collect();
    format!("[{}]", parts.join(","))
}

/// Brenk structural-alert identifiers matched by `mol` as a JSON array.
///
/// Returns `[]` when no alerts fire. Identifiers and ordering are identical to
/// the Rust, Python, and MCP bindings.
#[wasm_bindgen]
pub fn brenk_matches_json(mol: &MolHandle) -> String {
    serde_json::to_string(&chematic_chem::brenk_matches(&mol.inner))
        .expect("Brenk alert identifiers are serializable")
}

/// Parse `smiles` and return a complete Brenk report as JSON.
///
/// The stable result shape is `{"passes":boolean,"alerts":string[]}`.
/// Invalid or oversized SMILES throw the same ordinary JavaScript input error
/// as `parse_smiles`; this function never converts invalid input into a clean
/// report.
#[wasm_bindgen]
pub fn brenk_report_json(smiles: &str) -> Result<String, JsValue> {
    let mol = crate::parse_smiles(smiles)?;
    let (passes, alerts) = chematic_chem::brenk_passes_and_matches(&mol.inner);
    serde_json::to_string(&serde_json::json!({
        "passes": passes,
        "alerts": alerts,
    }))
    .map_err(|error| JsValue::from_str(&error.to_string()))
}

/// CIP stereo assignments as a JSON array of `{atomIdx, cipCode}` objects.
/// From 1.4.0 this is the accurate engine's output, equal to
/// [`cip_assignments_accurate_json`] (before, the old fast labels, now
/// [`cip_assignments_legacy_json`]).
///
/// `cipCode` is one of `"R"`, `"S"`, `"E"`, or `"Z"`.
/// Returns `[]` for molecules with no specified stereocenters.
#[wasm_bindgen]
pub fn cip_assignments_json(mol: &MolHandle) -> String {
    cip_assignments_accurate_json(mol)
}

/// The old fast CIP labels, as a JSON array of `{atomIdx, cipCode}` objects.
/// They disagree with RDKit's `rdCIPLabeler` on ring centres; for reproducing
/// pre-1.4.0 output only.
#[wasm_bindgen]
pub fn cip_assignments_legacy_json(mol: &MolHandle) -> String {
    let assignment = chematic_chem::assign_cip_legacy(&mol.inner);
    cip_code_pairs_to_json(&assignment.assignments)
}

/// CIP stereo assignments via the accurate hierarchical-digraph engine, as a JSON
/// array of `{atomIdx, cipCode}` objects -- same shape as [`cip_assignments_json`],
/// but merges the accurate engine's tetrahedral R/S (~99.6% oracle-stable agreement,
/// see `docs/rfcs/cip_accurate_rfc.md`), E/Z ranked by the same engine and legacy's
/// allene answers. Atoms it can't resolve are omitted here -- see
/// [`cip_unresolved_json`] -- never a silently-guessed label. A phosphorus on an
/// unsaturated ring (cyclophosphazene) gets RDKit's CIPLabeler label, which flips
/// with the ring's Kekulé spelling; its object carries `"kekuleDependent": true`.
/// `seqCis` and `seqTrans` entries carry `bondIdx` and `bondAtoms`.
/// Configured odd cumulenes carry the full path as `cumuleneAtoms`, from `atomIdx`.
/// Saturated ring lone-pair centres use the molecule's recorded ligand order.
/// Returns `"null"` on an internal engine error (budget-independent computations
/// should not normally hit this).
#[wasm_bindgen]
pub fn cip_assignments_accurate_json(mol: &MolHandle) -> String {
    let Ok((result, bonds)) =
        chematic_chem::assign_accurate_cip_with_double_bond_labels(&mol.inner)
    else {
        return "null".to_string();
    };
    let mut parts = cip_code_parts(&result.assignments, |idx| {
        chematic_chem::cip_label_depends_on_kekule_spelling(&mol.inner, idx)
    });
    // An E/Z bond whose first atom is itself an R/S centre has no atom
    // entry to carry it.
    parts.extend(bonds.iter().filter_map(|&(idx, code)| {
        let absolute = code.absolute()?;
        let bond = mol.inner.bond(idx);
        (!result.assignments.contains(&(bond.atom1, absolute))).then(|| {
            serde_json::json!({"atomIdx": bond.atom1.0, "bondIdx": idx.0,
            "bondAtoms": [bond.atom1.0, bond.atom2.0], "cipCode": code.as_str()})
            .to_string()
        })
    }));
    parts.extend(
        bonds
            .into_iter()
            .filter(|(_, code)| code.absolute().is_none())
            .map(|(idx, code)| {
                let bond = mol.inner.bond(idx);
                serde_json::json!({"atomIdx": bond.atom1.0, "bondIdx": idx.0,
                "bondAtoms": [bond.atom1.0, bond.atom2.0], "cipCode": code.as_str()})
                .to_string()
            }),
    );
    parts.extend(
        chematic_chem::assign_cumulene_ez(&mol.inner)
            .into_iter()
            .map(|axis| {
                let atoms: Vec<_> = axis.atoms.iter().map(|atom| atom.0).collect();
                let code = if axis.descriptor == chematic_core::CipCode::E {
                    "E"
                } else {
                    "Z"
                };
                serde_json::json!({"atomIdx": atoms[0], "cumuleneAtoms": atoms, "cipCode": code})
                    .to_string()
            }),
    );
    format!("[{}]", parts.join(","))
}

/// Atoms the accurate CIP engine could not resolve a tetrahedral R/S for, as a JSON
/// array of `{atomIdx, reason}` objects. `reason` is `"tied"` (a genuine CIP-rule tie,
/// not a missing rule), `"budgetExceeded"`, or `"oracleUnstable"`. Always `[]` for the legacy engine (see
/// [`cip_assignments_json`]) -- it never reports "I don't know". Returns `"null"` on
/// an internal engine error.
#[wasm_bindgen]
pub fn cip_unresolved_json(mol: &MolHandle) -> String {
    match chematic_chem::assign_cip_with_mode(&mol.inner, chematic_chem::CipMode::Accurate) {
        Ok(result) => {
            let parts: Vec<String> = result
                .unresolved
                .iter()
                .map(|(idx, reason)| {
                    let reason_str = match reason {
                        chematic_chem::CipUnresolvedReason::Tied => "tied",
                        chematic_chem::CipUnresolvedReason::BudgetExceeded => "budgetExceeded",
                        chematic_chem::CipUnresolvedReason::OracleUnstable => "oracleUnstable",
                        chematic_chem::CipUnresolvedReason::LonePairCenter => "lonePairCenter",
                    };
                    format!("{{\"atomIdx\":{},\"reason\":\"{}\"}}", idx.0, reason_str)
                })
                .collect();
            format!("[{}]", parts.join(","))
        }
        Err(_) => "null".to_string(),
    }
}

fn cip_code_pairs_to_json(pairs: &[(chematic_core::AtomIdx, chematic_core::CipCode)]) -> String {
    format!("[{}]", cip_code_parts(pairs, |_| false).join(","))
}

/// [`cip_code_pairs_to_json`] with `"kekuleDependent": true` on the atoms
/// `kekule_dependent` selects.
fn cip_code_parts(
    pairs: &[(chematic_core::AtomIdx, chematic_core::CipCode)],
    kekule_dependent: impl Fn(chematic_core::AtomIdx) -> bool,
) -> Vec<String> {
    pairs
        .iter()
        .map(|(idx, code)| {
            let code_str = match code {
                chematic_core::CipCode::R => "R",
                chematic_core::CipCode::S => "S",
                chematic_core::CipCode::E => "E",
                chematic_core::CipCode::Z => "Z",
                chematic_core::CipCode::LowerR => "r",
                chematic_core::CipCode::LowerS => "s",
            };
            let mut mark = String::new();
            if kekule_dependent(*idx) {
                mark.push_str(",\"kekuleDependent\":true");
            }
            format!(
                "{{\"atomIdx\":{},\"cipCode\":\"{}\"{mark}}}",
                idx.0, code_str
            )
        })
        .collect()
}

/// Parse a ChemDraw XML (CDXML) string into a `MolHandle`.
///
/// Compute an HDF fingerprint and return it as a JSON array of float32 values.
///
/// Returns a unit-norm vector of length `dim` as a JSON number array.
/// Use cosine dot product for similarity: `a · b = sum(a[i]*b[i])`.
///
/// ```js
/// const fp = JSON.parse(hdf_json(mol));        // float[] of length 1024
/// const sim = fp.reduce((s, v, i) => s + v * fp2[i], 0);  // cosine similarity
/// ```
#[wasm_bindgen]
pub fn hdf_json(mol: &MolHandle, dim: usize, radius: usize, seed: u64) -> String {
    let config = chematic_fp::HdfConfig { dim, radius, seed };
    let fp = chematic_fp::hdf(&mol.inner, &config);
    serde_json::to_string(&fp.0).unwrap_or_default()
}

/// Per-atom Crippen LogP contributions as a JSON array of f64.
///
/// Index `i` corresponds to atom `i` in `mol.atoms()` order.
#[wasm_bindgen]
pub fn logp_per_atom_json(mol: &MolHandle) -> String {
    let vals = chematic_chem::logp_crippen_per_atom(&mol.inner);
    let parts: Vec<String> = vals.iter().map(|v| format!("{v:.4}")).collect();
    format!("[{}]", parts.join(","))
}

/// Per-atom molar refractivity contributions as a JSON array of f64.
#[wasm_bindgen]
pub fn mr_per_atom_json(mol: &MolHandle) -> String {
    let vals = chematic_chem::mr_per_atom(&mol.inner);
    let parts: Vec<String> = vals.iter().map(|v| format!("{v:.4}")).collect();
    format!("[{}]", parts.join(","))
}

/// Per-atom Labute approximate surface area contributions as a JSON array of f64.
///
/// Non-finite values (single-atom molecules etc.) are emitted as JSON `null`.
#[wasm_bindgen]
pub fn labute_asa_per_atom_json(mol: &MolHandle) -> String {
    let vals = chematic_chem::labute_asa_per_atom(&mol.inner);
    let parts: Vec<String> = vals
        .iter()
        .map(|v| {
            if v.is_finite() {
                format!("{v:.4}")
            } else {
                "null".to_string()
            }
        })
        .collect();
    format!("[{}]", parts.join(","))
}

#[cfg(test)]
mod cip_json_tests {
    use super::*;

    #[test]
    fn accurate_cip_json_uses_the_selected_readers_ligand_order() {
        let raw = MolHandle {
            inner: std::rc::Rc::new(chematic_smiles::parse("C[N@]1C[C@H]1C").unwrap()),
        };
        let rdkit = raw.rdkit_parsed().unwrap();
        let nitrogen_code = |mol: &MolHandle| {
            let values: Vec<serde_json::Value> =
                serde_json::from_str(&cip_assignments_accurate_json(mol)).unwrap();
            values
                .into_iter()
                .find(|entry| entry["atomIdx"] == 1)
                .unwrap()
        };
        assert_eq!(
            nitrogen_code(&raw),
            serde_json::json!({"atomIdx": 1, "cipCode": "R"})
        );
        assert_eq!(
            nitrogen_code(&rdkit),
            serde_json::json!({"atomIdx": 1, "cipCode": "R"})
        );
    }

    #[test]
    fn accurate_cip_json_marks_kekule_dependent_phosphorus() {
        // RDKit 2026.03.6 rdCIPLabeler: atom 1 S, atom 12 R.
        let mol = MolHandle {
            inner: std::rc::Rc::new(
                chematic_smiles::parse("N[P@]1(Cl)=NP(N2CC2)(N2CC2)=N[P@](N)(Cl)=N1").unwrap(),
            ),
        };
        assert_eq!(
            cip_assignments_accurate_json(&mol),
            "[{\"atomIdx\":1,\"cipCode\":\"S\",\"kekuleDependent\":true},\
             {\"atomIdx\":12,\"cipCode\":\"R\",\"kekuleDependent\":true}]"
        );
        assert_eq!(cip_unresolved_json(&mol), "[]");
        let plain = MolHandle {
            inner: std::rc::Rc::new(chematic_smiles::parse("C[C@H](N)O").unwrap()),
        };
        assert_eq!(
            cip_assignments_accurate_json(&plain),
            "[{\"atomIdx\":1,\"cipCode\":\"R\"}]"
        );
    }
}
