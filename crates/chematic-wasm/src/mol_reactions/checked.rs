//! Reaction application with explicit outcome accounting.

use crate::{WASM_MAX_ATOMS, WASM_MAX_BATCH_ITEMS, WASM_MAX_INPUT_BYTES, WASM_MAX_OUTPUT_BYTES};
use serde::Serialize;
use wasm_bindgen::prelude::*;

#[derive(Serialize)]
struct ReactantAtomJson {
    reactant: usize,
    atom: u32,
}

#[derive(Serialize)]
struct ProductRejectionAtomJson {
    atom_index: u32,
    atom_map: Option<u16>,
    element: &'static str,
    explicit_hydrogen_count: Option<u8>,
    observed_valence: Option<i16>,
    max_allowed_valence: Option<i16>,
}

#[derive(Serialize)]
struct ProductRejectionJson {
    product_index: usize,
    accepted: bool,
    reason: Option<&'static str>,
    atoms: Vec<ProductRejectionAtomJson>,
}

#[derive(Serialize)]
struct CheckedReactionResponse {
    profile: &'static str,
    status: &'static str,
    reason: Option<&'static str>,
    detail: Option<String>,
    products: Vec<Vec<String>>,
    product_atom_sources: Vec<Vec<Vec<Option<ReactantAtomJson>>>>,
    product_template_maps: Vec<Vec<Vec<Option<u16>>>>,
    rejection_diagnostics: Vec<Vec<ProductRejectionJson>>,
    accepted_matches: usize,
    applied_products: usize,
    valence_rejected_matches: usize,
    truncated_matches: bool,
}

impl CheckedReactionResponse {
    fn refusal(
        profile: &'static str,
        status: &'static str,
        reason: &'static str,
        detail: impl Into<String>,
    ) -> Self {
        Self {
            profile,
            status,
            reason: Some(reason),
            detail: Some(detail.into()),
            products: Vec::new(),
            product_atom_sources: Vec::new(),
            product_template_maps: Vec::new(),
            rejection_diagnostics: Vec::new(),
            accepted_matches: 0,
            applied_products: 0,
            valence_rejected_matches: 0,
            truncated_matches: false,
        }
    }

    fn json(&self) -> String {
        serde_json::to_string(self).expect("checked reaction response is JSON-serializable")
    }
}

fn prepare_checked_reaction(
    smirks: &str,
    reactants_smiles: &str,
    rdkit_compat: bool,
    profile: &'static str,
) -> Result<
    (
        Vec<chematic_core::Molecule>,
        Option<std::sync::Arc<chematic_rxn::PreparedReaction>>,
    ),
    String,
> {
    if smirks.len() > WASM_MAX_INPUT_BYTES || reactants_smiles.len() > WASM_MAX_INPUT_BYTES {
        return Err(CheckedReactionResponse::refusal(
            profile,
            "typed_refusal",
            "input_too_large",
            format!("reaction input exceeds {WASM_MAX_INPUT_BYTES} bytes"),
        )
        .json());
    }
    if reactants_smiles.split('|').count() > WASM_MAX_BATCH_ITEMS {
        return Err(CheckedReactionResponse::refusal(
            profile,
            "typed_refusal",
            "reactant_count_limit",
            format!("reactant count exceeds {WASM_MAX_BATCH_ITEMS}"),
        )
        .json());
    }
    let mut reactants = Vec::new();
    for smiles in reactants_smiles.split('|') {
        let mol = chematic_smiles::parse(smiles.trim()).map_err(|error| {
            CheckedReactionResponse::refusal(
                profile,
                "typed_refusal",
                "smiles_parse",
                error.to_string(),
            )
            .json()
        })?;
        if mol.atom_count() > WASM_MAX_ATOMS {
            return Err(CheckedReactionResponse::refusal(
                profile,
                "typed_refusal",
                "reactant_too_large",
                format!("reactant exceeds {WASM_MAX_ATOMS} atoms"),
            )
            .json());
        }
        reactants.push(mol);
    }
    // The RDKit profile prepares its own reading of the template.
    if rdkit_compat {
        return Ok((reactants, None));
    }
    let prepared = chematic_rxn::PreparedReaction::shared(smirks).map_err(|error| {
        CheckedReactionResponse::refusal(
            profile,
            "typed_refusal",
            "smirks_parse",
            error.to_string(),
        )
        .json()
    })?;
    Ok((reactants, Some(prepared)))
}

fn checked_reaction_response(
    profile: &'static str,
    report: chematic_rxn::TracedReactionTransformReport,
    rejection_diagnostics: Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
) -> CheckedReactionResponse {
    let diagnostics = report.diagnostics;
    let mut result = CheckedReactionResponse {
        profile,
        status: if diagnostics.valence_rejected_matches > 0 || diagnostics.truncated_matches {
            if report.products.is_empty() {
                "typed_refusal"
            } else {
                "partial_products"
            }
        } else if report.products.is_empty() {
            "no_match"
        } else {
            "products"
        },
        reason: if diagnostics.truncated_matches {
            Some("truncated_matches")
        } else if diagnostics.valence_rejected_matches > 0 {
            Some("product_valence")
        } else {
            None
        },
        detail: None,
        products: Vec::new(),
        product_atom_sources: Vec::new(),
        product_template_maps: Vec::new(),
        rejection_diagnostics: rejection_diagnostics
            .into_iter()
            .map(|set| {
                set.into_iter()
                    .map(|product| ProductRejectionJson {
                        product_index: product.product_index,
                        accepted: product.accepted,
                        reason: product.reason.map(|reason| reason.reason_code()),
                        atoms: product
                            .atoms
                            .into_iter()
                            .map(|atom| ProductRejectionAtomJson {
                                atom_index: atom.atom.0,
                                atom_map: atom.template_map,
                                element: atom.element.symbol(),
                                explicit_hydrogen_count: atom.explicit_hydrogen_count,
                                observed_valence: atom.observed_valence,
                                max_allowed_valence: atom.max_allowed_valence,
                            })
                            .collect(),
                    })
                    .collect()
            })
            .collect(),
        accepted_matches: diagnostics.accepted_matches,
        applied_products: diagnostics.applied_products,
        valence_rejected_matches: diagnostics.valence_rejected_matches,
        truncated_matches: diagnostics.truncated_matches,
    };
    if report.products.len() > WASM_MAX_BATCH_ITEMS
        || report.products.iter().any(|set| {
            set.len() > WASM_MAX_BATCH_ITEMS
                || set
                    .iter()
                    .any(|product| product.molecule.atom_count() > WASM_MAX_ATOMS)
        })
    {
        result.status = "typed_refusal";
        result.reason = Some("result_too_large");
        result.detail = Some("reaction products exceed WASM limits".to_string());
    } else {
        for set in report.products {
            let mut smiles_set = Vec::with_capacity(set.len());
            let mut source_set = Vec::with_capacity(set.len());
            let mut map_set = Vec::with_capacity(set.len());
            for product in set {
                let (smiles, output_order) =
                    chematic_smiles::canonical_smiles_with_atom_order(&product.molecule);
                smiles_set.push(smiles);
                source_set.push(
                    output_order
                        .iter()
                        .map(|index| {
                            let source = product.atom_sources[index.0 as usize];
                            source.map(|source| ReactantAtomJson {
                                reactant: source.reactant,
                                atom: source.atom.0,
                            })
                        })
                        .collect(),
                );
                map_set.push(
                    output_order
                        .iter()
                        .map(|index| product.template_maps[index.0 as usize])
                        .collect(),
                );
            }
            result.products.push(smiles_set);
            result.product_atom_sources.push(source_set);
            result.product_template_maps.push(map_set);
        }
    }
    result
}

/// Apply a SMIRKS template with explicit outcome accounting as a JSON string.
///
/// `reactants_smiles` is pipe-separated, as for [`run_reactants`]. With
/// `rdkit_compat = true`, matching and product stereochemistry follow pinned
/// RDKit 2026.03.6; inputs it cannot reproduce return `typed_unsupported` and
/// a stable reason code (`ambiguous_stereo_bond_order`,
/// `ez_reactant_template_semantics`, `chiral_reactant_template_semantics`)
/// instead of an apparently compatible product. Native semantics and the
/// existing [`run_reactants`] API are unchanged. Product graph/origin/
/// template-map parity remains a separate oracle gate. Source indices and
/// product-template map labels are returned alongside the product SMILES;
/// their atom positions match the canonical SMILES parse order.
///
/// The JSON fields mirror Python's `run_smirks_checked`: `status`, `reason`,
/// `detail`, `products`, `accepted_matches`, `applied_products`,
/// `valence_rejected_matches`, and `truncated_matches`, plus `profile`,
/// `product_atom_sources`, and `product_template_maps`.
#[wasm_bindgen]
pub fn run_reactants_checked(smirks: &str, reactants_smiles: &str, rdkit_compat: bool) -> String {
    let profile = if rdkit_compat {
        "rdkit-2026.03.6"
    } else {
        "native"
    };
    let (reactants, prepared) =
        match prepare_checked_reaction(smirks, reactants_smiles, rdkit_compat, profile) {
            Ok(prepared) => prepared,
            Err(refusal_json) => return refusal_json,
        };
    let refs: Vec<_> = reactants.iter().collect();
    let limits = chematic_rxn::ReactionTransformLimits {
        max_matches: WASM_MAX_BATCH_ITEMS,
    };
    let (report, rejection_diagnostics) = match &prepared {
        Some(prepared) => {
            match prepared.run_reactants_traced_with_rejection_diagnostics(&refs, &limits) {
                Ok(detailed) => (detailed.report, detailed.rejection_diagnostics),
                Err(error) => {
                    let reason = match &error {
                        chematic_rxn::TransformError::ResourceLimit { .. } => "resource_limit",
                        chematic_rxn::TransformError::ReactantCountMismatch { .. } => {
                            "reactant_count_mismatch"
                        }
                        chematic_rxn::TransformError::SmirksParse(_) => "smirks_parse",
                        _ => "transform_error",
                    };
                    return CheckedReactionResponse::refusal(
                        profile,
                        "typed_refusal",
                        reason,
                        error.to_string(),
                    )
                    .json();
                }
            }
        }
        None => match chematic_rxn::run_reactants_traced_rdkit_2026_03_6_detailed(
            smirks, &refs, &limits,
        ) {
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Report(report)) => {
                (report.report, report.rejection_diagnostics)
            }
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Unsupported(unsupported)) => {
                return CheckedReactionResponse::refusal(
                    profile,
                    "typed_unsupported",
                    unsupported.reason_code(),
                    "RDKit 2026.03.6 reaction semantics cannot be reproduced for this input",
                )
                .json();
            }
            Err(error) => {
                let reason = match &error {
                    chematic_rxn::TransformError::ResourceLimit { .. } => "resource_limit",
                    chematic_rxn::TransformError::ReactantCountMismatch { .. } => {
                        "reactant_count_mismatch"
                    }
                    chematic_rxn::TransformError::SmirksParse(_) => "smirks_parse",
                    _ => "transform_error",
                };
                return CheckedReactionResponse::refusal(
                    profile,
                    "typed_refusal",
                    reason,
                    error.to_string(),
                )
                .json();
            }
        },
    };
    let mut result = checked_reaction_response(profile, report, rejection_diagnostics);
    let json = result.json();
    if json.len() > WASM_MAX_OUTPUT_BYTES {
        result.status = "typed_refusal";
        result.reason = Some("output_too_large");
        result.detail = Some("JSON output exceeds WASM limit".to_string());
        result.products.clear();
        result.product_atom_sources.clear();
        result.product_template_maps.clear();
        result.rejection_diagnostics.clear();
        result.json()
    } else {
        json
    }
}
