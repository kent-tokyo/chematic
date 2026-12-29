//! Checked and strict SMIRKS application.

use super::*;

/// Apply a SMIRKS while preserving every terminal outcome and typed reason.
///
/// ``rdkit_compat=True`` follows RDKit 2026.03.6 reaction semantics: reactant
/// ``@``/``@@`` do not restrict matching, and product tetrahedral tags follow
/// RDKit's inversion flags and bond orders (retain, invert, create, destroy,
/// and RDKit's raw tag copy when the neighbours cannot be traced). It returns
/// ``typed_unsupported`` when a product's stereo depends on a reactant bond
/// order the molecule does not record (``ambiguous_stereo_bond_order``) or
/// the native E/Z check rejected a match RDKit would accept
/// (``ez_reactant_template_semantics``).
/// ``product_atom_sources[set][product][atom]`` is ``(reactant_index,
/// reactant_atom_index)`` or ``None`` for a newly created product atom.
/// ``product_template_maps`` has the same nesting and contains each output
/// atom's template map label or ``None``. These align with the returned
/// product molecules' atom indices. With ``rdkit_compat=True``,
/// ``rejected_products`` lists the valence-rejected product sets as RDKit's
/// ``RunReactants`` returns them, each product paired with whether RDKit's
/// sanitization would accept it, and atoms carried over from a reactant
/// keep its atom map numbers (as RDKit copies them). This option does not
/// change :func:`run_smirks` semantics. ``rejection_diagnostics`` is aligned
/// with those sets and reports a stable ``valence``, ``aromaticity``,
/// ``kekulization`` or ``unknown`` reason plus bounded atom-level context.
struct CheckedReactionRefusal {
    status: &'static str,
    reason: &'static str,
    detail: String,
}

type CheckedReactionRun = (
    chematic_rxn::TracedReactionTransformReport,
    Vec<Vec<(chematic_rxn::TracedProduct, bool)>>,
    Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
);

fn transform_error_refusal(error: chematic_rxn::TransformError) -> CheckedReactionRefusal {
    let reason = match &error {
        chematic_rxn::TransformError::ResourceLimit { .. } => "resource_limit",
        chematic_rxn::TransformError::ReactantCountMismatch { .. } => "reactant_count_mismatch",
        chematic_rxn::TransformError::SmirksParse(_) => "smirks_parse",
        _ => "transform_error",
    };
    CheckedReactionRefusal {
        status: "typed_refusal",
        reason,
        detail: error.to_string(),
    }
}

fn execute_checked_reaction(
    smirks: &str,
    reactants: &[&chematic_core::Molecule],
    rdkit_compat: bool,
) -> Result<CheckedReactionRun, CheckedReactionRefusal> {
    let limits = chematic_rxn::ReactionTransformLimits::default();
    if rdkit_compat {
        return match chematic_rxn::run_reactants_traced_rdkit_2026_03_6_detailed(
            smirks, reactants, &limits,
        ) {
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Report(report)) => Ok((
                report.report,
                report.rejected_products,
                report.rejection_diagnostics,
            )),
            Ok(chematic_rxn::RdkitDetailedProfileOutcome::Unsupported(unsupported)) => {
                Err(CheckedReactionRefusal {
                    status: "typed_unsupported",
                    reason: unsupported.reason_code(),
                    detail:
                        "RDKit 2026.03.6 reaction semantics cannot be reproduced for this input"
                            .to_string(),
                })
            }
            Err(error) => Err(transform_error_refusal(error)),
        };
    }
    chematic_rxn::PreparedReaction::shared(smirks)
        .and_then(|prepared| {
            prepared.run_reactants_traced_with_rejection_diagnostics(reactants, &limits)
        })
        .map(|detailed| (detailed.report, Vec::new(), detailed.rejection_diagnostics))
        .map_err(transform_error_refusal)
}

fn set_checked_refusal(
    result: &Bound<'_, PyDict>,
    refusal: CheckedReactionRefusal,
) -> PyResult<()> {
    result.set_item("status", refusal.status)?;
    result.set_item("reason", refusal.reason)?;
    result.set_item("detail", refusal.detail)?;
    result.set_item("products", Vec::<Vec<Mol>>::new())?;
    result.set_item(
        "product_atom_sources",
        Vec::<Vec<Vec<Option<(usize, u32)>>>>::new(),
    )?;
    result.set_item("product_template_maps", Vec::<Vec<Vec<Option<u16>>>>::new())?;
    result.set_item("rejected_products", Vec::<Vec<(Mol, bool)>>::new())?;
    result.set_item(
        "rejection_diagnostics",
        Vec::<Vec<Bound<'_, PyDict>>>::new(),
    )?;
    result.set_item("accepted_matches", 0)?;
    result.set_item("applied_products", 0)?;
    result.set_item("valence_rejected_matches", 0)?;
    result.set_item("truncated_matches", false)?;
    Ok(())
}

#[pyfunction(signature = (smirks, reactants, rdkit_compat = false))]
pub(super) fn run_smirks_checked<'py>(
    smirks: &str,
    reactants: Vec<Mol>,
    rdkit_compat: bool,
    py: Python<'py>,
) -> PyResult<Bound<'py, PyDict>> {
    let result = PyDict::new(py);
    if reactants
        .iter()
        .any(|mol| mol.inner.atom_count() > MAX_REACTANT_ATOMS)
    {
        set_checked_refusal(
            &result,
            CheckedReactionRefusal {
                status: "typed_refusal",
                reason: "reactant_too_large",
                detail: "max 1000 atoms per reactant, explicit H atoms included".to_string(),
            },
        )?;
        return Ok(result);
    }
    let refs: Vec<&chematic_core::Molecule> = reactants.iter().map(|m| m.inner.as_ref()).collect();
    let (report, rejected_products, rejection_diagnostics) =
        match execute_checked_reaction(smirks, &refs, rdkit_compat) {
            Ok(report) => report,
            Err(refusal) => {
                set_checked_refusal(&result, refusal)?;
                return Ok(result);
            }
        };
    set_checked_report_fields(
        py,
        &result,
        &report,
        rejected_products,
        rejection_diagnostics,
    )?;
    let (products, sources, maps) = traced_products_to_python(report.products);
    result.set_item("products", products)?;
    result.set_item("product_atom_sources", sources)?;
    result.set_item("product_template_maps", maps)?;
    Ok(result)
}

fn set_checked_report_fields(
    py: Python<'_>,
    result: &Bound<'_, PyDict>,
    report: &chematic_rxn::TracedReactionTransformReport,
    rejected_products: Vec<Vec<(chematic_rxn::TracedProduct, bool)>>,
    rejection_diagnostics: Vec<Vec<chematic_rxn::ProductSanitizationDiagnostic>>,
) -> PyResult<()> {
    let diagnostics = report.diagnostics;
    let rejected = rejected_products
        .into_iter()
        .map(|set| {
            set.into_iter()
                .map(|(product, accepted)| (Mol::bare(product.molecule), accepted))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    result.set_item("rejected_products", rejected)?;
    result.set_item(
        "rejection_diagnostics",
        rejection_diagnostics_to_python(py, rejection_diagnostics)?,
    )?;
    let status = if diagnostics.valence_rejected_matches > 0 || diagnostics.truncated_matches {
        if report.products.is_empty() {
            "typed_refusal"
        } else {
            "partial_products"
        }
    } else if report.products.is_empty() {
        "no_match"
    } else {
        "products"
    };
    result.set_item("status", status)?;
    result.set_item(
        "reason",
        if diagnostics.truncated_matches {
            Some("truncated_matches")
        } else if diagnostics.valence_rejected_matches > 0 {
            Some("product_valence")
        } else {
            None
        },
    )?;
    result.set_item("detail", Option::<String>::None)?;
    result.set_item("accepted_matches", diagnostics.accepted_matches)?;
    result.set_item("applied_products", diagnostics.applied_products)?;
    result.set_item(
        "valence_rejected_matches",
        diagnostics.valence_rejected_matches,
    )?;
    result.set_item("truncated_matches", diagnostics.truncated_matches)?;
    Ok(())
}

type PythonTracedProducts = (
    Vec<Vec<Mol>>,
    Vec<Vec<Vec<Option<(usize, u32)>>>>,
    Vec<Vec<Vec<Option<u16>>>>,
);

fn traced_products_to_python(
    report_products: Vec<Vec<chematic_rxn::TracedProduct>>,
) -> PythonTracedProducts {
    let mut products = Vec::with_capacity(report_products.len());
    let mut product_atom_sources = Vec::with_capacity(report_products.len());
    let mut product_template_maps = Vec::with_capacity(report_products.len());
    for set in report_products {
        let mut product_set = Vec::with_capacity(set.len());
        let mut source_set = Vec::with_capacity(set.len());
        let mut map_set = Vec::with_capacity(set.len());
        for traced in set {
            let sources = traced
                .atom_sources
                .into_iter()
                .map(|source| source.map(|s| (s.reactant, s.atom.0)))
                .collect::<Vec<_>>();
            map_set.push(traced.template_maps);
            source_set.push(sources);
            product_set.push(Mol::bare(traced.molecule));
        }
        products.push(product_set);
        product_atom_sources.push(source_set);
        product_template_maps.push(map_set);
    }
    (products, product_atom_sources, product_template_maps)
}

/// Apply a SMIRKS reaction template to a list of reactant molecules (strict mode).
///
/// Like :func:`run_smirks` but **does not carry substituents** into products.
/// Only atoms explicitly mapped in the product template are included.
/// Stereo filtering behaviour is identical to :func:`run_smirks`.
///
///     products = chematic.run_smirks_strict("[N:1][C:2]>>[N:1].[C:2]", [mol])
///     # → only the mapped N and C atoms; no R-groups attached
#[pyfunction]
pub(super) fn run_smirks_strict(smirks: &str, reactants: Vec<Mol>) -> PyResult<Vec<Vec<Mol>>> {
    for mol in &reactants {
        if mol.inner.atom_count() > MAX_REACTANT_ATOMS {
            return Err(PyValueError::new_err(
                "reactant too large for run_smirks_strict (max 1000 atoms, explicit H atoms included)",
            ));
        }
    }
    let refs: Vec<&chematic_core::Molecule> = reactants.iter().map(|m| m.inner.as_ref()).collect();
    chematic_rxn::run_reactants_strict(smirks, &refs)
        .map(|sets| {
            sets.into_iter()
                .map(|set| set.into_iter().map(Mol::bare).collect())
                .collect()
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
}
