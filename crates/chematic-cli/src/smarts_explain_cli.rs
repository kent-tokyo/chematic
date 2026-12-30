//! `chematic substructure --explain`: why a SMARTS query does or does not match.

/// The `substructure` JSON with an `explanation` object added (the
/// `chematic_smarts::SubstructureExplanation` JSON shared with the Python and
/// WASM bindings). The explanation models the native matcher; with
/// `--rdkit-parity` it is reported as `unsupported`.
pub(crate) fn substructure_explain_json(
    smiles: &str,
    smarts: &str,
    use_chirality: bool,
    rdkit_parity: bool,
    max_relaxed_conditions: usize,
) -> Result<String, String> {
    let base = crate::substructure_json(smiles, smarts, use_chirality, rdkit_parity)?;
    let mut value: serde_json::Value = serde_json::from_str(&base).map_err(|e| e.to_string())?;
    let query = chematic_smarts::parse_smarts(smarts).map_err(|e| e.to_string())?;
    let (mol, _) = substructure_target(smiles, use_chirality && query.has_stereo(), rdkit_parity)?;
    let report = if rdkit_parity {
        chematic_smarts::SubstructureExplanation::unsupported(
            "--explain models the native matcher, not --rdkit-parity",
            query.atoms.len(),
            mol.atom_count(),
        )
    } else {
        let config = chematic_smarts::ExplainConfig {
            match_config: chematic_smarts::MatchConfig {
                use_chirality,
                ..Default::default()
            },
            max_relaxed_conditions,
            ..Default::default()
        };
        let mut report = chematic_smarts::explain_substructure(&query, &mol, &config);
        report.query_smarts = Some(smarts.to_string());
        report
    };
    let explanation: serde_json::Value =
        serde_json::from_str(&report.to_json()).map_err(|e| e.to_string())?;
    value["explanation"] = explanation;
    Ok(value.to_string())
}

/// Target molecule for `substructure`: RDKit-style H suppression in parity
/// mode, and with `use_chirality` only stereogenic `@`/`@@` tags kept.
pub(crate) fn substructure_target(
    smiles: &str,
    use_chirality: bool,
    rdkit_parity: bool,
) -> Result<
    (
        chematic_core::Molecule,
        Option<chematic_smiles::RdkitLegacyStereo>,
    ),
    String,
> {
    let parsed = crate::parse_cli_smiles(smiles)?;
    // MolFromSmiles removes ordinary explicit H graph atoms before matching.
    // The parity matcher must see that same target graph: keeping the H atoms
    // changes degree queries and the indices in returned mappings.
    let mut mol = if rdkit_parity {
        chematic_smiles::rdkit_hydrogen_suppressed(&parsed).unwrap_or(parsed)
    } else {
        parsed
    };
    let has_stereo_markers = mol
        .atoms()
        .any(|(_, atom)| atom.chirality != chematic_core::Chirality::None)
        || mol.bonds().any(|(_, bond)| {
            matches!(
                bond.order,
                chematic_core::BondOrder::Up | chematic_core::BondOrder::Down
            )
        })
        || mol.has_bond_directions();
    let stereo = if use_chirality && has_stereo_markers {
        // MolFromSmiles discards a written @/@@ tag on a non-stereogenic atom.
        // Applying the same target-side perception avoids treating a symmetric
        // ring carbon as a chiral hit merely because its SMILES contained @.
        let stereo = chematic_smiles::rdkit_legacy_stereo(&mol).map_err(|e| e.to_string())?;
        for (index, tagged) in stereo.atom_tagged.iter().enumerate() {
            if !tagged {
                mol.set_chirality(
                    chematic_core::AtomIdx(index as u32),
                    chematic_core::Chirality::None,
                );
            }
        }
        Some(stereo)
    } else {
        None
    };
    Ok((mol, stereo))
}
