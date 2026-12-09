//! Reaction SVG with drawing options (agents, atom maps, highlights).

use super::parse_wasm_reaction;
use wasm_bindgen::prelude::*;

/// Options of [`depict_reaction_svg_with_options`] (JSON object; every key
/// optional, unknown keys refused).
#[derive(Default, serde::Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct ReactionSvgOptions {
    show_agents: Option<bool>,
    show_atom_maps: Option<bool>,
    highlight_by_reactant: Option<bool>,
    reactant_colors: Option<Vec<String>>,
    highlight_reaction_center: Option<bool>,
    reaction_center_color: Option<String>,
    align_products: Option<bool>,
    dark: Option<bool>,
    kekulize: Option<bool>,
    background: Option<String>,
}

/// The drawing options `json` asks for (empty text = defaults).
fn reaction_draw_options(json: &str) -> Result<chematic_depict::ReactionDrawOptions, String> {
    let o: ReactionSvgOptions = if json.trim().is_empty() {
        ReactionSvgOptions::default()
    } else {
        serde_json::from_str(json).map_err(|e| format!("invalid reaction SVG options: {e}"))?
    };
    let d = chematic_depict::ReactionDrawOptions::default();
    Ok(chematic_depict::ReactionDrawOptions {
        render: chematic_depict::RenderOptions {
            dark: o.dark.unwrap_or(false),
            kekulize: o.kekulize.unwrap_or(false),
            background: o.background.unwrap_or(d.render.background.clone()),
            ..chematic_depict::RenderOptions::default()
        },
        show_agents: o.show_agents.unwrap_or(d.show_agents),
        show_atom_maps: o.show_atom_maps.unwrap_or(d.show_atom_maps),
        highlight_by_reactant: o.highlight_by_reactant.unwrap_or(d.highlight_by_reactant),
        reactant_colors: o.reactant_colors.unwrap_or_default(),
        highlight_reaction_center: o
            .highlight_reaction_center
            .unwrap_or(d.highlight_reaction_center),
        reaction_center_color: o
            .reaction_center_color
            .unwrap_or(d.reaction_center_color.clone()),
        align_products: o.align_products.unwrap_or(d.align_products),
        ..d
    })
}

/// Reaction SVG with the shared reaction renderer (the one Python's
/// `reaction_svg` uses): agents above the arrow, products drawn in their
/// mapped reactant's orientation, and optional atom-map labels,
/// per-reactant colors and reaction-centre highlight.
///
/// `options_json` is a JSON object (or empty) with any of `showAgents`,
/// `showAtomMaps`, `highlightByReactant`, `reactantColors` (array of CSS
/// colors), `highlightReactionCenter`, `reactionCenterColor`,
/// `alignProducts`, `dark`, `kekulize`, `background`.
#[wasm_bindgen]
pub fn depict_reaction_svg_with_options(
    rxn_smiles: &str,
    options_json: &str,
) -> Result<String, JsValue> {
    reaction_svg_with_options(rxn_smiles, options_json).map_err(|e| JsValue::from_str(&e))
}

pub(crate) fn reaction_svg_with_options(
    rxn_smiles: &str,
    options_json: &str,
) -> Result<String, String> {
    let rxn = parse_wasm_reaction(rxn_smiles).map_err(|e| e.to_string())?;
    let options = reaction_draw_options(options_json)?;
    Ok(chematic_depict::depict_reaction_svg_with(
        &rxn,
        &options,
        &chematic_mol::stereo_depiction::depiction_with_stereo,
        &|m, l| {
            chematic_mol::stereo_depiction::with_stereo_depiction_on(m, l, |d, _| Some(d.clone()))
        },
    ))
}
