use chematic_elements::{Element, properties};
use clap::Args;

/// Look up PubChem element properties. Numeric missing values are JSON null.
#[derive(Args, Debug)]
pub(crate) struct Options {
    /// English name, symbol, or atomic number.
    query: String,
}

pub(crate) fn run(options: Options) -> Result<(), String> {
    let element = options
        .query
        .parse::<u8>()
        .ok()
        .and_then(Element::from_atomic_number)
        .or_else(|| chematic_elements::find(&options.query))
        .ok_or_else(|| format!("unknown element: {}", options.query))?;
    let p = properties(element);
    let value = serde_json::json!({
        "atomic_number": element.atomic_number(), "symbol": element.symbol(), "name": p.name,
        "period": chematic_elements::period(element), "group": chematic_elements::group(element),
        "electron_configuration": p.electron_configuration, "oxidation_states": p.oxidation_states,
        "standard_state": p.standard_state, "category": p.category,
        "electronegativity_pauling": p.electronegativity, "atomic_radius_vdw_pm": p.atomic_radius_pm,
        "ionization_energy_ev": p.ionization_energy_ev, "electron_affinity_ev": p.electron_affinity_ev,
        "melting_point_k": p.melting_point_k, "boiling_point_k": p.boiling_point_k,
        "density_g_cm3_stp": p.density_g_cm3,
        "source": "PubChem periodic table, snapshot 2026-12-18"
    });
    println!("{value}");
    Ok(())
}
