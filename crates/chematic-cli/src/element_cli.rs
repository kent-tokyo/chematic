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

/// Filter elements. Multiple conditions must all match.
#[derive(Args, Debug)]
pub(crate) struct SearchOptions {
    #[arg(long)]
    period: Option<u8>,
    #[arg(long)]
    group: Option<u8>,
    /// Periodic-table block: s, p, d or f.
    #[arg(long)]
    block: Option<String>,
    /// PubChem category, compared without ASCII case.
    #[arg(long)]
    category: Option<String>,
    /// Minimum Pauling electronegativity.
    #[arg(long)]
    min_electronegativity: Option<f64>,
    /// Inclusive range FIELD:MIN:MAX; omit a bound to leave it open. Repeatable.
    #[arg(long = "range", value_name = "FIELD:MIN:MAX")]
    ranges: Vec<String>,
}

pub(crate) fn search(options: SearchOptions) -> Result<(), String> {
    use chematic_elements::search::{
        Block, ElementFilter, NumericProperty, PropertyRange, search_with_ranges,
    };
    let block = options
        .block
        .as_deref()
        .map(|s| match s.to_ascii_lowercase().as_str() {
            "s" => Ok(Block::S),
            "p" => Ok(Block::P),
            "d" => Ok(Block::D),
            "f" => Ok(Block::F),
            _ => Err("block must be s, p, d or f".to_owned()),
        })
        .transpose()?;
    let mut ranges = Vec::new();
    for range in &options.ranges {
        let parts: Vec<_> = range.split(':').collect();
        if parts.len() != 3 {
            return Err("range must be FIELD:MIN:MAX".into());
        }
        let property = NumericProperty::parse(parts[0])
            .ok_or_else(|| format!("unknown numeric property: {}", parts[0]))?;
        let bound = |value: &str| -> Result<Option<f64>, String> {
            if value.is_empty() {
                Ok(None)
            } else {
                value
                    .parse()
                    .map(Some)
                    .map_err(|_| format!("invalid range bound: {value}"))
            }
        };
        ranges.push(PropertyRange {
            property,
            min: bound(parts[1])?,
            max: bound(parts[2])?,
        });
    }
    let filter = ElementFilter {
        period: options.period,
        group: options.group,
        block,
        category: options.category.as_deref(),
        min_electronegativity: options.min_electronegativity,
    };
    let results: Vec<_> = search_with_ranges(&filter, &ranges)
        .into_iter()
        .map(|e| serde_json::json!({"atomic_number":e.atomic_number(), "symbol":e.symbol()}))
        .collect();
    println!("{}", serde_json::json!({"results":results}));
    Ok(())
}
