use std::collections::BTreeMap;

use chematic_core::Element;
use elements_rs::AtomicNumber;
use elements_rs::isotopes::{IsotopicComposition, MassNumber, RelativeAtomicMass};
use serde_json::{Value, json};

type Key = (u8, u16);

fn main() {
    let elements = elements_rs::Element::periodic_table();
    assert_eq!(elements.len(), 118);
    let mut competitor: BTreeMap<Key, (f64, Option<f64>)> = BTreeMap::new();
    for (index, element) in elements.iter().enumerate() {
        let z = u8::try_from(index + 1).unwrap();
        assert_eq!(element.atomic_number(), z);
        for isotope in element.isotopes() {
            let entry = (
                isotope.relative_atomic_mass(),
                isotope.isotopic_composition(),
            );
            assert!(entry.0.is_finite() && entry.0 > 0.0);
            assert!(
                entry
                    .1
                    .is_none_or(|x| x.is_finite() && (0.0..=1.0).contains(&x))
            );
            assert!(
                competitor
                    .insert((z, isotope.mass_number()), entry)
                    .is_none()
            );
        }
    }
    let mut mend: BTreeMap<Key, Option<f64>> = BTreeMap::new();
    for isotope in mendeleev::Isotope::iter() {
        let z = u8::try_from(isotope.element().atomic_number()).unwrap();
        let a = u16::try_from(isotope.mass_number()).unwrap();
        assert!(
            mend.insert((z, a), isotope.natural_abundance().map(|v| v.0 / 100.0))
                .is_none()
        );
    }
    let mut evaluated = BTreeMap::new();
    let mut rdkit = BTreeMap::new();
    for z in 1..=118 {
        let element = Element::from_atomic_number(z).unwrap();
        for mass in chematic_nuclear_data::evaluated_masses(element) {
            assert!(evaluated.insert((z, mass.mass_number), mass).is_none());
        }
        let abundances = chematic_core::atomic_weight::natural_isotope_abundances(element);
        for a in 1..=400 {
            if let Some(mass) = chematic_core::atomic_weight::isotope_mass(element, a) {
                let fraction = abundances
                    .iter()
                    .find(|(mass_number, _)| *mass_number == a)
                    .map(|(_, fraction)| *fraction);
                assert!(rdkit.insert((z, a), (mass, fraction)).is_none());
            }
        }
    }
    let mut keys: Vec<Key> = evaluated
        .keys()
        .chain(competitor.keys())
        .chain(mend.keys())
        .chain(rdkit.keys())
        .copied()
        .collect();
    keys.sort_unstable();
    keys.dedup();
    let rows: Vec<Value> = keys
        .into_iter()
        .map(|(z, a)| {
            let element = Element::from_atomic_number(z).unwrap();
            let c = evaluated.get(&(z, a));
            let e = competitor.get(&(z, a));
            let m = mend.get(&(z, a));
            let r = rdkit.get(&(z, a));
            json!({
                "z": z, "symbol": element.symbol(), "mass_number": a,
                "chematic_nubase": c.map(|v| json!({"mass_u": v.atomic_mass_u(),
                    "uncertainty_u": v.uncertainty_u(), "mass_estimated": v.mass_estimated})),
                "chematic_rdkit": r.map(|v| json!({"mass_u": v.0, "abundance_fraction": v.1})),
                "elements_rs": e.map(|v| json!({"mass_u": v.0, "abundance_fraction": v.1})),
                "mendeleev": m.map(|v| json!({"abundance_fraction": v})),
            })
        })
        .collect();
    let result = json!({"schema_version": 1, "versions": {"chematic_nuclear_data": "1.3.9 development",
        "mendeleev": "0.8.4", "elements_rs": "0.2.9"}, "counts": {
        "chematic_nubase": evaluated.len(), "elements_rs": competitor.len(), "mendeleev": mend.len(),
            "chematic_rdkit": rdkit.len(),
        "union": rows.len()}, "rows": rows});
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
}
