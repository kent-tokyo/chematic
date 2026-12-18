use elements_rs::{AtomicNumber, Electronegativity, ValenceElectrons};
use serde_json::json;

fn main() {
    let other = elements_rs::Element::periodic_table();
    let mendeleev = mendeleev::Element::list();
    assert_eq!((other.len(), mendeleev.len()), (118, 118));
    let mut rows = Vec::new();
    for z in 1u8..=118 {
        let c = chematic_elements::Element::from_atomic_number(z).unwrap();
        let m = mendeleev[usize::from(z - 1)];
        let e = other[usize::from(z - 1)];
        assert_eq!(m.atomic_number(), u32::from(z));
        assert_eq!(e.atomic_number(), z);
        assert_eq!(
            chematic_elements::group_style_valence_electrons(c),
            e.valence_electrons(),
            "group-style valence for atomic number {z}"
        );
        let p = chematic_elements::properties(c);
        rows.push(json!({
            "z": z,
            "symbol": [c.symbol(), m.symbol(), e.symbol()],
            "name": [p.name, m.name(), e.name()],
            "period": [Some(u32::from(chematic_elements::period(c))), Some(m.period())],
            "group": [chematic_elements::group(c).map(u32::from), m.group().map(|g| g.group_number())],
            "electronegativity": [p.electronegativity, e.pauling_electronegativity()],
            "electron_affinity_ev": [p.electron_affinity_ev, m.electron_affinity().map(|v| v.0)],
            "ionization_energy_ev": [p.ionization_energy_ev, m.ionization_energy().map(|v| v.0)],
            "melting_point_k": [p.melting_point_k, m.melting_point().map(|v| v.0)],
            "boiling_point_k": [p.boiling_point_k, m.boiling_point().map(|v| v.0)],
            "density_g_cm3": [p.density_g_cm3, m.density().map(|v| v.0)],
            "outer_shell_and_group_style_valence": [chematic_elements::outer_shell_electrons(c), e.valence_electrons()],
        }));
    }
    let versions = json!({"chematic_elements":"1.3.9 development commit f886fa73fa372e291bd595c8ca7c7fffda004807", "mendeleev":"0.8.4", "elements_rs":"0.2.9"});
    let order = json!({"symbol":"chematic,mendeleev,elements_rs", "name":"chematic,mendeleev,elements_rs", "electronegativity":"chematic,elements_rs", "other":"chematic,mendeleev except valence"});
    println!(
        "{{\n  \"schema_version\": 1,\n  \"versions\": {versions},\n  \"order\": {order},\n  \"rows\": ["
    );
    for (i, row) in rows.iter().enumerate() {
        println!("    {row}{}", if i + 1 == rows.len() { "" } else { "," });
    }
    println!("  ]\n}}");
}
