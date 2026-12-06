use super::*;

/// Write coordinates, waves and directed wedge metadata in emitted graph order.
pub fn write_cxsmiles_with_geometry(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
    coordinates: Option<&[Point3]>,
    wedges: &[CxWedge],
) -> Result<String, &'static str> {
    write_cxsmiles_with_atom_values(cx, origins, coordinates, wedges, None)
}

/// Write geometry and optional decoded atom values in emitted atom order.
/// Conflicting molFileValue atom properties are rejected.
pub fn write_cxsmiles_with_atom_values(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
    coordinates: Option<&[Point3]>,
    wedges: &[CxWedge],
    values: Option<&[Option<String>]>,
) -> Result<String, &'static str> {
    if let Some(values) = values {
        if values.len() != cx.mol.atom_count() {
            return Err("CX atom value count differs from atom count");
        }
        if cx.atom_props.iter().any(|p| p.key == "molFileValue") {
            return Err("conflicting CX atom value and molFileValue property");
        }
    }
    validate_cx_geometry(cx, origins, coordinates, wedges)?;
    let (mut base, order) = write_with_atom_order(&cx.mol);
    let mut inverse = vec![0usize; order.len()];
    for (i, atom) in order.iter().enumerate() {
        inverse[atom.0 as usize] = i;
    }
    let mapped = cx_geometry_bond_map(cx, &base, &order)?;
    let mut fields = cx_geometry_atom_fields(cx, &order, &inverse, coordinates)?;
    if let Some(values) = values {
        let encoded = order
            .iter()
            .map(|a| {
                values[a.0 as usize]
                    .as_deref()
                    .map(atom_values::encode_cx_atom_value)
                    .unwrap_or_default()
            })
            .collect::<Vec<_>>()
            .join(";");
        fields.push(format!("$_AV:{encoded}$"));
    }
    cx_geometry_stereo_fields(cx, origins, wedges, &inverse, &mapped, &mut fields)?;
    if !fields.is_empty() {
        base.push_str(" |");
        base.push_str(&fields.join(","));
        base.push('|');
    }
    Ok(base)
}

fn validate_cx_geometry(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
    coordinates: Option<&[Point3]>,
    wedges: &[CxWedge],
) -> Result<(), &'static str> {
    if let Some(points) = coordinates
        && (points.len() != cx.mol.atom_count()
            || points
                .iter()
                .any(|p| !p.x.is_finite() || !p.y.is_finite() || !p.z.is_finite()))
    {
        return Err("invalid CX coordinates");
    }
    if origins.len() != cx.wavy_bonds.len() {
        return Err("wavy origins do not match bonds");
    }
    if cx.mol.has_atropisomers() {
        return Err("unsupported axis");
    }
    if cx.mol.stereo_groups().iter().enumerate().any(|(i, group)| {
        group.atom_indices.is_empty()
            || group.atom_indices.iter().any(|a| {
                a.0 as usize >= cx.mol.atom_count()
                    || cx.mol.atom(*a).chirality == chematic_core::Chirality::None
            })
            || cx
                .mol
                .stereo_group_bond_indices(i)
                .is_some_and(|b| !b.is_empty())
    }) {
        return Err("unsupported empty, unconfigured or bond-member stereo group");
    }
    let mut seen = HashSet::new();
    for (&bond, &origin) in cx.wavy_bonds.iter().zip(origins) {
        if !seen.insert(bond) || bond.0 as usize >= cx.mol.bond_count() {
            return Err("duplicate or invalid wavy bond");
        }
        let origin = origin.ok_or("wavy start atom is missing")?;
        let entry = cx.mol.bond(bond);
        if entry.atom1 != origin && entry.atom2 != origin {
            return Err("wavy start atom is not a bond endpoint");
        }
        if matches!(
            entry.order,
            BondOrder::Double | BondOrder::Zero | BondOrder::Dative
        ) {
            return Err("wavy double, zero or dative bond cannot be preserved losslessly");
        }
    }
    for wedge in wedges {
        if wedge.bond.0 as usize >= cx.mol.bond_count() || !seen.insert(wedge.bond) {
            return Err("duplicate or invalid CX wedge bond");
        }
        let bond = cx.mol.bond(wedge.bond);
        if bond.atom1 != wedge.atom && bond.atom2 != wedge.atom {
            return Err("CX wedge atom is not a bond endpoint");
        }
        if !matches!(
            bond.order,
            BondOrder::Single | BondOrder::Up | BondOrder::Down
        ) {
            return Err("unsupported CX wedge bond order");
        }
    }
    Ok(())
}

fn cx_geometry_bond_key(a: AtomIdx, b: AtomIdx) -> (u32, u32) {
    (a.0.min(b.0), a.0.max(b.0))
}

fn cx_geometry_bond_map(
    cx: &CxSmiles,
    base: &str,
    order: &[AtomIdx],
) -> Result<HashMap<(u32, u32), u32>, &'static str> {
    let parsed = parse(base).map_err(|_| "cannot reparse emitted SMILES")?;
    if parsed.atom_count() != cx.mol.atom_count() || parsed.bond_count() != cx.mol.bond_count() {
        return Err("emitted graph differs from input");
    }
    let mut mapped = HashMap::new();
    for (index, bond) in parsed.bonds() {
        let (Some(&a), Some(&b)) = (
            order.get(bond.atom1.0 as usize),
            order.get(bond.atom2.0 as usize),
        ) else {
            return Err("cannot map emitted atom");
        };
        if mapped.insert(cx_geometry_bond_key(a, b), index.0).is_some() {
            return Err("ambiguous emitted bonds");
        }
    }
    Ok(mapped)
}

fn cx_geometry_atom_fields(
    cx: &CxSmiles,
    order: &[AtomIdx],
    inverse: &[usize],
    coordinates: Option<&[Point3]>,
) -> Result<Vec<String>, &'static str> {
    let mut fields = Vec::new();
    if let Some(points) = coordinates {
        let positions = order
            .iter()
            .map(|a| {
                let p = &points[a.0 as usize];
                format!("{},{},{}", p.x, p.y, p.z)
            })
            .collect::<Vec<_>>()
            .join(";");
        fields.push(format!("({positions})"));
    }
    if cx.atom_labels.iter().any(Option::is_some) {
        let labels = order
            .iter()
            .map(|a| {
                cx.atom_labels
                    .get(a.0 as usize)
                    .and_then(|x| x.as_deref())
                    .unwrap_or("")
            })
            .map(escape_cx_value)
            .collect::<Vec<_>>()
            .join(";");
        fields.push(format!("${labels}$"));
    }
    if !cx.atom_props.is_empty() {
        let props = cx
            .atom_props
            .iter()
            .map(|p| {
                let index = inverse
                    .get(p.atom.0 as usize)
                    .ok_or("invalid property atom")?;
                Ok(format!(
                    "{}.{}.{}",
                    index,
                    escape_cx_value(&p.key),
                    escape_cx_value(&p.value)
                ))
            })
            .collect::<Result<Vec<_>, &'static str>>()?;
        fields.push(format!("atomProp:{}", props.join(":")));
    }
    for class in 1..=7u8 {
        let atoms = order
            .iter()
            .enumerate()
            .filter_map(|(i, a)| {
                (cx.atom_radicals.get(a.0 as usize) == Some(&Some(class))).then_some(i.to_string())
            })
            .collect::<Vec<_>>();
        if !atoms.is_empty() {
            fields.push(format!("^{class}:{}", atoms.join(",")));
        }
    }
    Ok(fields)
}

fn cx_geometry_stereo_fields(
    cx: &CxSmiles,
    origins: &[Option<AtomIdx>],
    wedges: &[CxWedge],
    inverse: &[usize],
    mapped: &HashMap<(u32, u32), u32>,
    fields: &mut Vec<String>,
) -> Result<(), &'static str> {
    let zero_bonds = cx
        .mol
        .bonds()
        .filter_map(|(_, bond)| (bond.order == BondOrder::Zero).then_some(bond))
        .map(|bond| {
            mapped
                .get(&cx_geometry_bond_key(bond.atom1, bond.atom2))
                .copied()
                .ok_or("cannot map CX zero bond")
        })
        .collect::<Result<Vec<_>, _>>()?;
    if !zero_bonds.is_empty() {
        fields.push(format!(
            "Z:{}",
            zero_bonds
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(",")
        ));
    }
    if !cx.wavy_bonds.is_empty() {
        let mut waves = Vec::new();
        for (&bond, &origin) in cx.wavy_bonds.iter().zip(origins) {
            let entry = cx.mol.bond(bond);
            let index = mapped
                .get(&cx_geometry_bond_key(entry.atom1, entry.atom2))
                .ok_or("cannot map wavy bond")?;
            let atom = origin.ok_or("wavy start atom is missing")?;
            waves.push(format!("{}.{index}", inverse[atom.0 as usize]));
        }
        fields.push(format!("w:{}", waves.join(",")));
    }
    for group in cx.mol.stereo_groups() {
        let prefix = match group.kind {
            StereoGroupKind::Absolute => "a".to_owned(),
            StereoGroupKind::Or(n) => format!("o{n}"),
            StereoGroupKind::And(n) => format!("&{n}"),
        };
        let atoms = group
            .atom_indices
            .iter()
            .map(|a| {
                inverse
                    .get(a.0 as usize)
                    .map(usize::to_string)
                    .ok_or("invalid stereo group atom")
            })
            .collect::<Result<Vec<_>, _>>()?;
        fields.push(format!("{prefix}:{}", atoms.join(",")));
    }
    for wedge in wedges {
        let bond = cx.mol.bond(wedge.bond);
        let index = mapped
            .get(&cx_geometry_bond_key(bond.atom1, bond.atom2))
            .ok_or("cannot map CX wedge bond")?;
        let atom = inverse
            .get(wedge.atom.0 as usize)
            .ok_or("cannot map CX wedge atom")?;
        fields.push(format!(
            "{}:{}.{}",
            if wedge.up { "wU" } else { "wD" },
            atom,
            index
        ));
    }
    Ok(())
}
