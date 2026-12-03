//! Hub writers for the remaining chematic format modules.

use chematic_core::{BondOrder, Molecule};

use super::graph::{elements, graph, positions, positions_or_layout, tuples3};
use super::read_more::cell_parameters;
use super::{HubOptions, HubStructure};

type Writer = fn(&HubStructure, &HubOptions) -> Result<String, String>;

/// `None` when `id` is not one of these formats.
pub(super) fn writer(id: &str) -> Option<Writer> {
    Some(match id {
        "feat" => feat,
        "caccrt" => cacao,
        "bs" => ball_stick,
        "crk2d" => crk2d,
        "crk3d" => crk3d,
        "unixyz" => unixyz,
        "vmol" => viewmol,
        "qcin" => qcin,
        "jin" => jin,
        "pqs" => pqs,
        "nw" => nwchem,
        "ket" => ket,
        "mrv" => mrv,
        "cif" => cif,
        "cssr" => cssr,
        "alc" => alchemy,
        "gpr" => gpr,
        _ => return None,
    })
}

fn err(e: impl ToString) -> String {
    e.to_string()
}

fn z(s: &HubStructure) -> Result<Vec<u8>, String> {
    Ok(elements(s)?.iter().map(|e| e.atomic_number()).collect())
}

fn first_line(t: &str) -> String {
    t.lines().next().unwrap_or("").trim().to_string()
}

fn bond_list(m: &Molecule) -> Vec<(usize, usize, BondOrder)> {
    m.bonds()
        .map(|(_, b)| (b.atom1.0 as usize, b.atom2.0 as usize, b.order))
        .collect()
}

fn order_number(o: BondOrder) -> f64 {
    match o {
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
        BondOrder::Quadruple => 4.0,
        BondOrder::Aromatic => 1.5,
        _ => 1.0,
    }
}

fn feat(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let atoms = z(s)?
        .into_iter()
        .zip(p)
        .map(|(atomic_number, &position)| crate::FeatAtom {
            atomic_number,
            position,
        })
        .collect();
    crate::write_feat(&crate::FeatRecord {
        title: first_line(&s.title),
        atoms,
    })
}

fn cacao(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let cell = match &s.cell {
        Some(v) => {
            let (l, a) = cell_parameters(v);
            [l[0], l[1], l[2], a[0], a[1], a[2]]
        }
        None => [1.0, 1.0, 1.0, 90.0, 90.0, 90.0],
    };
    let atoms = z(s)?
        .into_iter()
        .zip(p)
        .map(|(atomic_number, &position)| crate::CacaoAtom {
            atomic_number,
            position,
        })
        .collect();
    crate::write_cacao(&crate::CacaoRecord {
        title: first_line(&s.title),
        cell,
        atoms,
    })
}

fn ball_stick(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let mut neighbors = vec![Vec::new(); s.atom_count()];
    for (a, b, _) in bond_list(&m) {
        neighbors[a].push(b + 1);
        neighbors[b].push(a + 1);
    }
    let atoms = z(s)?
        .into_iter()
        .zip(p)
        .zip(neighbors)
        .map(
            |((atomic_number, &position), neighbors)| crate::BallStickAtom {
                atomic_number,
                position,
                neighbors,
            },
        )
        .collect();
    crate::write_ball_stick(&crate::BallStickRecord {
        title: first_line(&s.title),
        atoms,
    })
}

fn crk(s: &HubStructure, o: &HubOptions, is_3d: bool) -> Result<String, String> {
    let m = graph(s, o)?;
    let (p, _) = positions_or_layout(s, &m)?;
    let atoms = z(s)?
        .into_iter()
        .zip(p)
        .enumerate()
        .map(|(i, (atomic_number, position))| crate::CrkAtom {
            id: i as u32 + 1,
            atomic_number,
            position,
        })
        .collect();
    let bonds = bond_list(&m)
        .into_iter()
        .map(|(a, b, order)| crate::CrkBond {
            from: a as u32 + 1,
            to: b as u32 + 1,
            order: order_number(order),
            style: 0,
        })
        .collect();
    crate::write_crk(&crate::CrkRecord {
        is_3d,
        charge: s.charge.unwrap_or(0),
        spin: s.multiplicity.map_or(0, |m| m as i32 - 1),
        atoms,
        bonds,
    })
}

fn crk2d(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    crk(s, o, false)
}

fn crk3d(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    crk(s, o, true)
}

fn decimals(q: &[f64; 3]) -> [String; 3] {
    q.map(|x| format!("{x:.6}"))
}

fn unixyz(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let atoms = z(s)?
        .into_iter()
        .zip(p)
        .map(|(atomic_number, q)| crate::UnixyzAtom {
            atomic_number,
            position_angstrom: decimals(q),
        })
        .collect();
    crate::write_unixyz(&crate::UnixyzRecord {
        title: first_line(&s.title),
        atoms,
    })
    .map_err(err)
}

fn viewmol(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .map(|(e, q)| crate::ViewmolAtom {
            element: e.symbol().to_string(),
            position: decimals(q),
            fixed_axes: None,
        })
        .collect();
    let title = first_line(&s.title);
    crate::write_viewmol(&crate::ViewmolRecord {
        title: (!title.is_empty()).then_some(title),
        factor_to_angstrom: "1.0".into(),
        atoms,
    })
    .map_err(err)
}

fn charge_multiplicity(s: &HubStructure) -> (i32, u32) {
    let charge = s.charge.unwrap_or(0);
    let multiplicity = s.multiplicity.unwrap_or_else(|| {
        let electrons: i32 = s.atomic_numbers.iter().map(|&z| z as i32).sum::<i32>() - charge;
        if electrons % 2 == 0 { 1 } else { 2 }
    });
    (charge, multiplicity)
}

fn qcin(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let (charge, multiplicity) = charge_multiplicity(s);
    let title = first_line(&s.title);
    crate::write_qchem_input(&crate::QchemInput {
        charge,
        multiplicity,
        atoms: z(s)?
            .into_iter()
            .zip(p)
            .map(|(atomic_number, &position)| crate::QchemAtom {
                atomic_number,
                position,
            })
            .collect(),
        comment: (!title.is_empty()).then(|| vec![title]),
        rem: Vec::new(),
    })
}

fn jin(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let (charge, multiplicity) = charge_multiplicity(s);
    let title = first_line(&s.title);
    crate::write_jaguar_input(&crate::JaguarInput {
        title: (!title.is_empty()).then_some(title),
        charge,
        multiplicity,
        atoms: z(s)?
            .into_iter()
            .zip(p)
            .map(|(atomic_number, &position)| crate::JaguarAtom {
                atomic_number,
                position,
            })
            .collect(),
        atom_labels: None,
    })
}

fn pqs(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    crate::write_pqs(&crate::PqsInput {
        title: first_line(&s.title),
        atoms: z(s)?
            .into_iter()
            .zip(p)
            .map(|(atomic_number, &position)| crate::PqsAtom {
                atomic_number,
                position,
            })
            .collect(),
    })
}

fn nwchem(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let centers = elements(s)?
        .into_iter()
        .zip(p)
        .map(|(e, &position)| crate::NwchemCenter {
            tag: e.symbol().to_string(),
            position,
            velocity_au: None,
            nuclear_charge: None,
            mass_amu: None,
            nucleus: None,
        })
        .collect();
    crate::write_nwchem_geometry(&crate::NwchemGeometry {
        name: None,
        units: Some("angstroms".into()),
        angstrom_to_au: None,
        center: None,
        autosym: None,
        symmetry_tolerance: None,
        autoz: None,
        print: None,
        bqbq: false,
        nucleus: None,
        centers,
        comments: Vec::new(),
    })
    .map_err(err)
}

fn ket(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let (p, _) = positions_or_layout(s, &m)?;
    Ok(crate::write_ket_3d(&m, &tuples3(&p)))
}

fn mrv(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?.into_owned();
    let (p, flat) = positions_or_layout(s, &m)?;
    let record = crate::MoleculeRecord {
        mol: m,
        name: first_line(&s.title),
        properties: s.properties.clone(),
        coordinates_2d: flat.then(|| p.iter().map(|q| [q[0], q[1]]).collect()),
        coordinates_3d: (!flat).then_some(p),
    };
    crate::write_mrv(&record, &crate::MrvWriteOptions::default()).map_err(err)
}

fn cif(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let cell = s.cell.as_ref().map(|v| {
        let (l, a) = cell_parameters(v);
        crate::UnitCell {
            a: l[0],
            b: l[1],
            c: l[2],
            alpha: a[0],
            beta: a[1],
            gamma: a[2],
        }
    });
    Ok(crate::write_cif(&m, &tuples3(p), cell.as_ref()))
}

fn cssr(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let mut neighbors = vec![Vec::new(); s.atom_count()];
    for (a, b, _) in bond_list(&m) {
        neighbors[a].push(b as u32 + 1);
        neighbors[b].push(a as u32 + 1);
    }
    let (cell_lengths, cell_angles) = match &s.cell {
        Some(v) => cell_parameters(v),
        None => ([1.0; 3], [90.0; 3]),
    };
    let charges = s.partial_charges.as_ref();
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .zip(neighbors)
        .enumerate()
        .map(|(i, ((e, &position), neighbors))| crate::CssrAtom {
            serial: i as u32 + 1,
            label: format!("{}{}", e.symbol(), i + 1),
            position,
            neighbors,
            charge: charges.and_then(|q| q.get(i).copied()),
        })
        .collect();
    crate::write_cssr(&crate::CssrRecord {
        cell_lengths,
        cell_angles,
        space_group: None,
        title: first_line(&s.title),
        title2: String::new(),
        coordinates: crate::CssrCoordinates::Cartesian,
        atoms,
    })
    .map_err(err)
}

fn alchemy(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let charges = s.partial_charges.as_ref();
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .enumerate()
        .map(|(i, (e, &position))| crate::AlchemyAtom {
            serial: i as u32 + 1,
            atom_type: e.symbol().to_ascii_uppercase(),
            position,
            charge: charges.and_then(|q| q.get(i).copied()).unwrap_or(0.0),
        })
        .collect();
    let bonds = bond_list(&m)
        .into_iter()
        .enumerate()
        .map(|(k, (a, b, order))| crate::AlchemyBond {
            serial: k as u32 + 1,
            atoms: [a as u32 + 1, b as u32 + 1],
            kind: match order {
                BondOrder::Double => crate::AlchemyBondKind::Double,
                BondOrder::Triple => crate::AlchemyBondKind::Triple,
                BondOrder::Aromatic => crate::AlchemyBondKind::Aromatic,
                _ => crate::AlchemyBondKind::Single,
            },
        })
        .collect();
    crate::write_alchemy(&crate::AlchemyRecord {
        charges: u32::from(charges.is_some()),
        header_rest: String::new(),
        atoms,
        bonds,
    })
    .map_err(err)
}

fn gpr(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let ids = 0..s.atom_count() as u32;
    let atoms = z(s)?
        .into_iter()
        .zip(ids.clone())
        .map(|(atomic_number, id)| crate::GprAtom { id, atomic_number })
        .collect();
    let bonds = bond_list(&m)
        .into_iter()
        .map(|(a, b, order)| crate::GprBond {
            atoms: [a as u32, b as u32],
            order: match order {
                BondOrder::Double => crate::GprBondOrder::D,
                BondOrder::Triple => crate::GprBondOrder::T,
                BondOrder::Aromatic => crate::GprBondOrder::C,
                _ => crate::GprBondOrder::S,
            },
        })
        .collect();
    let coordinates = p
        .iter()
        .zip(ids.clone())
        .map(|(q, atom_id)| crate::GprCoordinate {
            atom_id,
            position_nm: q.map(|x| format!("{:.6}", x / 10.0)),
        })
        .collect();
    let partial_charges = s.partial_charges.as_ref().map(|q| {
        q.iter()
            .zip(ids)
            .map(|(c, atom_id)| crate::GprPartialCharge {
                atom_id,
                value: format!("{c:.6}"),
            })
            .collect()
    });
    crate::write_gpr(&crate::GprRecord {
        atoms,
        bonds,
        coordinates,
        partial_charges,
    })
    .map_err(err)
}
