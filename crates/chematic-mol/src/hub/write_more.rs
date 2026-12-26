//! Hub writers for the remaining chematic format modules.

use chematic_core::{BondOrder, Element, Molecule};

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
        "gro" => gro,
        "pqr" => pqr,
        "mmcif" => mmcif,
        "hin" => hin,
        "car" => car,
        "bgf" => bgf,
        "c3d1" => c3d1,
        "c3d2" => c3d2,
        "config" => dlpoly,
        "xsf" => xsf,
        _ => return super::write_extra::writer(id),
    })
}

fn err(e: impl ToString) -> String {
    e.to_string()
}

fn z(s: &HubStructure) -> Result<Vec<u8>, String> {
    Ok(elements(s)?.iter().map(|e| e.atomic_number()).collect())
}

pub(super) fn first_line(t: &str) -> String {
    t.lines().next().unwrap_or("").trim().to_string()
}

pub(super) fn bond_list(m: &Molecule) -> Vec<(usize, usize, BondOrder)> {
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
        charge: net_charge(s, o),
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

/// The stated total charge, else the sum of the formal charges of the
/// structure's graph (an SDF anion keeps its charge in an input deck).
pub(super) fn net_charge(s: &HubStructure, o: &HubOptions) -> i32 {
    s.charge.unwrap_or_else(|| {
        graph(s, o).map_or(0, |m| m.atoms().map(|(_, a)| i32::from(a.charge)).sum())
    })
}

pub(super) fn charge_multiplicity(s: &HubStructure, o: &HubOptions) -> (i32, u32) {
    let charge = net_charge(s, o);
    let multiplicity = s.multiplicity.unwrap_or_else(|| {
        let electrons: i32 = s.atomic_numbers.iter().map(|&z| z as i32).sum::<i32>() - charge;
        if electrons % 2 == 0 { 1 } else { 2 }
    });
    (charge, multiplicity)
}

fn qcin(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let (charge, multiplicity) = charge_multiplicity(s, o);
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

fn jin(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let (charge, multiplicity) = charge_multiplicity(s, o);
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
    let (m, p, _) = drawn_or_3d(s, graph(s, o)?.into_owned())?;
    Ok(crate::write_ket_3d(&m, &tuples3(&p)))
}

fn mrv(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?.into_owned();
    let (m, p, flat) = drawn_or_3d(s, m)?;
    let record = crate::MoleculeRecord {
        mol: m,
        name: first_line(&s.title),
        properties: s.properties.clone(),
        coordinates_2d: flat.then(|| p.iter().map(|q| [q[0], q[1]]).collect()),
        coordinates_3d: (!flat).then_some(p),
    };
    crate::write_mrv(&record, &crate::MrvWriteOptions::default()).map_err(err)
}

/// `m` with its 3D positions, or drawn (wedges; with no coordinates,
/// chematic's layout with undeclared double bonds unspecified).
fn drawn_or_3d(s: &HubStructure, m: Molecule) -> Result<(Molecule, Vec<[f64; 3]>, bool), String> {
    if let Some(p) = s.positions.as_ref().filter(|_| !s.two_dimensional) {
        return Ok((m, p.clone(), false));
    }
    let (d, xy) = super::write::drawing(s, &m)?;
    Ok((d, xy.iter().map(|q| [q.0, q.1, 0.0]).collect(), true))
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
    let coords = tuples3(p);
    // Refuses a degenerate cell or non-finite coordinates instead of writing
    // NaN fractions.
    crate::write_cif_checked(&m, &coords, cell.as_ref()).map_err(err)?;
    Ok(crate::write_cif(&m, &coords, cell.as_ref()))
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

/// The Alchemy type of an element, spelled as Open Babel's type table knows
/// it: `P3` (bare `P` is not a type), the halogens and a few others in
/// capitals, every other two-letter symbol as written (`Si`, `Na`).
fn alchemy_type(e: Element) -> String {
    match e.symbol() {
        "P" => "P3".into(),
        s @ ("Cl" | "Br" | "Li" | "Ge" | "Se" | "Sn") => s.to_ascii_uppercase(),
        s => s.into(),
    }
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
            atom_type: alchemy_type(e),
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

/// Residue labels of each atom: the source's, else one `UNL` residue with
/// element-numbered atom names.
pub(super) fn residue_labels(s: &HubStructure) -> Result<Vec<super::HubResidueAtom>, String> {
    let source = s.residues.as_ref().filter(|r| r.len() == s.atom_count());
    Ok(elements(s)?
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let mut r = source.map_or_else(
                || super::HubResidueAtom {
                    atom_name: String::new(),
                    residue_name: String::new(),
                    residue_number: 1,
                    chain: String::new(),
                    hetero: true,
                },
                |r| r[i].clone(),
            );
            if r.atom_name.trim().is_empty() {
                r.atom_name = format!("{}{}", e.symbol(), i + 1);
            }
            if r.residue_name.trim().is_empty() {
                r.residue_name = "UNL".into();
            }
            r
        })
        .collect())
}

pub(super) fn neighbor_lists(m: &Molecule, n: usize) -> Vec<Vec<(usize, BondOrder)>> {
    let mut out = vec![Vec::new(); n];
    for (a, b, o) in bond_list(m) {
        out[a].push((b, o));
        out[b].push((a, o));
    }
    out
}

fn gro(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let labels = residue_labels(s)?;
    if s.atom_count() > 99_999 {
        return Err("GRO holds at most 99,999 atoms".into());
    }
    let mut out = format!("{}\n{:5}\n", first_line(&s.title), s.atom_count());
    // Nanometres in GRO, ångströms in PQR: both use eight-column fields.
    check_fixed3(p, 0.1, "GRO")?;
    for (i, (q, r)) in p.iter().zip(&labels).enumerate() {
        out.push_str(&format!(
            "{:>5}{:<5}{:>5}{:>5}{:8.3}{:8.3}{:8.3}\n",
            r.residue_number.rem_euclid(100_000),
            truncate(&r.residue_name, 5),
            truncate(r.atom_name.trim(), 5),
            (i + 1) % 100_000,
            q[0] / 10.0,
            q[1] / 10.0,
            q[2] / 10.0
        ));
    }
    let b = s.cell.map_or([0.0; 9], |c| {
        [
            c[0][0], c[1][1], c[2][2], c[0][1], c[0][2], c[1][0], c[1][2], c[2][0], c[2][1],
        ]
    });
    let used = if b[3..].iter().all(|&x| x == 0.0) {
        3
    } else {
        9
    };
    let line: Vec<String> = b[..used]
        .iter()
        .map(|x| format!("{:10.5}", x / 10.0))
        .collect();
    out.push_str(&line.join(""));
    out.push('\n');
    Ok(out)
}

/// Refuse coordinates that would spill out of an eight-column `%8.3f` field.
fn check_fixed3(p: &[[f64; 3]], scale: f64, format: &str) -> Result<(), String> {
    let wide = |v: &f64| !v.is_finite() || format!("{:.3}", v * scale).len() > 8;
    match p.iter().position(|xyz| xyz.iter().any(wide)) {
        Some(i) => Err(format!(
            "atom {} has a coordinate outside the {format} 8.3 field",
            i + 1
        )),
        None => Ok(()),
    }
}

fn truncate(s: &str, n: usize) -> &str {
    s.get(..n.min(s.len())).unwrap_or(s)
}

/// PQR in Open Babel's PDB-column layout: charge and radius after the
/// coordinates, element at the end.
fn pqr(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let labels = residue_labels(s)?;
    let charges = s.partial_charges.as_ref();
    check_fixed3(p, 1.0, "PQR")?;
    // PQR is read by whitespace, so a long residue name is kept whole.
    if let Some(i) = labels
        .iter()
        .position(|r| r.residue_name.trim().contains(char::is_whitespace))
    {
        return Err(format!("atom {} has whitespace in its residue name", i + 1));
    }
    let mut out = String::new();
    for (i, ((e, q), r)) in elements(s)?.into_iter().zip(p).zip(&labels).enumerate() {
        let name = r.atom_name.trim();
        let name = if e.symbol().len() == 1 && name.len() < 4 {
            format!(" {name:<3}")
        } else {
            format!("{:<4}", truncate(name, 4))
        };
        out.push_str(&format!(
            "{:<6}{:>5} {} {:>3} {:1}{:>4}    {:8.3}{:8.3}{:8.3} {:11.8} {:7.3}\n",
            if r.hetero { "HETATM" } else { "ATOM" },
            (i + 1) % 100_000,
            name,
            r.residue_name.trim(),
            truncate(&r.chain, 1),
            r.residue_number.rem_euclid(10_000),
            q[0],
            q[1],
            q[2],
            charges.and_then(|c| c.get(i).copied()).unwrap_or(0.0),
            e.vdw_radius()
        ));
    }
    out.push_str("END\n");
    Ok(out)
}

fn mmcif(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let labels = residue_labels(s)?;
    let atoms: Vec<crate::MmcifAtomRecord> = elements(s)?
        .into_iter()
        .zip(p)
        .zip(&labels)
        .enumerate()
        .map(|(i, ((element, q), r))| crate::MmcifAtomRecord {
            group_pdb: if r.hetero { "HETATM" } else { "ATOM" }.into(),
            serial: i as i64 + 1,
            element,
            atom_name: r.atom_name.trim().to_string(),
            alt_loc: None,
            res_name: r.residue_name.clone(),
            chain_id: if r.chain.is_empty() {
                "A".into()
            } else {
                r.chain.clone()
            },
            res_seq: r.residue_number as i64,
            label_seq_id: None,
            icode: None,
            x: q[0],
            y: q[1],
            z: q[2],
            occupancy: 1.0,
            b_iso: 0.0,
            formal_charge: None,
            entity_id: None,
            model_num: 1,
        })
        .collect();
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
    let name: String = first_line(&s.title)
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
        .collect();
    let name = if name.is_empty() {
        "chematic".to_string()
    } else {
        name
    };
    Ok(crate::write_mmcif(&atoms, cell.as_ref(), None, &name))
}

/// HyperChem HIN (Open Babel's layout): `atom` rows with neighbor/order pairs.
fn hin(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let nb = neighbor_lists(&m, s.atom_count());
    let charges = s.partial_charges.as_ref();
    let mut out = String::from("forcefield mm+\n");
    out.push_str(&format!(
        "mol 1 \"{}\"\n",
        first_line(&s.title).replace('"', "'")
    ));
    for (i, (e, q)) in elements(s)?.iter().zip(p).enumerate() {
        let a = m.atom(chematic_core::AtomIdx(i as u32));
        out.push_str(&format!(
            "atom {} - {:<2} ** - {:.5} {:.5} {:.5} {:.5} {}",
            i + 1,
            e.symbol(),
            charges
                .and_then(|c| c.get(i).copied())
                .unwrap_or(a.charge as f64),
            q[0],
            q[1],
            q[2],
            nb[i].len()
        ));
        for &(j, order) in &nb[i] {
            let c = match order {
                BondOrder::Double => 'd',
                BondOrder::Triple => 't',
                BondOrder::Aromatic => 'a',
                _ => 's',
            };
            out.push_str(&format!(" {} {c}", j + 1));
        }
        out.push('\n');
    }
    out.push_str("endmol 1\n");
    Ok(out)
}

fn car(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let labels = residue_labels(s)?;
    let charges = s.partial_charges.as_ref();
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .zip(&labels)
        .enumerate()
        .map(|(i, ((e, &position), r))| crate::BiosymCarAtom {
            name: format!("{}{}", e.symbol(), i + 1),
            position,
            // `residue_labels` names unnamed residues UNL.
            residue_name: truncate(&r.residue_name, 4).to_string(),
            residue_number: r.residue_number.to_string(),
            potential_type: e.symbol().to_ascii_lowercase(),
            element: e.symbol().to_string(),
            charge: charges.and_then(|c| c.get(i).copied()).unwrap_or(0.0),
        })
        .collect();
    let cell = s.cell.as_ref().map(|v| {
        let (lengths, angles) = cell_parameters(v);
        crate::BiosymCarCell {
            lengths,
            angles,
            space_group: Some("P1".into()),
        }
    });
    crate::write_biosym_car(&crate::BiosymCarRecord {
        archive: "!BIOSYM archive 3".into(),
        pbc: if cell.is_some() { "ON" } else { "OFF" }.into(),
        title: first_line(&s.title),
        date: None,
        cell,
        molecules: vec![atoms],
    })
    .map_err(err)
}

fn bgf(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let mut m = graph(s, o)?.into_owned();
    // BGF states integer bond orders.
    let _ = chematic_perception::kekulize_inplace(&mut m);
    let p = positions(s)?;
    let nb = neighbor_lists(&m, s.atom_count());
    let labels = residue_labels(s)?;
    let charges = s.partial_charges.as_ref();
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .zip(&labels)
        .enumerate()
        .map(|(i, ((e, &position_angstrom), r))| crate::BgfAtom {
            kind: crate::BgfAtomKind::Hetatm,
            id: i as u32 + 1,
            name: truncate(&format!("{}{}", e.symbol(), i + 1), 5).to_string(),
            residue_name: truncate(&r.residue_name, 3).to_string(),
            chain: if r.chain.is_empty() {
                "A".into()
            } else {
                truncate(&r.chain, 1).to_string()
            },
            residue_id: r.residue_number.to_string(),
            position_angstrom,
            force_field_type: dreiding_type(e.atomic_number(), e.symbol(), &nb[i]),
            max_bonds: nb[i].len() as u16,
            lone_pairs: 0,
            partial_charge: charges.and_then(|c| c.get(i).copied()).unwrap_or(0.0),
        })
        .collect();
    let connectivity = nb
        .iter()
        .enumerate()
        .filter(|(_, n)| !n.is_empty())
        .map(|(i, n)| crate::BgfConnectivity {
            atom: i as u32 + 1,
            neighbors: n.iter().map(|&(j, _)| j as u32 + 1).collect(),
            orders: Some(
                n.iter()
                    .map(|&(_, o)| order_number(o).round() as u8)
                    .collect(),
            ),
        })
        .collect();
    crate::write_bgf(&crate::BgfRecord {
        version: 200,
        description: Some(first_line(&s.title)).filter(|t| !t.is_empty()),
        remarks: Vec::new(),
        force_field: Some("DREIDING".into()),
        atoms,
        connectivity,
    })
    .map_err(err)
}

/// DREIDING type (`C_3`, `C_R`, `O_2`, `Cl`): what Open Babel reads BGF
/// elements and hybridization from.
fn dreiding_type(z: u8, symbol: &str, n: &[(usize, BondOrder)]) -> String {
    let count = |o: BondOrder| n.iter().filter(|&&(_, b)| b == o).count();
    let hybrid = if count(BondOrder::Aromatic) > 0 {
        "R"
    } else if count(BondOrder::Triple) > 0 || count(BondOrder::Double) > 1 {
        "1"
    } else if count(BondOrder::Double) > 0 {
        "2"
    } else {
        "3"
    };
    match z {
        1 | 9 | 53 => format!("{symbol}_"),
        17 | 35 => symbol.to_string(),
        6 | 7 | 8 | 15 | 16 | 14 | 5 => format!("{symbol}_{hybrid}"),
        _ => symbol.to_string(),
    }
}

fn chem3d(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    let m = graph(s, o)?;
    let p = positions(s)?;
    let nb = neighbor_lists(&m, s.atom_count());
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .zip(nb)
        .enumerate()
        .map(|(i, ((e, &position), n))| crate::Chem3dAtom {
            symbol: e.symbol().to_string(),
            serial: i as u32 + 1,
            position,
            atom_type: Some(mm2_type(e.atomic_number(), &n)),
            neighbors: n.iter().map(|&(j, _)| j as u32 + 1).collect(),
        })
        .collect();
    crate::write_chem3d(&crate::Chem3dRecord {
        header_rest: String::new(),
        atoms,
    })
    .map_err(err)
}

/// MM2 atom type (the numbering Chem3D and Open Babel's `c3d1` use) from
/// element and bond orders; other elements keep their atomic number.
pub(super) fn mm2_type(z: u8, n: &[(usize, BondOrder)]) -> i64 {
    let multiple = |o: BondOrder| n.iter().filter(|&&(_, b)| b == o).count();
    let (double, triple, aromatic) = (
        multiple(BondOrder::Double),
        multiple(BondOrder::Triple),
        multiple(BondOrder::Aromatic),
    );
    match z {
        1 => 5,
        6 if triple > 0 || double > 1 => 4,
        6 if double > 0 || aromatic > 0 => 2,
        6 => 1,
        7 if triple > 0 => 10,
        7 if double > 0 || aromatic > 0 => 9,
        7 => 8,
        8 if double > 0 => 7,
        8 => 6,
        9 => 11,
        17 => 12,
        35 => 13,
        53 => 14,
        16 => 15,
        15 => 25,
        14 => 19,
        5 => 26,
        _ => z as i64,
    }
}

fn c3d1(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    chem3d(s, o)
}

fn c3d2(s: &HubStructure, o: &HubOptions) -> Result<String, String> {
    chem3d(s, o)
}

fn dlpoly(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let atoms = elements(s)?
        .into_iter()
        .zip(p)
        .enumerate()
        .map(|(i, (e, &position))| crate::DlpolyAtom {
            name: e.symbol().to_string(),
            index: Some(i + 1),
            header_extra: Vec::new(),
            position,
            velocity: None,
            force: None,
        })
        .collect();
    crate::write_dlpoly_config(&crate::DlpolyConfig {
        title: first_line(&s.title),
        levcfg: 0,
        imcon: if s.cell.is_some() { 3 } else { 0 },
        declared_atom_count: Some(s.atom_count()),
        cell_vectors: s.cell,
        atoms,
    })
    .map_err(err)
}

/// XCrySDen structure: `CRYSTAL` with `PRIMVEC`/`PRIMCOORD` when the
/// structure has a cell, else a molecular `ATOMS` block.
fn xsf(s: &HubStructure, _: &HubOptions) -> Result<String, String> {
    let p = positions(s)?;
    let z = z(s)?;
    let mut out = String::new();
    if let Some(c) = s.cell {
        out.push_str("CRYSTAL\nPRIMVEC\n");
        for v in c {
            out.push_str(&format!("{:16.9} {:16.9} {:16.9}\n", v[0], v[1], v[2]));
        }
        out.push_str(&format!("PRIMCOORD\n{} 1\n", z.len()));
    } else {
        out.push_str("ATOMS\n");
    }
    for (z, q) in z.iter().zip(p) {
        out.push_str(&format!(
            "{z:3} {:16.9} {:16.9} {:16.9}\n",
            q[0], q[1], q[2]
        ));
    }
    Ok(out)
}
