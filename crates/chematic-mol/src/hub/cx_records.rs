//! CXSMILES blocks on SMILES records: `smiles |...| name`.
//!
//! Coordinates, radicals, enhanced stereo and R-group numbers go onto the
//! structure; the title keeps only the name. Atom labels and properties,
//! which a [`chematic_core::Molecule`] has no field for, travel in a private
//! property so a SMILES output can write them again.

use super::HubStructure;
use chematic_core::{AtomIdx, Molecule, RGroupLabel};
use chematic_smiles::{CxAtomProp, CxSmiles};

/// Marks a structure read from CXSMILES; the value holds labels and atom
/// properties as tab-separated lines. Never written as a data field.
pub(super) const PROPERTY: &str = "_cxsmiles";

/// Marks a structure whose molfile carried query conditions (`M  SUB`,
/// `M  UNS`, `M  RBC`), which the hub graph does not hold.
pub(super) const QUERY_PROPERTY: &str = "_query_conditions";

/// Properties that describe the source rather than being its data fields.
pub(super) fn is_private(key: &str) -> bool {
    key == PROPERTY || key == QUERY_PROPERTY
}

/// The query conditions a MOL/SDF record declares, as `SUB,UNS`.
pub(super) fn query_conditions(record: &str) -> Option<String> {
    let found: Vec<&str> = [
        ("M  SUB", " SUBST=", "SUB"),
        ("M  UNS", " UNSAT=", "UNS"),
        ("M  RBC", " RBCNT=", "RBC"),
    ]
    .iter()
    .filter(|(v2000, v3000, _)| {
        record
            .lines()
            .any(|l| l.starts_with(v2000) || l.starts_with("M  V30") && l.contains(v3000))
    })
    .map(|(_, _, name)| *name)
    .collect();
    (!found.is_empty()).then(|| found.join(","))
}

/// A SMILES-file record whose name begins with a readable CX block.
pub(super) fn read(smiles: &str, name: &str) -> Option<HubStructure> {
    let end = name.strip_prefix('|')?.find('|')? + 2;
    let text = format!("{smiles} {}", &name[..end]);
    let cx = chematic_smiles::parse_cxsmiles(&text).ok()?;
    let coords = chematic_smiles::cx::cx_coordinates(&text, cx.mol.atom_count()).ok()?;
    let mut mol = cx.mol;
    let mut kept = String::new();
    for (i, label) in cx.atom_labels.iter().enumerate() {
        let Some(label) = label else { continue };
        kept.push_str(&format!("L\t{i}\t{label}\n"));
        let number = label.trim_start_matches('_').strip_prefix('R');
        if let Some(group) = number.and_then(|n| RGroupLabel::numbered(n.parse().ok()?))
            && mol.atom(AtomIdx(i as u32)).wildcard
        {
            mol.set_r_group(AtomIdx(i as u32), group);
        }
    }
    for p in &cx.atom_props {
        kept.push_str(&format!("P\t{}\t{}\t{}\n", p.atom.0, p.key, p.value));
    }
    let positions: Option<Vec<[f64; 3]>> =
        coords.map(|c| c.iter().map(|p| [p.x, p.y, p.z]).collect());
    let flat = positions
        .as_ref()
        .is_some_and(|p| p.iter().all(|q| q[2] == 0.0));
    let mut s = HubStructure::from_molecule(mol, positions, name[end..].trim().to_string());
    s.two_dimensional = flat;
    s.properties.push((PROPERTY.into(), kept));
    Some(s)
}

/// `m` as CXSMILES, for a structure read from CXSMILES.
pub(super) fn write(s: &HubStructure, m: &Molecule) -> Option<String> {
    let (_, kept) = s.properties.iter().find(|(k, _)| k == PROPERTY)?;
    let n = m.atom_count();
    let mut cx = CxSmiles {
        mol: m.clone(),
        atom_labels: vec![None; n],
        atom_props: Vec::new(),
        atom_radicals: vec![None; n],
        wavy_bonds: Vec::new(),
    };
    // Atom indices only hold while no hydrogen was folded away.
    let same_atoms = n == s.atomic_numbers.len();
    for line in kept.lines().filter(|_| same_atoms) {
        let mut parts = line.splitn(4, '\t');
        let (kind, index) = (parts.next()?, parts.next()?.parse::<usize>().ok()?);
        match kind {
            "L" => *cx.atom_labels.get_mut(index)? = Some(parts.next()?.to_string()),
            _ => cx.atom_props.push(CxAtomProp {
                atom: AtomIdx(index as u32),
                key: parts.next()?.to_string(),
                value: parts.next()?.to_string(),
            }),
        }
    }
    let points: Option<Vec<chematic_3d::Point3>> = s
        .positions
        .as_ref()
        .filter(|p| same_atoms && p.len() == n)
        .map(|p| {
            p.iter()
                .map(|&[x, y, z]| chematic_3d::Point3::new(x, y, z))
                .collect()
        });
    chematic_smiles::cx::write_cxsmiles_with_coordinates(&cx, &[], points.as_deref()).ok()
}
