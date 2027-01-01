use super::*;

#[cfg(test)]
#[path = "stereo3d_guard_tests.rs"]
mod stereo3d_guard_tests;

/// Parse a MOL V2000 string, running stereo perception and returning every
/// rejected wedge/hash center as a structured [`StereoDiagnostic`].
///
/// The parser follows the MDL/CTfile fixed-width column layout. `coords[i]`
/// is the `(x, y)` position for atom `i` extracted from the atom block.
/// Z-coordinates are discarded. This is the one parsing core for V2000 MOL
/// text -- [`parse_mol_with_coords`]/[`parse_mol`] are thin wrappers that
/// discard `stereo_diagnostics`, and [`crate::sdf`]'s readers delegate here
/// per record.
///
/// Local tetrahedral parity (`Atom.chirality` + `Molecule::stereo_neighbor_order`)
/// is perceived unconditionally whenever a wedge/hash bond is present --
/// mirroring RDKit's own `assignChiralTypesFromBondDirs`, which runs
/// regardless of a `sanitize`-equivalent flag. It never touches `Atom.cip_code`
/// and never depends on CIP ranking.
pub fn read_mol_with_diagnostics(input: &str) -> Result<MolReadReport, MolParseError> {
    read_mol_internal(input, true)
}

/// Parse a MOL V2000 block without optional stereo/3D diagnostics.
///
/// This is used by the RDKit-compatible `SDMolSupplier` path, whose contract
/// is the molecule graph plus metadata and SD properties. Keeping the parser
/// and fixed-width validation shared with [`read_mol_with_diagnostics`] avoids
/// semantic drift while skipping perception and geometry work.
#[allow(clippy::type_complexity)]
pub(crate) fn parse_mol_fast(input: &str) -> Result<(Molecule, MolMetadata), MolParseError> {
    let report = read_mol_internal(input, false)?;
    Ok((report.mol, report.metadata))
}

type NumberedLines<'a> = std::iter::Enumerate<std::str::Lines<'a>>;

fn next_required<'a>(lines: &mut NumberedLines<'a>) -> Result<(usize, &'a str), MolParseError> {
    lines
        .next()
        .map(|(index, line)| (index + 1, line))
        .ok_or(MolParseError::UnexpectedEnd)
}

fn parse_header(
    lines: &mut NumberedLines<'_>,
) -> Result<(MolMetadata, CoordinateDimension), MolParseError> {
    let name = next_required(lines)?.1.to_string();
    let line2 = next_required(lines)?.1;
    let comment = next_required(lines)?.1.to_string();
    Ok((
        MolMetadata {
            name,
            comment,
            v3000_sgroups: Vec::new(),
            v3000_bond_properties: Vec::new(),
            v3000_atom_properties: Vec::new(),
        },
        parse_dimension_code(line2),
    ))
}

pub(super) fn parse_counts(lines: &mut NumberedLines<'_>) -> Result<(usize, usize), MolParseError> {
    let (line_number, line) = next_required(lines)?;
    // Old writers (MACCS-II, early Open Babel and ACD) leave the version tag
    // out; RDKit reads such a counts line as V2000, and so does this reader.
    if !line.contains("V2000") && line.contains("V3000") {
        return Err(MolParseError::InvalidCountLine {
            line: line_number,
            detail: "missing V2000 version tag".to_string(),
        });
    }
    let make_error = |line, detail| MolParseError::InvalidCountLine { line, detail };
    // Three-digit fields: a V2000 counts line declares at most 999 atoms and
    // 999 bonds, so the counts need no separate size limit.
    let atoms = parse_field3(line, 0, line_number, make_error)?;
    let bonds = parse_field3(line, 3, line_number, make_error)?;
    Ok((atoms, bonds))
}

fn parse_z_coordinate(line: &str, line_number: usize) -> Result<f64, MolParseError> {
    let Some(raw) = line.get(20..30) else {
        return Ok(0.0);
    };
    // The spelling nearly every writer uses for a flat atom.
    if raw == "    0.0000" {
        return Ok(0.0);
    }
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "0.0000" || trimmed == "0" {
        return Ok(0.0);
    }
    let value: f64 = trimmed
        .parse()
        .map_err(|_| MolParseError::InvalidAtomLine {
            line: line_number,
            detail: format!("cannot parse z coordinate from '{trimmed}'"),
        })?;
    value
        .is_finite()
        .then_some(value)
        .ok_or_else(|| MolParseError::InvalidAtomLine {
            line: line_number,
            detail: format!("z coordinate is not finite (NaN/Infinite): '{trimmed}'"),
        })
}

fn parse_atom_identity(
    symbol: &str,
    line_number: usize,
) -> Result<(Atom, Option<WildcardLabel>), MolParseError> {
    // The common left-justified spellings need none of the checks below.
    let common = match symbol {
        "C  " => Some(Element::C),
        "N  " => Some(Element::N),
        "O  " => Some(Element::O),
        "H  " => Some(Element::H),
        "S  " => Some(Element::S),
        "P  " => Some(Element::P),
        "F  " => Some(Element::F),
        "Cl " => Some(Element::CL),
        "Br " => Some(Element::BR),
        _ => None,
    };
    if let Some(element) = common {
        return Ok((Atom::new(element), None));
    }
    let trimmed = symbol.trim();
    if trimmed == "*" {
        return Ok((Atom::wildcard(), None));
    }
    if trimmed == "R" || trimmed == "R#" {
        return Ok((
            Atom::wildcard(),
            Some(WildcardLabel::RGroup(RGroupLabel::unnumbered())),
        ));
    }
    if let Some(label) = GenericLabel::from_symbol(trimmed) {
        return Ok((Atom::wildcard(), Some(WildcardLabel::Generic(label))));
    }
    if let Some(number) = trimmed.strip_prefix('R')
        && !number.is_empty()
        && number.bytes().all(|byte| byte.is_ascii_digit())
    {
        let label = number
            .parse::<u16>()
            .ok()
            .and_then(RGroupLabel::numbered)
            .ok_or_else(|| MolParseError::UnknownElement {
                symbol: trimmed.to_string(),
                line: line_number,
            })?;
        return Ok((Atom::wildcard(), Some(WildcardLabel::RGroup(label))));
    }
    let element = crate::element_symbol::lenient_element(trimmed).ok_or_else(|| {
        MolParseError::UnknownElement {
            symbol: trimmed.to_string(),
            line: line_number,
        }
    })?;
    Ok((Atom::new(element), None))
}

struct ParsedAtom {
    atom: Atom,
    r_group: Option<WildcardLabel>,
    coords: (f64, f64),
    z: f64,
    valence: Option<u8>,
    default_valence: bool,
    parity: u8,
}

fn parse_atom_line(
    line: &str,
    line_number: usize,
    atom_index: usize,
    include_diagnostics: bool,
) -> Result<ParsedAtom, MolParseError> {
    let z = parse_z_coordinate(line, line_number)?;
    let coords = if include_diagnostics {
        let parse = |range: std::ops::Range<usize>| {
            line.get(range)
                .and_then(|value| value.trim().parse().ok())
                .unwrap_or(0.0)
        };
        (parse(0..10), parse(10..20))
    } else {
        (0.0, 0.0)
    };
    let symbol = line
        .get(31..34)
        .ok_or_else(|| MolParseError::InvalidAtomLine {
            line: line_number,
            detail: format!("atom line {atom_index} too short for element field"),
        })?;
    let (mut atom, r_group) = parse_atom_identity(symbol, line_number)?;
    atom.charge = line
        .get(36..39)
        .map(|field| {
            if field == "  0" {
                return 0;
            }
            let code = parse_unsigned_ascii(field)
                .and_then(|value| i8::try_from(value).ok())
                .unwrap_or_else(|| field.trim().parse().unwrap_or(0));
            decode_charge(code)
        })
        .unwrap_or(0);
    atom.isotope = line
        .get(34..36)
        .and_then(|field| decode_mass_difference(atom.element, field))
        // "D" and "T" are read as hydrogen.
        .or_else(|| {
            (atom.element == Element::H)
                .then(|| crate::element_symbol::hydrogen_isotope(symbol.trim()))
                .flatten()
        });
    atom.atom_map = line
        .get(60..63)
        .and_then(parse_unsigned_ascii)
        .and_then(|value| u16::try_from(value).ok())
        .filter(|value| *value != 0);
    let valence_field = line.get(48..51).and_then(parse_unsigned_ascii);
    let valence = valence_field
        .filter(|value| *value != 0 && *value <= 15)
        .map(|value| if value == 15 { 0 } else { value as u8 });
    let parity = line
        .get(39..42)
        .and_then(parse_unsigned_ascii)
        .and_then(|value| u8::try_from(value).ok())
        .unwrap_or(0);
    Ok(ParsedAtom {
        atom,
        r_group,
        coords,
        z,
        valence,
        default_valence: valence_field == Some(0),
        parity,
    })
}

struct AtomBlock {
    builder: MoleculeBuilder,
    coords: Vec<(f64, f64)>,
    raw_z: Vec<f64>,
    valences: Vec<(AtomIdx, u8)>,
    default_valences: Vec<AtomIdx>,
    parities: Vec<(AtomIdx, u8)>,
}

fn parse_atom_block(
    lines: &mut NumberedLines<'_>,
    atom_count: usize,
    bond_count: usize,
    include_diagnostics: bool,
) -> Result<AtomBlock, MolParseError> {
    let mut block = AtomBlock {
        builder: MoleculeBuilder::with_capacity(atom_count, bond_count),
        coords: Vec::with_capacity(if include_diagnostics { atom_count } else { 0 }),
        raw_z: Vec::with_capacity(if include_diagnostics { atom_count } else { 0 }),
        valences: Vec::new(),
        default_valences: Vec::new(),
        parities: Vec::new(),
    };
    for atom_index in 0..atom_count {
        let (line_number, line) = next_required(lines)?;
        let parsed = parse_atom_line(line, line_number, atom_index, include_diagnostics)?;
        if include_diagnostics {
            block.coords.push(parsed.coords);
            block.raw_z.push(parsed.z);
        }
        let index = block.builder.add_atom(parsed.atom);
        if parsed.parity == 1 || parsed.parity == 2 {
            block.parities.push((index, parsed.parity));
        }
        if let Some(valence) = parsed.valence {
            block.valences.push((index, valence));
        } else if parsed.default_valence {
            block.default_valences.push(index);
        }
        if let Some(label) = parsed.r_group {
            block.builder.set_wildcard_label(index, label);
        }
    }
    Ok(block)
}

fn parse_bond_line(
    builder: &mut MoleculeBuilder,
    line: &str,
    line_number: usize,
    bond_index: usize,
) -> Result<(BondIdx, bool), MolParseError> {
    let make_error = |line, detail| MolParseError::InvalidBondLine { line, detail };
    let atom1 = parse_field3(line, 0, line_number, make_error)?;
    let atom2 = parse_field3(line, 3, line_number, make_error)?;
    let bond_type = parse_field3(line, 6, line_number, make_error)?;
    if atom1 == 0 || atom2 == 0 {
        return Err(MolParseError::InvalidBondLine {
            line: line_number,
            detail: format!("bond {bond_index}: atom indices are 1-based; got {atom1}/{atom2}"),
        });
    }
    let stereo = if line.len() >= 12 {
        parse_field3(line, 9, line_number, make_error).unwrap_or(0)
    } else {
        0
    };
    let order = match (bond_type, stereo) {
        (1, 1) => BondOrder::Up,
        (1, 6) => BondOrder::Down,
        (1, _) => BondOrder::Single,
        (2, _) => BondOrder::Double,
        (3, _) => BondOrder::Triple,
        (4, _) => BondOrder::Aromatic,
        (5, _) => BondOrder::QuerySingleOrDouble,
        (6, _) => BondOrder::QuerySingleOrAromatic,
        (7, _) => BondOrder::QueryDoubleOrAromatic,
        (8, _) => BondOrder::QueryAny,
        (9, _) => BondOrder::Dative,
        _ => BondOrder::Single,
    };
    let index = builder
        .add_bond(
            AtomIdx((atom1 - 1) as u32),
            AtomIdx((atom2 - 1) as u32),
            order,
        )
        .map_err(|error| MolParseError::InvalidBondLine {
            line: line_number,
            detail: format!("bond {bond_index}: {error}"),
        })?;
    // Stereo 3 on a double bond ("either") and 4 on a single bond (wiggly,
    // configuration at `atom1` explicitly unknown) are kept as declared.
    Ok((
        index,
        (bond_type == 2 && stereo == 3) || (bond_type == 1 && stereo == 4),
    ))
}

fn parse_bond_block(
    lines: &mut NumberedLines<'_>,
    builder: &mut MoleculeBuilder,
    bond_count: usize,
) -> Result<std::collections::HashSet<BondIdx>, MolParseError> {
    let mut unspecified_ez = std::collections::HashSet::new();
    for bond_index in 0..bond_count {
        let (line_number, line) = next_required(lines)?;
        let (index, unspecified) = parse_bond_line(builder, line, line_number, bond_index)?;
        if unspecified {
            unspecified_ez.insert(index);
            builder.set_bond_stereo_unspecified(index);
        }
    }
    Ok(unspecified_ez)
}

/// A wiggly single bond next to a double bond leaves that alkene's E/Z
/// unknown, as in the V3000 reader.
fn mark_doubles_next_to_wavy_bonds(
    mol: &mut Molecule,
    unspecified_ez: &mut std::collections::HashSet<BondIdx>,
) {
    let ends: std::collections::HashSet<AtomIdx> = unspecified_ez
        .iter()
        .map(|&idx| mol.bond(idx))
        .filter(|bond| bond.order == BondOrder::Single)
        .flat_map(|bond| [bond.atom1, bond.atom2])
        .collect();
    if ends.is_empty() {
        return;
    }
    let doubles: Vec<BondIdx> = mol
        .bonds()
        .filter(|(_, b)| {
            b.order == BondOrder::Double && (ends.contains(&b.atom1) || ends.contains(&b.atom2))
        })
        .map(|(idx, _)| idx)
        .collect();
    for idx in doubles {
        mol.set_bond_stereo_unspecified(idx);
        unspecified_ez.insert(idx);
    }
}

#[derive(Default)]
struct PropertyUpdates {
    charges: Vec<(AtomIdx, i8)>,
    isotopes: Vec<(AtomIdx, u16)>,
    r_groups: Vec<(AtomIdx, RGroupLabel)>,
    /// `M  RAD` CTfile codes, including singlets for drawing export.
    radicals: Vec<(AtomIdx, u8)>,
    charges_explicit: bool,
    isotopes_explicit: bool,
}

fn property_pairs<'a>(
    fields: &'a [&str],
    line_number: usize,
    tag: &str,
) -> Result<impl Iterator<Item = &'a [&'a str]>, MolParseError> {
    let count = fields
        .get(2)
        .and_then(|value| value.parse::<usize>().ok())
        .ok_or_else(|| MolParseError::InvalidPropertyLine {
            line: line_number,
            detail: format!("M {tag} lacks a valid entry count"),
        })?;
    let expected = 3usize.checked_add(count.saturating_mul(2)).ok_or_else(|| {
        MolParseError::InvalidPropertyLine {
            line: line_number,
            detail: format!("M {tag} entry count overflows"),
        }
    })?;
    if fields.len() != expected {
        return Err(MolParseError::InvalidPropertyLine {
            line: line_number,
            detail: format!(
                "M {tag} declares {count} entries but has {} values",
                fields.len().saturating_sub(3)
            ),
        });
    }
    Ok(fields[3..].chunks(2))
}

fn property_atom(
    raw: &str,
    line_number: usize,
    tag: &str,
    atom_count: usize,
) -> Result<AtomIdx, MolParseError> {
    raw.parse::<usize>()
        .ok()
        .filter(|id| *id > 0 && *id <= atom_count)
        .map(|id| AtomIdx((id - 1) as u32))
        .ok_or_else(|| MolParseError::InvalidPropertyLine {
            line: line_number,
            detail: format!("M {tag} atom id '{raw}' is outside 1..={atom_count}"),
        })
}

fn parse_charge_properties(
    fields: &[&str],
    line_number: usize,
    atom_count: usize,
    updates: &mut PropertyUpdates,
) -> Result<(), MolParseError> {
    for pair in property_pairs(fields, line_number, "CHG")? {
        let atom = property_atom(pair[0], line_number, "CHG", atom_count)?;
        let charge = pair[1]
            .parse::<i8>()
            .map_err(|_| MolParseError::InvalidPropertyLine {
                line: line_number,
                detail: format!("M CHG charge '{}' is not an i8", pair[1]),
            })?;
        updates.charges.push((atom, charge));
    }
    Ok(())
}

fn parse_isotope_properties(
    fields: &[&str],
    line_number: usize,
    atom_count: usize,
    updates: &mut PropertyUpdates,
) -> Result<(), MolParseError> {
    for pair in property_pairs(fields, line_number, "ISO")? {
        let atom = property_atom(pair[0], line_number, "ISO", atom_count)?;
        let isotope = pair[1]
            .parse::<u16>()
            .ok()
            .filter(|value| *value != 0)
            .ok_or_else(|| MolParseError::InvalidPropertyLine {
                line: line_number,
                detail: format!("M ISO mass '{}' must be a positive u16", pair[1]),
            })?;
        updates.isotopes.push((atom, isotope));
    }
    Ok(())
}

// Fixed-width M ISO pairs can touch when the mass occupies all four columns.
// Keep accepting historical whitespace-separated records through the caller.
fn fixed_isotope_fields(line: &str) -> Option<Vec<&str>> {
    if !line.starts_with("M  ISO") {
        return None;
    }
    let count = line.get(6..9)?.trim().parse::<usize>().ok()?;
    let end = 9usize.checked_add(count.checked_mul(8)?)?;
    if !line.get(end..)?.trim().is_empty() {
        return None;
    }
    let mut fields = vec!["M", "ISO", line.get(6..9)?.trim()];
    for i in 0..count {
        let start = 9 + i * 8;
        fields.push(line.get(start..start + 4)?.trim());
        fields.push(line.get(start + 4..start + 8)?.trim());
    }
    Some(fields)
}

fn parse_rgroup_properties(
    fields: &[&str],
    line_number: usize,
    atom_count: usize,
    updates: &mut PropertyUpdates,
) -> Result<(), MolParseError> {
    for pair in property_pairs(fields, line_number, "RGP")? {
        let atom = property_atom(pair[0], line_number, "RGP", atom_count)?;
        let label = pair[1]
            .parse::<u16>()
            .ok()
            .and_then(RGroupLabel::numbered)
            .ok_or_else(|| MolParseError::InvalidPropertyLine {
                line: line_number,
                detail: format!("M RGP number '{}' must be in 1..=9999", pair[1]),
            })?;
        updates.r_groups.push((atom, label));
    }
    Ok(())
}

fn parse_property_block(
    lines: &mut NumberedLines<'_>,
    atom_count: usize,
) -> Result<PropertyUpdates, MolParseError> {
    let mut updates = PropertyUpdates::default();
    for (index, line) in lines.by_ref() {
        let line_number = index + 1;
        let fields: Vec<&str> = line.split_whitespace().collect();
        match fields.get(0..2) {
            Some(["M", "CHG"]) => {
                parse_charge_properties(&fields, line_number, atom_count, &mut updates)?;
                updates.charges_explicit = true;
            }
            Some(["M", "ISO"]) => {
                let fixed = fixed_isotope_fields(line);
                parse_isotope_properties(
                    fixed.as_deref().unwrap_or(&fields),
                    line_number,
                    atom_count,
                    &mut updates,
                )?;
                updates.isotopes_explicit = true;
            }
            Some(["M", "RGP"]) => {
                parse_rgroup_properties(&fields, line_number, atom_count, &mut updates)?
            }
            Some(["M", "RAD"]) => {
                for pair in property_pairs(&fields, line_number, "RAD")? {
                    let atom = property_atom(pair[0], line_number, "RAD", atom_count)?;
                    match pair[1] {
                        "1" => updates.radicals.push((atom, 1)),
                        "2" => updates.radicals.push((atom, 2)),
                        "3" => updates.radicals.push((atom, 3)),
                        _ => {}
                    }
                }
            }
            _ => {}
        }
        if line.trim_start().starts_with("M  END") {
            break;
        }
    }
    Ok(updates)
}

pub(crate) fn ctfile_default_valence(element: Element, bond_sum: u8) -> Option<u8> {
    let allowed: &[u8] = match element {
        Element::NA | Element::K => &[1],
        Element::MG | Element::CA => &[2],
        Element::AL | Element::GA | Element::IN => &[3],
        Element::SE | Element::TE | Element::PO => &[2, 4, 6],
        Element::SN | Element::PB => &[2, 4],
        Element::AS | Element::SB | Element::BI => &[3, 5],
        Element::SI | Element::GE => &[4],
        _ => &[],
    };
    allowed.iter().copied().find(|&valence| valence >= bond_sum)
}

fn apply_atom_updates(
    mol: &mut Molecule,
    valences: Vec<(AtomIdx, u8)>,
    default_valences: Vec<AtomIdx>,
    updates: PropertyUpdates,
) {
    flag_aromatic_bond_atoms(mol);
    // CTfile property records replace the entire corresponding atom-block
    // channel, not just the listed atoms. Reset once, then apply all lines.
    // Keep charge and isotope presence independent; absent channels retain
    // their legacy atom-block values.
    if updates.charges_explicit || updates.isotopes_explicit {
        for index in 0..mol.atom_count() {
            let atom = AtomIdx(index as u32);
            if updates.charges_explicit {
                mol.set_charge(atom, 0);
            }
            if updates.isotopes_explicit {
                mol.set_isotope(atom, None);
            }
        }
    }
    for (atom, charge) in updates.charges {
        mol.set_charge(atom, charge);
    }
    for (atom, isotope) in updates.isotopes {
        mol.set_isotope(atom, Some(isotope));
    }
    for (atom, valence) in valences {
        let aromatic = mol
            .neighbors(atom)
            .any(|(_, bond)| mol.bond(bond).order == BondOrder::Aromatic);
        let bonds = chematic_core::valence::bond_order_sum(mol, atom);
        if !aromatic && valence >= bonds {
            mol.set_hydrogen_count(atom, Some(valence - bonds));
        }
    }
    // A CTfile valence code of zero requests the element's default valence.
    // These non-organic-subset elements do not receive implicit H from the
    // SMILES valence model, so materialize the CTfile-inferred count here.
    for atom in default_valences {
        if mol.atom(atom).charge != 0 {
            continue;
        }
        let aromatic = mol
            .neighbors(atom)
            .any(|(_, bond)| mol.bond(bond).order == BondOrder::Aromatic);
        if aromatic {
            continue;
        }
        let bonds = chematic_core::valence::bond_order_sum(mol, atom);
        let Some(valence) = ctfile_default_valence(mol.atom(atom).element, bonds) else {
            continue;
        };
        mol.set_hydrogen_count(atom, Some(valence - bonds));
    }
    for (atom, label) in updates.r_groups {
        mol.set_r_group(atom, label);
    }
    // After explicit valences, which already fix the hydrogen count.
    for (atom, code) in updates.radicals {
        if code == 1 {
            continue;
        }
        let unpaired = code - 1;
        crate::mol3000::apply_radical_hydrogens(mol, atom, unpaired);
    }
}

fn graph_only_report(mol: Molecule, metadata: MolMetadata) -> MolReadReport {
    MolReadReport {
        mol,
        metadata,
        coords: Vec::new(),
        stereo_diagnostics: Vec::new(),
        ez_diagnostics: Vec::new(),
        conformer: None,
        coordinate_dimension: CoordinateDimension::Unknown,
        geometry_rank: GeometryRank::Indeterminate,
        stereo3d_diagnostics: Vec::new(),
        square_planar_diagnostics: Vec::new(),
    }
}

fn geometry_diagnostics(
    mol: &mut Molecule,
    coords: &[(f64, f64)],
    raw_z: &[f64],
    coordinate_dimension: CoordinateDimension,
) -> (
    Option<Coords3D>,
    GeometryRank,
    Vec<Stereo3DDiagnostic>,
    Vec<SquarePlanarPerceptionDiagnostic>,
) {
    let points = coords
        .iter()
        .zip(raw_z)
        .map(|(&(x, y), &z)| Point3::new(x, y, z))
        .collect::<Vec<_>>();
    let geometry_rank = classify_geometry_rank(&points);
    let conformer = match geometry_rank {
        GeometryRank::Coplanar | GeometryRank::ThreeD => Some(Coords3D { points }),
        GeometryRank::FlatZero | GeometryRank::Indeterminate => None,
    };
    let mut diagnostics = match (coordinate_dimension, geometry_rank) {
        (CoordinateDimension::TwoD, GeometryRank::Coplanar | GeometryRank::ThreeD) => {
            vec![Stereo3DDiagnostic::DeclaredTwoDButNonzeroZ {
                observed: geometry_rank,
            }]
        }
        (CoordinateDimension::ThreeD, GeometryRank::FlatZero | GeometryRank::Coplanar) => {
            vec![Stereo3DDiagnostic::DeclaredThreeDButFlat {
                observed: geometry_rank,
            }]
        }
        _ => Vec::new(),
    };
    let square_planar = conformer.as_ref().map_or_else(Vec::new, |coords| {
        let perceived = perceive_square_planar_from_3d(mol, coords);
        let conflicts = wedge_vs_3d_conflicts(mol, coords);
        if geometry_rank == GeometryRank::ThreeD
            && coordinate_dimension != CoordinateDimension::TwoD
        {
            correct_conflicting_wedges_from_3d(mol, &conflicts);
            perceive_tetrahedral_from_3d(mol, coords);
            super::correct_ring_alkene_directions_from_3d(mol, coords);
        }
        diagnostics.extend(conflicts);
        perceived
    });
    (conformer, geometry_rank, diagnostics, square_planar)
}

/// Open Babel's 0D parity numbers non-hydrogen neighbors by atom-block index,
/// with explicit or implicit hydrogen after them. Interpret it only for an
/// all-zero coordinate block:
/// Open Babel labels its 0D output as `2D` in the header, so the header alone
/// cannot decide this. Existing wedge perception keeps precedence.
fn apply_0d_atom_parities(mol: &mut Molecule, parities: &[(AtomIdx, u8)]) {
    for &(center, parity) in parities {
        if mol.atom(center).chirality != Chirality::None
            || has_duplicate_terminal_substituents(mol, center)
        {
            continue;
        }
        let mut order: Vec<u32> = mol.neighbors(center).map(|(atom, _)| atom.0).collect();
        order.sort_by_key(|&index| (mol.atom(AtomIdx(index)).element == Element::H, index));
        // Three-neighbor sulfur can use its lone pair as the fourth
        // tetrahedral direction; its stereo order keeps three entries.
        if order.len() == 3 {
            if chematic_core::implicit_hcount(mol, center) == 1 {
                order.push(STEREO_H_SENTINEL);
            } else if mol.atom(center).element != Element::S {
                continue;
            }
        } else if order.len() != 4 {
            continue;
        }
        mol.set_stereo_neighbor_order(center, order);
        mol.set_chirality(
            center,
            if parity == 1 {
                Chirality::Clockwise
            } else {
                Chirality::CounterClockwise
            },
        );
    }
}

/// Two chemically identical terminal groups make tetrahedral parity
/// meaningless. This local rejection is safe even in bridged systems, where
/// whole-molecule symmetry classifiers can reject valid stereocenters.
fn has_duplicate_terminal_substituents(mol: &Molecule, center: AtomIdx) -> bool {
    let terminal: Vec<(AtomIdx, BondIdx)> = mol
        .neighbors(center)
        .filter(|&(atom, _)| mol.neighbors(atom).count() == 1)
        .collect();
    for (i, &(left, left_bond)) in terminal.iter().enumerate() {
        for &(right, right_bond) in terminal.iter().skip(i + 1) {
            let a = mol.atom(left);
            let b = mol.atom(right);
            let ordinary_order = |bond: BondIdx| match mol.bond(bond).order {
                BondOrder::Up | BondOrder::Down => BondOrder::Single,
                order => order,
            };
            if a.element == b.element
                && a.isotope == b.isotope
                && a.charge == b.charge
                && a.aromatic == b.aromatic
                && a.wildcard == b.wildcard
                && chematic_core::implicit_hcount(mol, left)
                    == chematic_core::implicit_hcount(mol, right)
                && ordinary_order(left_bond) == ordinary_order(right_bond)
            {
                return true;
            }
        }
    }
    false
}

/// Open Babel's 0D MOL extension marks substituent orientation at each end of
/// a double bond. SMILES directions follow bond atom order. Two markers beside
/// the same double bond therefore need opposite orientation conversions. A
/// shared marker in a conjugated system links those conversions together.
fn apply_0d_alkene_directions(mol: &mut Molecule) {
    if !mol
        .bonds()
        .any(|(_, bond)| matches!(bond.order, BondOrder::Up | BondOrder::Down))
    {
        return;
    }
    let aromaticity = chematic_perception::assign_aromaticity(mol);
    let mut links: Vec<Vec<(usize, bool)>> = vec![Vec::new(); mol.bond_count()];
    for (double_idx, double) in mol.bonds() {
        if double.order != BondOrder::Double || aromaticity.is_bond_aromatic(double_idx) {
            continue;
        }
        let markers = |atom| {
            mol.neighbors(atom)
                .filter_map(|(_, idx)| {
                    matches!(mol.bond(idx).order, BondOrder::Up | BondOrder::Down).then_some(idx)
                })
                .collect::<Vec<_>>()
        };
        let left_markers = markers(double.atom1);
        let right_markers = markers(double.atom2);
        for &left in &left_markers {
            for &right in &right_markers {
                let left_reversed = mol.bond(left).atom1 == double.atom1;
                let right_reversed = mol.bond(right).atom1 == double.atom2;
                let opposite = left_reversed ^ right_reversed;
                links[left.0 as usize].push((right.0 as usize, opposite));
                links[right.0 as usize].push((left.0 as usize, opposite));
            }
        }
    }
    let mut graph_flip = vec![None; mol.bond_count()];
    let mut visited = vec![false; mol.bond_count()];
    for root in 0..links.len() {
        if links[root].is_empty() || visited[root] {
            continue;
        }
        let mut stack = vec![root];
        let mut component = Vec::new();
        let mut conflict = false;
        visited[root] = true;
        graph_flip[root] = Some(false);
        while let Some(from) = stack.pop() {
            component.push(from);
            let from_flip = graph_flip[from].expect("linked marker has an orientation");
            for &(to, opposite) in &links[from] {
                let expected = from_flip ^ opposite;
                if !visited[to] {
                    visited[to] = true;
                    graph_flip[to] = Some(expected);
                    stack.push(to);
                } else if graph_flip[to] != Some(expected) {
                    conflict = true;
                }
            }
        }
        if conflict {
            for idx in component {
                graph_flip[idx] = None;
            }
        }
    }
    let flip: Vec<BondIdx> = mol
        .bonds()
        .filter_map(|(idx, bond)| {
            if !matches!(bond.order, BondOrder::Up | BondOrder::Down) {
                return None;
            }
            let has_alkene = |atom| {
                mol.neighbors(atom).any(|(other, adjacent)| {
                    mol.bond(adjacent).order == BondOrder::Double
                        && !aromaticity.is_bond_aromatic(adjacent)
                        && mol
                            .neighbors(other)
                            .any(|(substituent, _)| substituent != atom)
                })
            };
            graph_flip[idx.0 as usize]
                .unwrap_or_else(|| has_alkene(bond.atom1) && !has_alkene(bond.atom2))
                .then_some(idx)
        })
        .collect();
    for idx in flip {
        let reversed = match mol.bond(idx).order {
            BondOrder::Up => BondOrder::Down,
            BondOrder::Down => BondOrder::Up,
            _ => unreachable!("collected directional bonds only"),
        };
        mol.set_bond_order(idx, reversed);
    }
}

fn diagnostic_report(
    mut mol: Molecule,
    metadata: MolMetadata,
    coords: Vec<(f64, f64)>,
    raw_z: Vec<f64>,
    coordinate_dimension: CoordinateDimension,
    unspecified_ez: &std::collections::HashSet<BondIdx>,
    parities: &[(AtomIdx, u8)],
) -> MolReadReport {
    let stereo_diagnostics =
        crate::ctab_atropisomer::apply_ctab_wedge_stereo(&mut mol, &coords, &raw_z);
    let mut ez_diagnostics = super::apply_ctab_ez_directions(
        &mut mol,
        &coords,
        &raw_z,
        coordinate_dimension,
        unspecified_ez,
    );
    let chirality = |mol: &Molecule| mol.atoms().map(|(_, a)| a.chirality).collect::<Vec<_>>();
    let before_3d = chirality(&mol);
    let (conformer, geometry_rank, stereo3d_diagnostics, square_planar_diagnostics) =
        geometry_diagnostics(&mut mol, &coords, &raw_z, coordinate_dimension);
    // 3D tetrahedral perception can distinguish the two ligands of an
    // alkene that looked identical to the initial topology-only pass. Retry
    // only when the first pass produced no directions at all, so no existing
    // carrier or explicit unspecified-geometry marker can be overwritten.
    // With every tag unchanged, a second pass would repeat the first.
    if chirality(&mol) != before_3d
        && let Some(retried) = super::retry_ctab_ez_after_3d(
            &mut mol,
            &coords,
            &raw_z,
            coordinate_dimension,
            geometry_rank,
            unspecified_ez,
        )
    {
        ez_diagnostics = retried;
    }
    if geometry_rank == GeometryRank::FlatZero
        && coords.iter().all(|&(x, y)| x == 0.0 && y == 0.0)
        && raw_z.iter().all(|&z| z == 0.0)
    {
        apply_0d_atom_parities(&mut mol, parities);
        apply_0d_alkene_directions(&mut mol);
    }
    MolReadReport {
        mol,
        metadata,
        coords,
        stereo_diagnostics,
        ez_diagnostics,
        conformer,
        coordinate_dimension,
        geometry_rank,
        stereo3d_diagnostics,
        square_planar_diagnostics,
    }
}

/// Source-order V2000 graph before stereo perception or default valence
/// expansion. Use only for drawing-based conversion. The graph alone omits
/// radical multiplicities and does not express perceived stereochemistry.
pub struct MolDrawing {
    /// Original wedge directions, formal charges and explicit valence overrides.
    pub mol: Molecule,
    /// Source coordinates in atom order.
    pub positions: Vec<[f64; 3]>,
    /// CTfile radical codes per atom (0 absent, 1 singlet, 2 doublet, 3 triplet).
    pub radicals: Vec<u8>,
}

/// Parse a V2000 or V3000 drawing for coordinate-based InChI generation. Missing
/// hydrogen counts are left for the downstream valence model. The original
/// bond directions are retained, with no conversion to SMILES directions.
/// Atom parity alone is not interpreted.
pub fn parse_mol_drawing(input: &str) -> Result<MolDrawing, MolParseError> {
    if input
        .lines()
        .nth(3)
        .is_some_and(|counts| counts.trim_end().ends_with("V3000"))
    {
        return crate::mol3000::parse_v3000_drawing(input);
    }
    let coords = super::coordinates::source_coordinates(input)?;
    let mut lines = input.lines().enumerate();
    parse_header(&mut lines)?;
    let (n, m) = parse_counts(&mut lines)?;
    let mut radicals = vec![0; n];
    let mut extended = Vec::new();
    for (i, (_, row)) in lines.clone().take(n).enumerate() {
        if row.get(36..39).map(str::trim) == Some("4") {
            radicals[i] = 2;
        }
        // Some legacy drawings use a literal valence above the sentinel 15.
        if let Some(v) = row
            .get(48..51)
            .and_then(parse_unsigned_ascii)
            .filter(|&v| v > 15)
        {
            extended.push((
                AtomIdx(i as u32),
                u8::try_from(v).map_err(|_| MolParseError::InvalidAtomLine {
                    line: i + 5,
                    detail: "valence out of range".into(),
                })?,
            ));
        }
    }
    let mut atoms = parse_atom_block(&mut lines, n, m, false)?;
    atoms.valences.extend(extended);
    parse_bond_block(&mut lines, &mut atoms.builder, m)?;
    let mut updates = parse_property_block(&mut lines, n)?;
    if updates.charges_explicit || !updates.radicals.is_empty() {
        radicals.fill(0);
    }
    for (idx, code) in updates.radicals.drain(..) {
        radicals[idx.0 as usize] = code;
    }
    let mut mol = atoms.builder.build();
    apply_atom_updates(&mut mol, atoms.valences, Vec::new(), updates);
    Ok(MolDrawing {
        mol,
        positions: coords.into_iter().map(|(x, y, z)| [x, y, z]).collect(),
        radicals,
    })
}

fn read_mol_internal(
    input: &str,
    include_diagnostics: bool,
) -> Result<MolReadReport, MolParseError> {
    let mut lines = input.lines().enumerate();
    let (metadata, coordinate_dimension) = parse_header(&mut lines)?;
    let (atom_count, bond_count) = parse_counts(&mut lines)?;
    let mut atoms = parse_atom_block(&mut lines, atom_count, bond_count, include_diagnostics)?;
    let mut unspecified_ez = parse_bond_block(&mut lines, &mut atoms.builder, bond_count)?;
    let properties = parse_property_block(&mut lines, atom_count)?;

    let mut mol = atoms.builder.build();
    apply_atom_updates(&mut mol, atoms.valences, atoms.default_valences, properties);
    mark_doubles_next_to_wavy_bonds(&mut mol, &mut unspecified_ez);
    if !include_diagnostics {
        return Ok(graph_only_report(mol, metadata));
    }
    Ok(diagnostic_report(
        mol,
        metadata,
        atoms.coords,
        atoms.raw_z,
        coordinate_dimension,
        &unspecified_ez,
        &atoms.parities,
    ))
}

/// Parse a MOL V2000 string into a `(Molecule, MolMetadata, coords)` triple.
///
/// Thin wrapper around [`read_mol_with_diagnostics`] that discards
/// `stereo_diagnostics` -- signature and behavior unchanged from before
/// stereo perception was wired in, except that a wedge/hash bond now
/// populates `Atom.chirality`/`Molecule::stereo_neighbor_order` where it
/// previously left them unset.
#[allow(clippy::type_complexity)]
pub fn parse_mol_with_coords(
    input: &str,
) -> Result<(Molecule, MolMetadata, Vec<(f64, f64)>), MolParseError> {
    read_mol_with_diagnostics(input).map(|r| (r.mol, r.metadata, r.coords))
}

/// Parse a MOL V2000 string into a `(Molecule, MolMetadata)` pair.
///
/// This is a convenience wrapper around [`parse_mol_with_coords`] that discards
/// the 2D coordinate data.
pub fn parse_mol(input: &str) -> Result<(Molecule, MolMetadata), MolParseError> {
    parse_mol_with_coords(input).map(|(mol, meta, _coords)| (mol, meta))
}

/// Parse all molecules from an SDF string, running stereo perception and
/// returning every rejected wedge/hash center per record.
///
/// Stops and returns an error on the first parse failure.
pub fn read_sdf_with_diagnostics(input: &str) -> Result<Vec<MolReadReport>, MolParseError> {
    let mut result = Vec::new();
    let mut remaining = input;
    loop {
        // A blank first line is a legal MOL name line (issue #171) -- do not
        // skip it. A genuinely empty gap between/after `$$$$` delimiters is
        // already handled below via `block.trim().is_empty()`.
        if remaining.is_empty() {
            break;
        }

        // Find the $$$$ delimiter (line-by-line to avoid false matches inside data).
        let mut byte_offset = 0usize;
        let (end_byte, after_delim) = loop {
            let rest = &remaining[byte_offset..];
            match rest.find('\n') {
                Some(nl) => {
                    let line = rest[..nl].trim_end_matches('\r');
                    if line == "$$$$" {
                        break (byte_offset, &remaining[byte_offset + nl + 1..]);
                    }
                    byte_offset += nl + 1;
                }
                None => {
                    if rest.trim_end_matches('\r') == "$$$$" {
                        break (byte_offset, "");
                    }
                    break (remaining.len(), "");
                }
            }
        };

        let block = &remaining[..end_byte];
        remaining = after_delim;
        if block.trim().is_empty() {
            continue;
        }

        result.push(read_mol_with_diagnostics(block)?);
    }
    Ok(result)
}

/// Parse all molecules from an SDF string, returning 2D coordinates.
///
/// Each entry contains the molecule, its metadata, and a `Vec<(x, y)>` of
/// 2D coordinates in atom-insertion order (the same order as `.atoms()`).
///
/// Thin wrapper around [`read_sdf_with_diagnostics`] that discards
/// `stereo_diagnostics`. Stops and returns an error on the first parse failure.
#[allow(clippy::type_complexity)]
pub fn parse_sdf_with_coords(
    input: &str,
) -> Result<Vec<(Molecule, MolMetadata, Vec<(f64, f64)>)>, MolParseError> {
    Ok(read_sdf_with_diagnostics(input)?
        .into_iter()
        .map(|r| (r.mol, r.metadata, r.coords))
        .collect())
}

#[cfg(test)]
mod coverage_boundary_tests {
    use super::*;

    #[test]
    fn malformed_property_records_fail_with_specific_diagnostics() {
        let overflow = ["M", "CHG", "18446744073709551615"];
        let error = property_pairs(&overflow, 7, "CHG")
            .err()
            .expect("overflowing property count must fail");
        assert!(matches!(
            error,
            MolParseError::InvalidPropertyLine { line: 7, .. }
        ));

        let mut updates = PropertyUpdates::default();
        for fields in [
            vec!["M", "ISO", "1", "1", "0"],
            vec!["M", "ISO", "1", "1", "not-a-mass"],
        ] {
            assert!(matches!(
                parse_isotope_properties(&fields, 9, 1, &mut updates),
                Err(MolParseError::InvalidPropertyLine { line: 9, .. })
            ));
        }
        assert!(fixed_isotope_fields("M  CHG  1   1  -1").is_none());
        assert!(fixed_isotope_fields("M  ISO  1   1  13 trailing").is_none());
    }

    #[test]
    fn bond_parser_covers_unknown_orders_and_duplicate_bonds() {
        let mut builder = MoleculeBuilder::new();
        builder.add_atom(Atom::new(Element::C));
        builder.add_atom(Atom::new(Element::N));

        let (bond, unspecified) = parse_bond_line(&mut builder, "  1  2 10  0", 5, 0)
            .expect("unknown V2000 bond types retain the historical single-bond fallback");
        assert_eq!(builder.build().bond(bond).order, BondOrder::Single);
        assert!(!unspecified);

        let mut duplicate = MoleculeBuilder::new();
        duplicate.add_atom(Atom::new(Element::C));
        duplicate.add_atom(Atom::new(Element::N));
        parse_bond_line(&mut duplicate, "  1  2  1  0", 5, 0).unwrap();
        assert!(matches!(
            parse_bond_line(&mut duplicate, "  1  2  1  0", 6, 1),
            Err(MolParseError::InvalidBondLine { line: 6, .. })
        ));
    }

    #[test]
    fn sdf_reader_accepts_final_delimiter_without_newline_and_skips_empty_records() {
        let empty = read_sdf_with_diagnostics("$$$$").unwrap();
        assert!(empty.is_empty());

        let mol = "ethane\n  chematic  2D\n\n  2  1  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n  1  2  1  0\nM  END\n$$$$";
        let reports = read_sdf_with_diagnostics(mol).unwrap();
        assert_eq!(reports.len(), 1);
        assert_eq!(reports[0].mol.atom_count(), 2);
    }
}

#[cfg(test)]
mod drawing_tests {
    use super::*;

    const CARBON: &str = "\n  test\n\n  1  0  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0\n";

    #[test]
    fn drawing_preserves_multiplicity_separately_from_hydrogens() {
        for code in 1..=3 {
            let block = format!("{CARBON}M  RAD  1   1   {code}\nM  END\n");
            let drawing = parse_mol_drawing(&block).unwrap();
            assert_eq!(drawing.radicals, [code]);
            assert_eq!(drawing.mol.atom(AtomIdx(0)).hydrogen_count, None);
            let (graph, _) = parse_mol(&block).unwrap();
            assert_eq!(graph.implicit_hydrogen_count(AtomIdx(0)), 5 - code);
        }
    }

    #[test]
    fn drawing_keeps_inline_doublet_and_rejects_missing_coordinates() {
        let block = CARBON.replace("C   0  0", "C   0  4");
        assert_eq!(parse_mol_drawing(&block).unwrap().radicals, [2]);
        assert!(parse_mol_drawing(&block.replace("0.0000", "      ")).is_err());
    }

    #[cfg(feature = "native-inchi")]
    #[test]
    fn iodic_acid_preserves_mobile_hydrogen() {
        use chematic_inchi::native::standard_inchi_from_drawing;
        let block = "\n  test\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 I   0  0\n    1.0000    0.0000    0.0000 O   0  0\n    0.0000    1.0000    0.0000 O   0  0\n   -1.0000    0.0000    0.0000 O   0  0\n  1  2  1  0\n  1  3  2  0\n  1  4  2  0\nM  END\n";
        let d = parse_mol_drawing(block).unwrap();
        let generate = |p: &[[f64; 3]], r: &[u8]| standard_inchi_from_drawing(&d.mol, p, r);
        assert_eq!(
            generate(&d.positions, &d.radicals).unwrap(),
            "InChI=1S/HIO3/c2-1(3)4/h(H,2,3,4)"
        );
        assert!(generate(&d.positions[..3], &d.radicals).is_err());
        assert!(generate(&d.positions, &[0; 3]).is_err());
        assert!(generate(&d.positions, &[4; 4]).is_err());
        assert!(generate(&[[f64::NAN; 3]; 4], &d.radicals).is_err());
    }

    #[cfg(feature = "native-inchi")]
    #[test]
    fn reversing_a_wedge_inverts_the_drawing() {
        use chematic_inchi::native::standard_inchi_from_drawing;
        let input = "\n  test\n\n  4  3  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 C   0  0\n    1.0000    0.0000    0.0000 F   0  0\n   -0.5000    0.8660    0.0000 Cl  0  0\n   -0.5000   -0.8660    0.0000 Br  0  0\n  1  2  1  1\n  1  3  1  0\n  1  4  1  0\nM  END\n";
        let generate = |block: &str| {
            let d = parse_mol_drawing(block).unwrap();
            standard_inchi_from_drawing(&d.mol, &d.positions, &d.radicals).unwrap()
        };
        let up = generate(input);
        let down = generate(&input.replace("  1  2  1  1", "  1  2  1  6"));
        assert!(up.contains("/t") && down.contains("/t"));
        assert_ne!(up, down);
        assert_eq!(up.split("/m").next(), down.split("/m").next());
    }
}
