//! InChI string parser — reconstruct Molecule from InChI representation.

use crate::restore::{MobileGroup, Restored, Skeleton, restore};
use chematic_core::{Atom, AtomIdx, BondOrder, Chirality, Element, Molecule, MoleculeBuilder};
use std::collections::HashMap;

/// Error type for InChI parsing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InchiParseError {
    ResourceLimit {
        resource: &'static str,
        actual: usize,
        limit: usize,
    },
    /// Invalid InChI format or prefix.
    InvalidFormat,
    /// Failed to parse formula layer.
    InvalidFormula,
    /// Failed to parse connectivity layer.
    InvalidConnectivity,
    /// Failed to parse hydrogen layer.
    InvalidHydrogen,
    /// Unsupported or unrecognised InChI feature.
    Unsupported(String),
}

impl core::fmt::Display for InchiParseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::ResourceLimit {
                resource,
                actual,
                limit,
            } => write!(f, "InChI {resource} limit exceeded: {actual} > {limit}"),
            Self::InvalidFormat => write!(f, "invalid InChI format"),
            Self::InvalidFormula => write!(f, "invalid formula layer"),
            Self::InvalidConnectivity => write!(f, "invalid connectivity layer"),
            Self::InvalidHydrogen => write!(f, "invalid hydrogen layer"),
            Self::Unsupported(msg) => write!(f, "unsupported InChI feature: {msg}"),
        }
    }
}

impl std::error::Error for InchiParseError {}

/// Resource limits for the pure-Rust InChI parser.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InchiParseLimits {
    pub max_input_bytes: usize,
    pub max_atoms: usize,
}

impl Default for InchiParseLimits {
    fn default() -> Self {
        Self {
            max_input_bytes: 16 << 20,
            max_atoms: 100_000,
        }
    }
}

/// Parse an InChI string into a Molecule without the IUPAC library.
///
/// InChI gives the skeleton, hydrogen counts and each component's total
/// charge, but no bond orders or charge positions. These are restored by a
/// search for a structure in which every main-group atom has an allowed
/// valence, placing mobile hydrogens (`(H,3,4)`), `/p` protons and charges
/// on the way, then `/i` isotopes and `/t` `/b` `/m` stereo. The result
/// writes back to the same InChI (all 9,990 ChEMBL and NCI InChIs tested);
/// it may be another tautomer or resonance form of it than the one RDKit's
/// `MolFromInchi` returns. `rdkit_mol_from_inchi` (feature
/// `native-inchi`) reproduces RDKit exactly.
///
/// Input that fits no structure is refused. The fixed-H (`/f`) and
/// reconnected (`/r`) layers are ignored.
///
/// # Example
/// ```ignore
/// use chematic_inchi::parse_inchi;
///
/// let mol = parse_inchi("InChI=1S/C2H6/c1-2/h1-2H3").expect("ethane");
/// assert_eq!(mol.atom_count(), 2);
/// ```
pub fn parse_inchi(inchi_str: &str) -> Result<Molecule, InchiParseError> {
    parse_inchi_with_limits(inchi_str, &InchiParseLimits::default())
}

/// Parse an InChI string while enforcing input and molecular atom limits.
pub fn parse_inchi_with_limits(
    inchi_str: &str,
    limits: &InchiParseLimits,
) -> Result<Molecule, InchiParseError> {
    if inchi_str.len() > limits.max_input_bytes {
        return Err(InchiParseError::ResourceLimit {
            resource: "input bytes",
            actual: inchi_str.len(),
            limit: limits.max_input_bytes,
        });
    }
    // Remove "InChI=1S/" prefix
    let content = match inchi_str.find('/') {
        Some(pos) => &inchi_str[pos + 1..],
        None => return Err(InchiParseError::InvalidFormat),
    };
    let parts: Vec<&str> = content.split('/').collect();
    let components = parse_formula(parts[0], limits)?;
    let layers = Layers::collect(&parts[1..], components.len());
    let mut skeletons = build_skeletons(&components, &layers)?;
    let protons = parse_component_charge(layers.main.get(&'p').copied().unwrap_or(""))?;
    let restored = restore_components(&mut skeletons, protons)?;
    let (mut mol, atom_idx_map, offsets) = build_molecule(&components, &skeletons, &restored)?;
    mol = apply_isotope_layer(mol, &layers, &atom_idx_map, &offsets)?;
    mol = add_stereo_hydrogens(mol, &layers, &atom_idx_map, &offsets)?;
    apply_stereo_layers(&mut mol, &layers, &atom_idx_map, &offsets)?;
    Ok(mol)
}

/// The layers after the formula, by prefix: the main layers, and the
/// isotopic layer's own sublayers. The fixed-H (/f) and reconnected (/r)
/// layers are not read.
struct Layers<'a> {
    main: HashMap<char, &'a str>,
    isotopic: HashMap<char, &'a str>,
    components: usize,
}

impl<'a> Layers<'a> {
    fn collect(parts: &[&'a str], components: usize) -> Self {
        let mut main = HashMap::new();
        let mut isotopic = HashMap::new();
        let mut in_isotopic = false;
        for part in parts {
            let mut chars = part.chars();
            let Some(prefix) = chars.next() else {
                continue;
            };
            let rest = chars.as_str();
            match prefix {
                'f' | 'r' => break,
                'i' => in_isotopic = true,
                _ => {}
            }
            let map = if in_isotopic {
                &mut isotopic
            } else {
                &mut main
            };
            map.entry(prefix).or_insert(rest);
        }
        Self {
            main,
            isotopic,
            components,
        }
    }

    /// One piece per component of a main (or isotopic) layer.
    fn pieces(&self, isotopic: bool, key: char) -> Result<Vec<String>, InchiParseError> {
        let map = if isotopic { &self.isotopic } else { &self.main };
        split_components(map.get(&key).copied().unwrap_or(""), self.components)
    }

    /// Stereo layers come from the main layer, or from the isotopic layer
    /// when only isotopes make the stereo (`/i2D/t2-`).
    fn stereo_is_isotopic(&self) -> bool {
        !self.main.contains_key(&'t') && !self.main.contains_key(&'b')
    }
}

fn build_skeletons(
    components: &[Vec<Element>],
    layers: &Layers<'_>,
) -> Result<Vec<Skeleton>, InchiParseError> {
    let connections = layers.pieces(false, 'c')?;
    let hydrogens = layers.pieces(false, 'h')?;
    let charges = layers.pieces(false, 'q')?;
    let mut skeletons = Vec::with_capacity(components.len());
    for (k, elements) in components.iter().enumerate() {
        let count = elements.len();
        let (fixed, mobile) = parse_hydrogen_layer(&hydrogens[k], count)?;
        skeletons.push(Skeleton {
            atomic_numbers: elements.iter().map(|e| e.atomic_number()).collect(),
            hydrogens: fixed,
            bonds: parse_connectivity(&connections[k], count)?,
            mobile,
            charge: parse_component_charge(&charges[k])?,
            stereo_doubles: Vec::new(),
            fixed_onium: Vec::new(),
        });
    }
    let stereo = layers.pieces(layers.stereo_is_isotopic(), 'b')?;
    for (sk, piece) in skeletons.iter_mut().zip(&stereo) {
        for (a, b) in parse_ez_stereo_layer(piece)?.into_keys() {
            // InChI numbers from 1; the layer lists the lower atom first.
            let key = (a.wrapping_sub(1), b.wrapping_sub(1));
            if let Some(bond) = sk.bonds.iter().position(|&bond| bond == key) {
                sk.stereo_doubles.push(bond);
            }
        }
        sk.stereo_doubles.sort_unstable();
    }
    Ok(skeletons)
}

/// The molecule, its InChI-number to atom map, and each component's first
/// InChI number minus one.
type BuiltMolecule = (Molecule, HashMap<usize, AtomIdx>, Vec<usize>);

/// Build the molecule; InChI atom numbers restart in each component, so
/// global number = component offset + local number.
fn build_molecule(
    components: &[Vec<Element>],
    skeletons: &[Skeleton],
    restored: &[Restored],
) -> Result<BuiltMolecule, InchiParseError> {
    let mut builder = MoleculeBuilder::new();
    let mut atom_idx_map: HashMap<usize, AtomIdx> = HashMap::new();
    let mut offsets = Vec::with_capacity(components.len());
    let mut offset = 0usize;
    for (elements, (sk, r)) in components.iter().zip(skeletons.iter().zip(restored)) {
        offsets.push(offset);
        for (i, &element) in elements.iter().enumerate() {
            let mut atom = Atom::new(element);
            atom.charge = i8::try_from(r.charges[i])
                .map_err(|_| InchiParseError::Unsupported("charge out of range".to_string()))?;
            atom.hydrogen_count =
                Some(u8::try_from(r.hydrogens[i]).map_err(|_| InchiParseError::InvalidHydrogen)?);
            let idx = builder.add_atom(atom);
            atom_idx_map.insert(offset + i + 1, idx);
        }
        for (&(a, b), &order) in sk.bonds.iter().zip(&r.orders) {
            let order = match order {
                1 => BondOrder::Single,
                2 => BondOrder::Double,
                _ => BondOrder::Triple,
            };
            let atom = |x: usize| AtomIdx((offset + x) as u32);
            builder
                .add_bond(atom(a), atom(b), order)
                .map_err(|_| InchiParseError::InvalidConnectivity)?;
        }
        offset += elements.len();
    }
    Ok((builder.build(), atom_idx_map, offsets))
}

/// Isotope layer (/i...) and its mobile-hydrogen sublayer (/i.../h...).
fn apply_isotope_layer(
    mol: Molecule,
    layers: &Layers<'_>,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    offsets: &[usize],
) -> Result<Molecule, InchiParseError> {
    let mut isotopes: HashMap<usize, AtomIsotope> = HashMap::new();
    for (k, piece) in layers.pieces(true, 'i')?.iter().enumerate() {
        for (num, spec) in parse_isotope_layer(piece)? {
            isotopes.insert(offsets[k] + num, spec);
        }
    }
    let mobile_isotopic_h = match layers.isotopic.get(&'h') {
        Some(h) => parse_isotopic_hydrogens(h)?,
        None => [0; 3],
    };
    if isotopes.is_empty() && mobile_isotopic_h == [0; 3] {
        return Ok(mol);
    }
    apply_isotopes(mol, atom_idx_map, &isotopes, mobile_isotopic_h)
}

/// Write out the hydrogen that a double-bond parity refers to: an end of a
/// `/b` bond with no other neighbour (`[H]/N=C/C`).
fn add_stereo_hydrogens(
    mol: Molecule,
    layers: &Layers<'_>,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    offsets: &[usize],
) -> Result<Molecule, InchiParseError> {
    let mut ends: Vec<AtomIdx> = Vec::new();
    for (k, piece) in layers
        .pieces(layers.stereo_is_isotopic(), 'b')?
        .iter()
        .enumerate()
    {
        for (a, b) in parse_ez_stereo_layer(piece)?.into_keys() {
            let (Some(&a), Some(&b)) = (
                atom_idx_map.get(&(offsets[k] + a)),
                atom_idx_map.get(&(offsets[k] + b)),
            ) else {
                continue;
            };
            if !matches!(mol.bond_between(a, b), Some((_, x)) if x.order == BondOrder::Double) {
                continue;
            }
            for end in [a, b] {
                if mol.neighbors(end).count() == 1 && mol.atom(end).hydrogen_count.unwrap_or(0) > 0
                {
                    ends.push(end);
                }
            }
        }
    }
    if ends.is_empty() {
        return Ok(mol);
    }
    ends.sort_unstable_by_key(|a| a.0);
    ends.dedup();
    let mut atoms: Vec<Atom> = mol.atoms().map(|(_, atom)| atom.clone()).collect();
    for &end in &ends {
        let atom = &mut atoms[end.0 as usize];
        atom.hydrogen_count = atom.hydrogen_count.map(|h| h - 1);
    }
    let mut builder = MoleculeBuilder::new();
    for atom in atoms {
        builder.add_atom(atom);
    }
    for (_, bond) in mol.bonds() {
        builder.add_bond(bond.atom1, bond.atom2, bond.order).ok();
    }
    for end in ends {
        let h = builder.add_atom(Atom::new(Element::H));
        builder.add_bond(end, h, BondOrder::Single).ok();
    }
    Ok(builder.build())
}

/// Double-bond (/b) and tetrahedral (/t, /m) stereo layers.
fn apply_stereo_layers(
    mol: &mut Molecule,
    layers: &Layers<'_>,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    offsets: &[usize],
) -> Result<(), InchiParseError> {
    let isotopic = layers.stereo_is_isotopic();
    let mut ez_stereo: HashMap<(usize, usize), char> = HashMap::new();
    for (k, piece) in layers.pieces(isotopic, 'b')?.iter().enumerate() {
        for ((a, b), parity) in parse_ez_stereo_layer(piece)? {
            ez_stereo.insert((offsets[k] + a, offsets[k] + b), parity);
        }
    }
    let tetrahedral = layers.pieces(isotopic, 't')?;
    let map = if isotopic {
        &layers.isotopic
    } else {
        &layers.main
    };
    let inversions = parse_inversion_layer(map.get(&'m').copied().unwrap_or(""), &tetrahedral);
    let mut tet_stereo: HashMap<usize, (char, bool)> = HashMap::new();
    for (k, piece) in tetrahedral.iter().enumerate() {
        for (a, parity) in parse_tetrahedral_stereo_layer(piece)? {
            tet_stereo.insert(offsets[k] + a, (parity, inversions[k]));
        }
    }
    apply_ez_stereo(mol, atom_idx_map, &ez_stereo);
    apply_tetrahedral_stereo(mol, atom_idx_map, &tet_stereo);
    Ok(())
}

/// Read the `/m` layer: one character per component, `1` meaning its `/t`
/// parities are inverted, `0` that they are not and `.` that the component has
/// no inversion mark (`/m10`, `/m0.1`). Returns one flag per component.
fn parse_inversion_layer(m: &str, tetrahedral: &[String]) -> Vec<bool> {
    let marks = m.as_bytes();
    let mut last = false;
    (0..tetrahedral.len())
        .map(|k| match marks.get(k) {
            _ if tetrahedral[k].is_empty() => false,
            Some(b'0') | Some(b'1') => {
                last = marks[k] == b'1';
                last
            }
            Some(_) => false,
            None => last,
        })
        .collect()
}

/// Split a layer into one piece per component: `;` separates components and
/// `k*piece` repeats a piece for `k` identical components. Missing trailing
/// pieces are empty.
fn split_components(layer: &str, components: usize) -> Result<Vec<String>, InchiParseError> {
    let mut out: Vec<String> = Vec::new();
    if !layer.is_empty() {
        for piece in layer.split(';') {
            let digits = piece.bytes().take_while(u8::is_ascii_digit).count();
            match piece[digits..].strip_prefix('*') {
                Some(rest) if digits > 0 => {
                    let k: usize = piece[..digits]
                        .parse()
                        .map_err(|_| InchiParseError::InvalidFormat)?;
                    if out.len().saturating_add(k) > components {
                        return Err(InchiParseError::InvalidFormat);
                    }
                    out.extend(std::iter::repeat_n(rest.to_string(), k));
                }
                _ => out.push(piece.to_string()),
            }
        }
    }
    if out.len() > components {
        return Err(InchiParseError::InvalidFormat);
    }
    out.resize(components, String::new());
    Ok(out)
}

/// Parse the formula layer into the heavy atoms of each component, in InChI
/// atom-number order. `C2H6O.2Na` gives three components; hydrogens are
/// implicit except in hydrogen-only components (`H2`), which keep them.
fn parse_formula(
    formula: &str,
    limits: &InchiParseLimits,
) -> Result<Vec<Vec<Element>>, InchiParseError> {
    let too_many = |actual| InchiParseError::ResourceLimit {
        resource: "atoms",
        actual,
        limit: limits.max_atoms,
    };
    let mut components = Vec::new();
    let mut total = 0usize;
    for piece in formula.split('.') {
        let digits = piece.bytes().take_while(u8::is_ascii_digit).count();
        let copies: usize = if digits == 0 {
            1
        } else {
            piece[..digits]
                .parse()
                .map_err(|_| InchiParseError::InvalidFormula)?
        };
        let mut heavy = Vec::new();
        let mut hydrogens = 0usize;
        let bytes = piece.as_bytes();
        let mut i = digits;
        if i == bytes.len() {
            return Err(InchiParseError::InvalidFormula);
        }
        while i < bytes.len() {
            if !bytes[i].is_ascii_uppercase() {
                return Err(InchiParseError::InvalidFormula);
            }
            let start = i;
            i += 1;
            while i < bytes.len() && bytes[i].is_ascii_lowercase() {
                i += 1;
            }
            let element =
                Element::from_symbol(&piece[start..i]).ok_or(InchiParseError::InvalidFormula)?;
            let count_start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            let count: usize = if count_start == i {
                1
            } else {
                piece[count_start..i]
                    .parse()
                    .map_err(|_| InchiParseError::InvalidFormula)?
            };
            if element == Element::H {
                hydrogens = hydrogens.saturating_add(count);
                continue;
            }
            total = count
                .checked_mul(copies)
                .and_then(|c| total.checked_add(c))
                .ok_or_else(|| too_many(usize::MAX))?;
            if total > limits.max_atoms {
                return Err(too_many(total));
            }
            heavy.extend(std::iter::repeat_n(element, count));
        }
        if heavy.is_empty() {
            // Hydrogen-only component (H2, H): one hydrogen atom that the
            // hydrogen layer gives the others to.
            if hydrogens == 0 {
                return Err(InchiParseError::InvalidFormula);
            }
            total = total
                .checked_add(copies)
                .ok_or_else(|| too_many(usize::MAX))?;
            if total > limits.max_atoms {
                return Err(too_many(total));
            }
            heavy.push(Element::H);
        }
        components.extend(std::iter::repeat_n(heavy, copies));
    }
    Ok(components)
}

/// Parse one component's connection table (`1-2(3,4)5-1`) into bonds
/// between 0-based atom indices. A number bonds to the previous atom, `(`
/// opens branches from the current atom, `,` starts a sibling branch and
/// `)` returns to the branch's origin.
fn parse_connectivity(conn: &str, atoms: usize) -> Result<Vec<(usize, usize)>, InchiParseError> {
    let bad = || InchiParseError::InvalidConnectivity;
    let bytes = conn.as_bytes();
    let mut bonds: Vec<(usize, usize)> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut current: Option<usize> = None;
    let mut from: Option<usize> = None;
    // A `-`, `(` or `,` still waiting for its atom number.
    let mut dangling = false;
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'0'..=b'9' => {
                let start = i;
                while i < bytes.len() && bytes[i].is_ascii_digit() {
                    i += 1;
                }
                let num: usize = conn[start..i].parse().map_err(|_| bad())?;
                if num == 0 || num > atoms {
                    return Err(bad());
                }
                let atom = num - 1;
                if let Some(prev) = from {
                    if prev == atom {
                        return Err(bad());
                    }
                    let key = (prev.min(atom), prev.max(atom));
                    if !bonds.contains(&key) {
                        bonds.push(key);
                    }
                }
                current = Some(atom);
                from = None;
                dangling = false;
                continue;
            }
            b'-' => {
                from = Some(current.ok_or_else(bad)?);
                dangling = true;
            }
            b'(' => {
                let origin = current.ok_or_else(bad)?;
                stack.push(origin);
                from = Some(origin);
                dangling = true;
            }
            b',' => {
                from = Some(*stack.last().ok_or_else(bad)?);
                dangling = true;
            }
            b')' => {
                let origin = stack.pop().ok_or_else(bad)?;
                current = Some(origin);
                from = Some(origin);
            }
            _ => return Err(bad()),
        }
        i += 1;
    }
    if !stack.is_empty() || dangling {
        return Err(bad());
    }
    Ok(bonds)
}

/// Parse one component's hydrogen layer into fixed hydrogen counts per atom
/// and mobile-hydrogen groups.
///
/// `1-5,7H,8H2` gives atoms 1..5 and 7 one hydrogen and atom 8 two;
/// `(H2,3,4)` shares two hydrogens between atoms 3 and 4; `(H-,5,6)` shares
/// one hydrogen and one negative charge.
fn parse_hydrogen_layer(
    h: &str,
    atoms: usize,
) -> Result<(Vec<u32>, Vec<MobileGroup>), InchiParseError> {
    let bad = || InchiParseError::InvalidHydrogen;
    let bytes = h.as_bytes();
    let read_num = |i: &mut usize| -> Option<usize> {
        let start = *i;
        while *i < bytes.len() && bytes[*i].is_ascii_digit() {
            *i += 1;
        }
        h[start..*i].parse().ok()
    };
    let atom_index = |num: usize| {
        if num == 0 || num > atoms {
            Err(bad())
        } else {
            Ok(num - 1)
        }
    };
    let mut fixed = vec![0u32; atoms];
    let mut mobile = Vec::new();
    let mut pending: Vec<usize> = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'0'..=b'9' => {
                let first = read_num(&mut i).ok_or_else(bad)?;
                let last = if bytes.get(i) == Some(&b'-') {
                    i += 1;
                    read_num(&mut i).ok_or_else(bad)?
                } else {
                    first
                };
                if last < first {
                    return Err(bad());
                }
                for num in first..=last {
                    pending.push(atom_index(num)?);
                }
            }
            b',' => i += 1,
            b'H' => {
                i += 1;
                let count = read_num(&mut i).unwrap_or(1);
                let count = u8::try_from(count).map_err(|_| bad())?;
                let count = u32::from(count);
                if pending.is_empty() {
                    return Err(bad());
                }
                for a in pending.drain(..) {
                    fixed[a] = count;
                }
            }
            b'(' => {
                if !pending.is_empty() || bytes.get(i + 1) != Some(&b'H') {
                    return Err(bad());
                }
                i += 2;
                let hydrogens = read_num(&mut i).unwrap_or(1) as u32;
                let negative = if bytes.get(i) == Some(&b'-') {
                    i += 1;
                    read_num(&mut i).unwrap_or(1) as u32
                } else {
                    0
                };
                let mut group = Vec::new();
                while bytes.get(i) == Some(&b',') {
                    i += 1;
                    group.push(atom_index(read_num(&mut i).ok_or_else(bad)?)?);
                }
                if bytes.get(i) != Some(&b')') || group.len() < 2 {
                    return Err(bad());
                }
                i += 1;
                mobile.push(MobileGroup {
                    hydrogens,
                    negative,
                    atoms: group,
                });
            }
            _ => return Err(bad()),
        }
    }
    if !pending.is_empty() {
        return Err(bad());
    }
    Ok((fixed, mobile))
}

/// Parse a component charge (`/q` piece) or the proton balance (`/p`):
/// empty, `+1`, `-2`.
fn parse_component_charge(q: &str) -> Result<i32, InchiParseError> {
    if q.is_empty() {
        return Ok(0);
    }
    if !q.starts_with(['+', '-']) {
        return Err(InchiParseError::Unsupported(
            "invalid charge layer".to_string(),
        ));
    }
    q.parse()
        .map_err(|_| InchiParseError::Unsupported("invalid charge layer".to_string()))
}

/// Largest `/p` proton balance applied; each proton scans the skeletons.
const MAX_PROTON_BALANCE: u32 = 4096;

/// Restore every component after applying the `/p` proton balance.
///
/// A removed proton comes from a mobile-hydrogen group when one has
/// hydrogens (leaving a mobile negative charge), else from the most acidic
/// heteroatom hydrogen (hydrogen halides, then O, S, Se, N). An added proton
/// cancels a mobile negative charge when there is one; otherwise it becomes
/// a mobile hydrogen over the component's heteroatoms, placed by the search
/// together with its positive charge.
fn restore_components(
    skeletons: &mut [Skeleton],
    protons: i32,
) -> Result<Vec<Restored>, InchiParseError> {
    let failed = || InchiParseError::Unsupported("could not restore bond orders".to_string());
    const ACIDITY: [u8; 8] = [9, 17, 35, 53, 8, 16, 34, 7];
    if protons.unsigned_abs() > MAX_PROTON_BALANCE {
        return Err(failed());
    }
    for _ in 0..protons.unsigned_abs() {
        let placed = if protons < 0 {
            remove_proton(skeletons, &ACIDITY)
        } else {
            add_proton(skeletons)
        };
        if !placed {
            return Err(failed());
        }
    }
    skeletons
        .iter()
        .map(|sk| restore(sk).ok_or_else(failed))
        .collect()
}

fn remove_proton(skeletons: &mut [Skeleton], acidity: &[u8]) -> bool {
    for sk in skeletons.iter_mut() {
        if let Some(g) = sk.mobile.iter_mut().find(|g| g.hydrogens > 0) {
            g.hydrogens -= 1;
            g.negative += 1;
            sk.charge -= 1;
            return true;
        }
    }
    // An atom already deprotonated here gives a second proton only when no
    // other site is left (two waters become two hydroxides, not H2O + O2-).
    for fresh_only in [true, false] {
        if remove_proton_from_site(skeletons, acidity, fresh_only) {
            return true;
        }
    }
    false
}

fn remove_proton_from_site(skeletons: &mut [Skeleton], acidity: &[u8], fresh_only: bool) -> bool {
    for &z in acidity {
        for sk in skeletons.iter_mut() {
            let site = (0..sk.atomic_numbers.len()).find(|&a| {
                sk.atomic_numbers[a] == z
                    && sk.hydrogens[a] > 0
                    && !(fresh_only && sk.mobile.iter().any(|g| g.negative > 0 && g.atoms == [a]))
            });
            if let Some(a) = site {
                // The deprotonated atom keeps the negative charge.
                sk.hydrogens[a] -= 1;
                sk.charge -= 1;
                sk.mobile.push(MobileGroup {
                    hydrogens: 0,
                    negative: 1,
                    atoms: vec![a],
                });
                return true;
            }
        }
    }
    false
}

fn add_proton(skeletons: &mut [Skeleton]) -> bool {
    for sk in skeletons.iter_mut() {
        if let Some(g) = sk.mobile.iter_mut().find(|g| g.negative > 0) {
            g.negative -= 1;
            g.hydrogens += 1;
            sk.charge += 1;
            return true;
        }
    }
    // A proton added to a molecule with an amine/imine mobile-H group and a
    // ring site for the charge joins that group (acriflavine: four H over
    // the two amino N, the charge on the ring N), not a new group over every
    // heteroatom. Of several such components, the least charged one takes
    // it (two phenazinium dyes under `/p+2` get one proton each).
    // A proton for a component the `/q` layer makes an anion: the ammonium
    // end of a zwitterion, whose other end keeps the negative charge.
    for sk in skeletons.iter_mut().filter(|sk| sk.charge < 0) {
        let mut degree = sk.hydrogens.clone();
        for &(a, b) in &sk.bonds {
            degree[a] += 1;
            degree[b] += 1;
        }
        let site = (0..sk.atomic_numbers.len()).find(|&a| {
            sk.atomic_numbers[a] == 7
                && degree[a] == 3
                && !sk.mobile.iter().any(|g| g.atoms.contains(&a))
        });
        if let Some(a) = site {
            sk.hydrogens[a] += 1;
            sk.fixed_onium.push(a);
            sk.charge += 1;
            return true;
        }
    }
    let joinable = |sk: &Skeleton| {
        crate::restore::has_ring_onium_site(sk).then(|| {
            sk.mobile
                .iter()
                .position(|g| g.hydrogens > 0 && g.atoms.iter().any(|&a| sk.atomic_numbers[a] == 7))
        })?
    };
    if let Some((sk, g)) = skeletons
        .iter_mut()
        .filter_map(|sk| joinable(sk).map(|g| (sk, g)))
        .min_by_key(|(sk, _)| sk.charge)
    {
        sk.mobile[g].hydrogens += 1;
        sk.charge += 1;
        return true;
    }
    for sk in skeletons.iter_mut() {
        let sites: Vec<usize> = (0..sk.atomic_numbers.len())
            .filter(|&a| matches!(sk.atomic_numbers[a], 7 | 8 | 15 | 16 | 34))
            .collect();
        if !sites.is_empty() {
            sk.mobile.push(MobileGroup {
                hydrogens: 1,
                negative: 0,
                atoms: sites,
            });
            sk.charge += 1;
            return true;
        }
    }
    false
}

/// Isotopic labels InChI assigns to one atom in the `/i` layer.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct AtomIsotope {
    /// Mass-number shift from the element's rounded average atomic weight
    /// (`+1` on carbon is 13C). `None` when the entry only labels hydrogens.
    shift: Option<i16>,
    /// Attached isotopic hydrogens: `[1H, 2H (D), 3H (T)]` counts.
    hydrogens: [u8; 3],
}

/// Parse the isotope layer (`/i...`).
///
/// Each comma-separated entry is an InChI atom number, an optional signed
/// mass shift and optional isotopic hydrogens, e.g. `1+1` (13C on carbon),
/// `2-1`, `3D`, `4D3`, `1+1D`, `5TD`, `6H` (explicit protium).
fn parse_isotope_layer(i_str: &str) -> Result<HashMap<usize, AtomIsotope>, InchiParseError> {
    let mut isotopes: HashMap<usize, AtomIsotope> = HashMap::new();
    for spec in i_str.split(',') {
        if spec.is_empty() {
            continue;
        }
        let digits = spec.bytes().take_while(u8::is_ascii_digit).count();
        let atom_num: usize = spec[..digits].parse().map_err(|_| {
            InchiParseError::Unsupported("invalid atom number in isotope layer".to_string())
        })?;
        let rest = &spec[digits..];
        let (shift, rest) = match rest.as_bytes().first() {
            Some(b'+' | b'-') => {
                let len = 1 + rest[1..].bytes().take_while(u8::is_ascii_digit).count();
                let shift: i16 = rest[..len].parse().map_err(|_| {
                    InchiParseError::Unsupported("invalid isotope mass shift".to_string())
                })?;
                (Some(shift), &rest[len..])
            }
            _ => (None, rest),
        };
        let hydrogens = parse_isotopic_hydrogens(rest)?;
        isotopes.insert(atom_num, AtomIsotope { shift, hydrogens });
    }
    Ok(isotopes)
}

/// Parse isotopic hydrogen counts such as `D`, `D2`, `TD` or `H2D` into
/// `[1H, 2H, 3H]` counts. Used for atom entries and the mobile `/i.../h` sublayer.
fn parse_isotopic_hydrogens(h_str: &str) -> Result<[u8; 3], InchiParseError> {
    let bad = || InchiParseError::Unsupported("invalid isotopic hydrogen".to_string());
    let mut counts = [0u8; 3];
    let bytes = h_str.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let slot = match bytes[i] {
            b'H' => 0,
            b'D' => 1,
            b'T' => 2,
            _ => return Err(bad()),
        };
        i += 1;
        let len = bytes[i..].iter().take_while(|b| b.is_ascii_digit()).count();
        let n: u8 = if len == 0 {
            1
        } else {
            h_str[i..i + len].parse().map_err(|_| bad())?
        };
        i += len;
        counts[slot] = counts[slot].checked_add(n).ok_or_else(bad)?;
    }
    Ok(counts)
}

/// The mass number the InChI library writes as `shift` for an element whose
/// rounded average atomic weight is `reference`.
///
/// A shift within 100 is `mass - reference`. Beyond that the library (given
/// `ISOTOPIC_SHIFT_FLAG + mass - reference`, as RDKit and chematic's writer
/// pass it) treats the value as an absolute mass and keeps only a byte of
/// `10001 + mass - 2 * reference`, so `[200C]` is written `-63` and
/// `[2Pt]` `-115`. Those shifts are read back as the smallest mass number
/// more than 100 from `reference` that the library writes the same way.
fn mass_number_for_shift(reference: i32, shift: i32) -> Option<u16> {
    let direct = reference + shift;
    if shift.abs() <= 100 && direct > 0 {
        return u16::try_from(direct).ok();
    }
    if !(-128..=126).contains(&shift) {
        return None;
    }
    let byte = if shift >= 0 { shift + 1 } else { shift + 256 };
    let residue = (byte - 10_001 + 2 * reference).rem_euclid(256);
    let mut mass = residue;
    while mass <= 0 || (mass - reference).abs() <= 100 {
        mass += 256;
    }
    u16::try_from(mass).ok()
}

/// Apply the isotope layer: set heavy-atom mass numbers and turn the
/// labelled hydrogens into explicit isotopic H atoms, as RDKit's
/// `MolFromInchi` does.
///
/// A mass shift is relative to the element's average atomic weight rounded
/// to an integer; a zero shift leaves the atom unlabelled, matching RDKit.
/// Mobile isotopic hydrogens (`/i.../h`) are not tied to an atom by InChI;
/// they go to the non-carbon atoms that still carry hydrogens, in InChI atom
/// number order.
fn apply_isotopes(
    mol: Molecule,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    isotopes: &HashMap<usize, AtomIsotope>,
    mobile_hydrogens: [u8; 3],
) -> Result<Molecule, InchiParseError> {
    let mut atoms: Vec<Atom> = mol.atoms().map(|(_, atom)| atom.clone()).collect();
    let mut numbered: Vec<(usize, AtomIdx)> =
        atom_idx_map.iter().map(|(&num, &idx)| (num, idx)).collect();
    numbered.sort_unstable();
    let too_many =
        || InchiParseError::Unsupported("more isotopic hydrogens than hydrogens".to_string());
    // (heavy atom, isotope mass) for each explicit isotopic hydrogen to add.
    let mut new_hydrogens: Vec<(AtomIdx, u16)> = Vec::new();
    let mut take_hydrogens = |atom: &mut Atom, idx: AtomIdx, counts: [u8; 3]| {
        let total = counts.iter().map(|&c| u16::from(c)).sum::<u16>();
        if total == 0 {
            return Ok(());
        }
        let available = u16::from(atom.hydrogen_count.unwrap_or(0));
        let left = available.checked_sub(total).ok_or_else(too_many)?;
        atom.hydrogen_count = Some(left as u8);
        for (mass, &count) in (1u16..=3).zip(&counts) {
            new_hydrogens.extend(std::iter::repeat_n((idx, mass), usize::from(count)));
        }
        Ok::<(), InchiParseError>(())
    };

    for &(num, idx) in &numbered {
        let Some(spec) = isotopes.get(&num) else {
            continue;
        };
        let atom = &mut atoms[idx.0 as usize];
        // InChI lists every hydrogen in `/h`, so an atom absent from it has
        // none; say so explicitly once the atom carries an isotope label.
        atom.hydrogen_count.get_or_insert(0);
        if let Some(shift) = spec.shift.filter(|&s| s != 0) {
            let reference =
                (chematic_core::atomic_weight::rdkit_average_atomic_weight(atom.element) + 0.5)
                    .floor() as i32;
            let mass = mass_number_for_shift(reference, i32::from(shift)).ok_or_else(|| {
                InchiParseError::Unsupported("invalid isotope mass shift".to_string())
            })?;
            atom.isotope = Some(mass);
        }
        take_hydrogens(atom, idx, spec.hydrogens)?;
    }

    let mut mobile = mobile_hydrogens;
    for &(_, idx) in &numbered {
        if mobile == [0; 3] {
            break;
        }
        let atom = &mut atoms[idx.0 as usize];
        if atom.element == Element::C {
            continue;
        }
        let mut room = atom.hydrogen_count.unwrap_or(0);
        let mut counts = [0u8; 3];
        for (slot, want) in counts.iter_mut().zip(mobile.iter_mut()) {
            let n = room.min(*want);
            *slot = n;
            *want -= n;
            room -= n;
        }
        take_hydrogens(atom, idx, counts)?;
    }
    if mobile != [0; 3] {
        return Err(too_many());
    }

    let mut builder = MoleculeBuilder::new();
    for atom in atoms {
        builder.add_atom(atom);
    }
    for (_, bond) in mol.bonds() {
        builder.add_bond(bond.atom1, bond.atom2, bond.order).ok();
    }
    for (heavy, mass) in new_hydrogens {
        let mut hydrogen = Atom::new(Element::H);
        hydrogen.isotope = Some(mass);
        let h = builder.add_atom(hydrogen);
        builder.add_bond(heavy, h, BondOrder::Single).ok();
    }
    Ok(builder.build())
}

/// Parse E/Z stereo layer (/b...).
/// Format: "2-3+,5-6-" means bond (2,3) is Z, bond (5,6) is E.
/// '+' represents Z (same side), '-' represents E (opposite side).
fn parse_ez_stereo_layer(b_str: &str) -> Result<HashMap<(usize, usize), char>, InchiParseError> {
    let mut stereo: HashMap<(usize, usize), char> = HashMap::new();

    if b_str.is_empty() {
        return Ok(stereo);
    }

    for spec in b_str.split(',') {
        if spec.is_empty() {
            continue;
        }

        // Format: "2-3+" or "5-6-"
        if let Some(pos) = spec.rfind('+') {
            let nums_part = &spec[..pos];
            if let Ok((a1, a2)) = parse_bond_spec(nums_part) {
                stereo.insert(if a1 < a2 { (a1, a2) } else { (a2, a1) }, '+');
            }
        } else if let Some(pos) = spec.rfind('-') {
            let nums_part = &spec[..pos];
            if let Ok((a1, a2)) = parse_bond_spec(nums_part) {
                stereo.insert(if a1 < a2 { (a1, a2) } else { (a2, a1) }, '-');
            }
        }
    }

    Ok(stereo)
}

/// Parse tetrahedral stereo layer (/t...).
/// Format: "1-,2+,3-" means atom 1 is S (-, negative CIP code), atom 2 is R (+).
/// '+' represents R, '-' represents S.
fn parse_tetrahedral_stereo_layer(t_str: &str) -> Result<HashMap<usize, char>, InchiParseError> {
    let mut stereo: HashMap<usize, char> = HashMap::new();

    if t_str.is_empty() {
        return Ok(stereo);
    }

    for spec in t_str.split(',') {
        if spec.is_empty() {
            continue;
        }

        // Format: "1-" or "2+"
        if let Some(pos) = spec.rfind('+') {
            let atom_part = &spec[..pos];
            let atom_num: usize = atom_part.parse::<usize>().map_err(|_| {
                InchiParseError::Unsupported("invalid atom number in stereo layer".to_string())
            })?;
            stereo.insert(atom_num, '+');
        } else if let Some(pos) = spec.rfind('-') {
            let atom_part = &spec[..pos];
            let atom_num: usize = atom_part.parse::<usize>().map_err(|_| {
                InchiParseError::Unsupported("invalid atom number in stereo layer".to_string())
            })?;
            stereo.insert(atom_num, '-');
        }
    }

    Ok(stereo)
}

/// Parse bond specification: extract two atom numbers from "2-3" format.
fn parse_bond_spec(spec: &str) -> Result<(usize, usize), InchiParseError> {
    let parts: Vec<&str> = spec.split('-').collect();
    if parts.len() != 2 {
        return Err(InchiParseError::Unsupported(
            "invalid bond spec".to_string(),
        ));
    }

    let a1: usize = parts[0]
        .parse::<usize>()
        .map_err(|_| InchiParseError::Unsupported("invalid atom in bond spec".to_string()))?;
    let a2: usize = parts[1]
        .parse::<usize>()
        .map_err(|_| InchiParseError::Unsupported("invalid atom in bond spec".to_string()))?;

    Ok((a1, a2))
}

/// InChI's ordering of a stereo centre's neighbours: hydrogens first
/// (implicit protium, then explicit isotopic H by mass), then heavy atoms by
/// InChI atom number.
fn inchi_rank(mol: &Molecule, numbers: &HashMap<AtomIdx, usize>, atom: AtomIdx) -> (u8, usize) {
    match numbers.get(&atom) {
        Some(&num) => (1, num),
        None => (0, usize::from(mol.atom(atom).isotope.unwrap_or(1))),
    }
}

/// Apply the tetrahedral layer (`/t`, with `/m` inversion).
///
/// A parity is read on the neighbours in [`inchi_rank`] order: `-` means
/// they turn clockwise seen from the first one (`@@`), `+` anticlockwise
/// (`@`); `/m1` inverts every parity of its component.
fn apply_tetrahedral_stereo(
    mol: &mut Molecule,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    stereo: &HashMap<usize, (char, bool)>,
) {
    let numbers: HashMap<AtomIdx, usize> = atom_idx_map.iter().map(|(&n, &idx)| (idx, n)).collect();
    for (&num, &(parity, inverted)) in stereo {
        let Some(&center) = atom_idx_map.get(&num) else {
            continue;
        };
        let implicit_h = mol.atom(center).hydrogen_count.unwrap_or(0);
        let mut ligands: Vec<((u8, usize), u32)> = mol
            .neighbors(center)
            .map(|(nb, _)| (inchi_rank(mol, &numbers, nb), nb.0))
            .collect();
        if implicit_h > 1 || ligands.len() + usize::from(implicit_h) < 3 {
            continue;
        }
        if implicit_h == 1 {
            ligands.push(((0, 1), chematic_core::STEREO_H_SENTINEL));
        }
        ligands.sort_unstable();
        // Three ligands and no hydrogen: the lone pair ranks first for InChI,
        // while the stored three-neighbour order reads it second (see
        // `smiles_order_parity`), which is one transposition.
        let lone_pair = ligands.len() == 3 && implicit_h == 0;
        let clockwise = ((parity == '+') != inverted) != lone_pair;
        mol.set_chirality(
            center,
            if clockwise {
                Chirality::Clockwise
            } else {
                Chirality::CounterClockwise
            },
        );
        mol.set_stereo_neighbor_order(center, ligands.into_iter().map(|(_, a)| a).collect());
    }
}

/// Apply the double-bond layer (`/b`): at each end the reference is the
/// neighbour ranked last by [`inchi_rank`]; `-` puts the references trans,
/// `+` cis.
fn apply_ez_stereo(
    mol: &mut Molecule,
    atom_idx_map: &HashMap<usize, AtomIdx>,
    stereo: &HashMap<(usize, usize), char>,
) {
    use chematic_core::ez_markers::{EzFact, EzFactEnd, write_ez_facts};
    let numbers: HashMap<AtomIdx, usize> = atom_idx_map.iter().map(|(&n, &idx)| (idx, n)).collect();
    let mut facts = Vec::new();
    for (&(a, b), &parity) in stereo {
        let (Some(&a), Some(&b)) = (atom_idx_map.get(&a), atom_idx_map.get(&b)) else {
            continue;
        };
        let Some((double, bond)) = mol.bond_between(a, b) else {
            continue;
        };
        if bond.order != BondOrder::Double {
            continue;
        }
        let reference = |end: AtomIdx, other: AtomIdx| {
            mol.neighbors(end)
                .filter(|&(nb, _)| nb != other)
                .max_by_key(|&(nb, _)| inchi_rank(mol, &numbers, nb))
                .map(|(_, bond)| bond)
        };
        let (Some(ref_a), Some(ref_b)) = (reference(a, b), reference(b, a)) else {
            continue;
        };
        facts.push(EzFact {
            double,
            ends: [
                EzFactEnd {
                    atom: a,
                    reference: ref_a,
                    up: true,
                },
                EzFactEnd {
                    atom: b,
                    reference: ref_b,
                    up: parity == '-',
                },
            ],
        });
    }
    facts.sort_by_key(|f| f.double);
    write_ez_facts(mol, &facts);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn limits() -> InchiParseLimits {
        InchiParseLimits::default()
    }

    #[test]
    fn formula_components_multipliers_and_hydrogen_only_pieces() {
        let comps = parse_formula("2C2H6O.Na.H2", &limits()).unwrap();
        assert_eq!(comps.len(), 4);
        assert_eq!(comps[0], vec![Element::C, Element::C, Element::O]);
        assert_eq!(comps[1], comps[0]);
        assert_eq!(comps[2], vec![Element::from_symbol("Na").unwrap()]);
        assert_eq!(comps[3], vec![Element::H]);
        for bad in ["", "c2", "C2Xx", "2", "C.", "H0"] {
            assert!(parse_formula(bad, &limits()).is_err(), "{bad}");
        }
        let tight = InchiParseLimits {
            max_atoms: 3,
            ..limits()
        };
        assert!(parse_formula("C4", &tight).is_err());
        assert!(parse_formula("2C2", &tight).is_err());
        assert!(parse_formula("4H2", &tight).is_err());
        assert!(parse_formula("C99999999999999999999", &limits()).is_err());
        assert!(parse_formula("99999999999999999999C", &limits()).is_err());
        assert!(parse_formula("C9999999999999999999.C9999999999999999999", &limits()).is_err());
    }

    #[test]
    fn layers_split_into_component_pieces() {
        assert_eq!(split_components("", 2).unwrap(), vec!["", ""]);
        assert_eq!(
            split_components("2*1-2;;+1", 4).unwrap(),
            vec!["1-2", "1-2", "", "+1"]
        );
        assert!(split_components("1;2;3", 2).is_err());
        assert!(split_components("3*1", 2).is_err());
        assert!(split_components("99999999999999999999*1", 2).is_err());
    }

    #[test]
    fn connection_tables_follow_branches_and_ring_closures() {
        // 1-2(3,4)5-1: atom 2 branches to 3 and 4, continues to 5, which
        // closes back to 1.
        let bonds = parse_connectivity("1-2(3,4)5-1", 5).unwrap();
        assert_eq!(bonds, vec![(0, 1), (1, 2), (1, 3), (1, 4), (0, 4)]);
        // Nested branches and a repeated bond.
        let bonds = parse_connectivity("1-2(3(4)5)6-2", 6).unwrap();
        assert_eq!(bonds, vec![(0, 1), (1, 2), (2, 3), (2, 4), (1, 5)]);
        assert!(parse_connectivity("", 3).unwrap().is_empty());
        for bad in [
            "1-4", "0-1", "1-1", "1(2", "2)", "-1", "(1", ",1", "1=2", "1-",
        ] {
            assert!(parse_connectivity(bad, 3).is_err(), "{bad}");
        }
    }

    #[test]
    fn hydrogen_layers_give_fixed_counts_and_mobile_groups() {
        let (fixed, mobile) = parse_hydrogen_layer("1-3,5H,4H2,(H2-,6,7)(H,8,9)", 9).unwrap();
        assert_eq!(fixed, vec![1, 1, 1, 2, 1, 0, 0, 0, 0]);
        assert_eq!(
            mobile,
            vec![
                MobileGroup {
                    hydrogens: 2,
                    negative: 1,
                    atoms: vec![5, 6],
                },
                MobileGroup {
                    hydrogens: 1,
                    negative: 0,
                    atoms: vec![7, 8],
                },
            ]
        );
        for bad in [
            "1", "H", "3-1H", "1-H", "0H", "4H", "(H,1)", "(X,1,2)", "1(H,1,2)", "(H,1,2", "1Q",
        ] {
            assert!(parse_hydrogen_layer(bad, 3).is_err(), "{bad}");
        }
    }

    #[test]
    fn charges_and_proton_balance_are_signed_integers() {
        assert_eq!(parse_component_charge("").unwrap(), 0);
        assert_eq!(parse_component_charge("+2").unwrap(), 2);
        assert_eq!(parse_component_charge("-1").unwrap(), -1);
        for bad in ["1", "+", "+x", "--1"] {
            assert!(parse_component_charge(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn inversion_flags_follow_components_with_tetrahedral_stereo() {
        let pieces = |p: &[&str]| p.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(
            parse_inversion_layer("1", &pieces(&["2-", ""])),
            vec![true, false]
        );
        assert_eq!(
            parse_inversion_layer("0.1", &pieces(&["2-", "", "3+"])),
            vec![false, false, true]
        );
        // One mark per component.
        assert_eq!(
            parse_inversion_layer("10", &pieces(&["2-", "2-"])),
            vec![true, false]
        );
        assert_eq!(
            parse_inversion_layer("1..0", &pieces(&["2-", "", "", "3+"])),
            vec![true, false, false, false]
        );
        assert_eq!(
            parse_inversion_layer(".1", &pieces(&["2-", "2-"])),
            vec![false, true]
        );
        // A single mark carries over to later components.
        assert_eq!(
            parse_inversion_layer("1", &pieces(&["2-", "3+"])),
            vec![true, true]
        );
    }

    #[test]
    fn protons_are_removed_from_acidic_sites_and_added_where_they_fit() {
        let sk = |z: Vec<u8>, h: Vec<u32>, bonds: Vec<(usize, usize)>| Skeleton {
            atomic_numbers: z,
            hydrogens: h,
            bonds,
            mobile: Vec::new(),
            charge: 0,
            stereo_doubles: Vec::new(),
            fixed_onium: Vec::new(),
        };
        // Phenol-like O-H loses its proton before an N-H does.
        let mut comps = vec![sk(vec![6, 7, 8], vec![2, 2, 1], vec![(0, 1), (0, 2)])];
        let r = restore_components(&mut comps, -1).unwrap();
        assert_eq!(r[0].charges, vec![0, 0, -1]);
        // Ammonia takes a proton as ammonium.
        let mut comps = vec![sk(vec![7], vec![3], vec![])];
        let r = restore_components(&mut comps, 1).unwrap();
        assert_eq!(
            (r[0].charges.clone(), r[0].hydrogens.clone()),
            (vec![1], vec![4])
        );
        // A mobile negative charge takes the proton back.
        let mut comps = vec![sk(
            vec![6, 6, 8, 8],
            vec![3, 0, 0, 0],
            vec![(0, 1), (1, 2), (1, 3)],
        )];
        comps[0].mobile.push(MobileGroup {
            hydrogens: 0,
            negative: 1,
            atoms: vec![2, 3],
        });
        comps[0].charge = -1;
        let r = restore_components(&mut comps, 1).unwrap();
        assert_eq!(r[0].charges, vec![0; 4]);
        // Nothing to take a proton from or give one to.
        let mut comps = vec![sk(vec![6], vec![4], vec![])];
        assert!(restore_components(&mut comps, -1).is_err());
        assert!(restore_components(&mut comps, 1).is_err());
        // A skeleton with no valid structure.
        let mut comps = vec![sk(vec![6, 6], vec![4, 4], vec![(0, 1)])];
        assert!(restore_components(&mut comps, 0).is_err());
    }

    #[test]
    fn isotope_layer_entries() {
        let isotopes = parse_isotope_layer(",1D3,2+1H2TD,,3-2").unwrap();
        assert_eq!(isotopes[&1].shift, None);
        assert_eq!(isotopes[&1].hydrogens, [0, 3, 0]);
        assert_eq!(isotopes[&2].shift, Some(1));
        assert_eq!(isotopes[&2].hydrogens, [2, 1, 1]);
        assert_eq!(isotopes[&3].shift, Some(-2));
        assert!(parse_isotope_layer("").unwrap().is_empty());
        for bad in ["x+1", "1+99999", "1Q", "1D300"] {
            assert!(parse_isotope_layer(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn stereo_layer_entries() {
        let ez = parse_ez_stereo_layer(",3-2+,5-6-,bad+,7-8").unwrap();
        assert_eq!(ez.get(&(2, 3)), Some(&'+'));
        assert_eq!(ez.get(&(5, 6)), Some(&'-'));
        assert_eq!(ez.len(), 2);
        let t = parse_tetrahedral_stereo_layer(",2-,3+,4?").unwrap();
        assert_eq!(t.get(&2), Some(&'-'));
        assert_eq!(t.get(&3), Some(&'+'));
        assert_eq!(t.len(), 2);
        assert!(parse_tetrahedral_stereo_layer("x-").is_err());
        assert!(parse_tetrahedral_stereo_layer("x+").is_err());
        assert!(parse_bond_spec("1-2-3").is_err());
        assert!(parse_bond_spec("x-2").is_err());
        assert!(parse_bond_spec("1-x").is_err());
    }
}
