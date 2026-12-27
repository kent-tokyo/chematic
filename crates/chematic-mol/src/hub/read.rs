//! Hub readers for graph and coordinate files.

use chematic_core::{Element, Molecule};

use super::graph::arrays;
use super::{HubFrames, HubOptions, HubStructure, read_qc};

pub(super) fn read(id: &str, text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    match id {
        "smi" | "can" => smiles(text),
        "sdf" => sdf(text),
        "mol2" => mol2(text),
        "cml" => cml(text),
        "cjson" => cjson(text),
        "cdxml" => cdxml(text),
        "pdb" if o.pdb_explicit_connectivity => {
            let frame = crate::parse_pdb_conect(text).map_err(|e| e.to_string())?;
            let mut structures = pdb(text)?;
            if structures.len() != 1 || structures[0].atom_count() != frame.molecule.atom_count() {
                return Err("PDB explicit graph and coordinate records do not align".into());
            }
            structures[0].molecule = Some(frame.molecule);
            Ok(structures)
        }
        "pdb" => pdb(text),
        "pdbqt" => {
            let (m, c, q) = crate::parse_pdbqt(text).map_err(|e| e.to_string())?;
            let mut s = coordinate_structure(&m, arrays(&c), String::new());
            s.partial_charges = Some(q);
            s.implicit_hydrogens = true;
            Ok(vec![s])
        }
        "xyz" => xyz(text, o),
        "exyz" => {
            let g = crate::parse_exyz(text).map_err(|e| e.to_string())?;
            let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
            let pos = g.atoms.iter().map(|a| a.position_angstrom).collect();
            let mut s = HubStructure::from_atoms(&elements, pos, g.header.clone());
            s.cell = g.cell.map(|c| c.lattice_angstrom);
            Ok(vec![s])
        }
        "gjf" => {
            let g = crate::parse_gjf_geometry(text).map_err(|e| e.to_string())?;
            let mut s = coordinate_structure(&g.mol, arrays(&g.coords), String::new());
            s.charge = Some(g.charge);
            s.multiplicity = Some(g.multiplicity);
            Ok(vec![s])
        }
        "tmol" => {
            let g = crate::parse_turbomole(text).map_err(|e| e.to_string())?;
            let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
            let pos = g.atoms.iter().map(|a| a.position_angstrom).collect();
            let mut s = HubStructure::from_atoms(&elements, pos, String::new());
            s.cell = g.lattice_angstrom;
            Ok(vec![s])
        }
        "mop" => {
            let g = crate::parse_mopac_cartesian(text).map_err(|e| e.to_string())?;
            let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
            let pos = g.atoms.iter().map(|a| a.row.position_angstrom).collect();
            let mut s = HubStructure::from_atoms(&elements, pos, g.title.clone());
            if !g.keywords.trim().is_empty() {
                s.properties
                    .push(("mopac_keywords".into(), g.keywords.trim().to_string()));
            }
            Ok(vec![s])
        }
        "dmol" => {
            let g = crate::parse_dmol3(text).map_err(|e| e.to_string())?;
            let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
            let pos = g.positions_angstrom().map_err(|e| e.to_string())?;
            let mut s = HubStructure::from_atoms(&elements, pos, String::new());
            s.cell = g.cell_angstrom().map_err(|e| e.to_string())?;
            Ok(vec![s])
        }
        "fhiaims" => {
            let g = crate::parse_fhiaims(text).map_err(|e| e.to_string())?;
            let elements: Vec<Element> = g.atoms.iter().map(|a| a.element).collect();
            let pos = g.positions_angstrom().map_err(|e| e.to_string())?;
            let mut s = HubStructure::from_atoms(&elements, pos, String::new());
            if g.lattice_vectors.len() == 3 {
                s.cell = Some([
                    g.lattice_vectors[0].vector_angstrom,
                    g.lattice_vectors[1].vector_angstrom,
                    g.lattice_vectors[2].vector_angstrom,
                ]);
            }
            Ok(vec![s])
        }
        "txyz" => tinker(text),
        "molden" => molden(text),
        "xsf" => xsf(text, o),
        "fchk" => {
            let r = crate::parse_fchk(text).map_err(|e| e.to_string())?;
            let g = r.geometry().map_err(|e| e.to_string())?;
            let mut s = HubStructure::from_atoms(&g.elements, g.positions, r.title.trim());
            s.charge = r.charge().ok().flatten().map(|c| c as i32);
            s.multiplicity = r.multiplicity().ok().flatten().map(|m| m as u32);
            s.energy_hartree = r.total_energy().ok().flatten();
            Ok(vec![s])
        }
        _ => read_elsewhere(id, text, o),
    }
}

/// The formats read by the other modules.
fn read_elsewhere(id: &str, text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    super::read_more::read(id, text, o)
        .or_else(|| super::read_extra::read(id, text, o))
        .or_else(|| super::read_qc_more::read(id, text, o))
        .or_else(|| super::extxyz::read(id, text, o))
        .or_else(|| super::dftin::read(id, text))
        .or_else(|| super::dftout::read(id, text, o))
        .or_else(|| super::mae::read(id, text))
        .or_else(|| super::bcif::read(id, text, o))
        .or_else(|| super::crd::read(id, text))
        .or_else(|| super::lammpstrj::read(id, text, o))
        .or_else(|| super::rdjson::read(id, text))
        .or_else(|| super::selfies::read(id, text))
        .unwrap_or_else(|| read_qc::read(id, text, o))
}

/// A coordinate-only structure from a reader's bond-free molecule.
/// The format states no stereo of its own; 3D coordinates do.
fn cjson(text: &str) -> Result<Vec<HubStructure>, String> {
    let (mut m, c) = crate::parse_cjson(text).map_err(|e| e.to_string())?;
    let pos = (!c.is_empty()).then(|| arrays(&c));
    super::read_more::state_bracket_hydrogens(&mut m);
    let untagged = m
        .atoms()
        .all(|(_, a)| a.chirality == chematic_core::Chirality::None);
    if let Some(p) = pos.as_ref().filter(|_| untagged) {
        if p.iter().all(|q| q[2] == 0.0) {
            super::misc::ez_from_drawing(&mut m, p);
        } else {
            m = super::read_more::stereo_from_unmarked_3d(m, p, &Default::default());
        }
    }
    Ok(vec![HubStructure::from_molecule(m, pos, String::new())])
}

pub(super) fn coordinate_structure(
    m: &Molecule,
    positions: Vec<[f64; 3]>,
    title: impl Into<String>,
) -> HubStructure {
    let elements: Vec<Element> = m.atoms().map(|(_, a)| a.element).collect();
    HubStructure::from_atoms(&elements, positions, title)
}

/// Keep the last structure unless every frame was asked for.
pub(super) fn select(mut frames: Vec<HubStructure>, o: &HubOptions) -> Vec<HubStructure> {
    if o.frames == HubFrames::Last && frames.len() > 1 {
        frames.drain(..frames.len() - 1);
    }
    frames
}

fn smiles(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    let lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    for (k, (record, line)) in chematic_smiles::parse_smi_file(text)
        .into_iter()
        .zip(lines)
        .enumerate()
    {
        let (m, name) = record.map_err(|e| format!("record {}: {e}", k + 1))?;
        // The reader splits at the first space: the SMILES is the first word
        // of the record's line.
        let cx = line
            .split_whitespace()
            .next()
            .and_then(|smiles| super::cx_records::read(smiles, &name));
        out.push(cx.unwrap_or_else(|| HubStructure::from_molecule(m, None, name)));
    }
    Ok(out)
}

fn sdf(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    let mut records = crate::SdfRecordReader::new(text);
    let mut k = 0;
    while let Some(record) = records.next() {
        k += 1;
        let r = record.map_err(|e| format!("record {k}: {e}"))?;
        let three_d = r.coordinate_dimension == crate::CoordinateDimension::ThreeD;
        let positions: Vec<[f64; 3]> = match &r.conformer {
            Some(c) => c.points.iter().map(|p| [p.x, p.y, p.z]).collect(),
            None => r.coords.iter().map(|&(x, y)| [x, y, 0.0]).collect(),
        };
        let mut s = HubStructure::from_molecule(r.mol, Some(positions), r.meta.name.clone());
        s.two_dimensional = !three_d && r.conformer.is_none();
        let mut props: Vec<(String, String)> = r.properties.into_iter().collect();
        props.sort();
        if let Some(conditions) = super::cx_records::query_conditions(records.block) {
            props.push((super::cx_records::QUERY_PROPERTY.into(), conditions));
        }
        s.properties = props;
        out.push(s);
    }
    Ok(out)
}

fn mol2(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut out = Vec::new();
    for (k, record) in crate::Mol2SourceReader::new(text).enumerate() {
        let source = record.map_err(|e| format!("record {}: {e}", k + 1))?;
        let r = crate::parse_mol2_record(source.source())
            .map_err(|e| format!("record {}: {e}", k + 1))?;
        let charges: Option<Vec<f64>> = r.atoms.iter().map(|a| a.partial_charge).collect();
        // RDKit's MOL2 interpretation (Corina-style cleanup of carboxylate,
        // guanidinium, nitro … `ar` bonds, formal charges, 3D stereo) when
        // the port supports the record; the plain Tripos graph otherwise.
        let interpreted =
            chematic_smiles::rdkit_mol_from_mol2_block(source.source(), true, false, true)
                .ok()
                .filter(|m| m.molecule.atom_count() == r.molecule.atom_count());
        let (mut molecule, coords) = match interpreted {
            Some(m) => {
                let mut interpreted = m.molecule;
                apply_unity_charges(&mut interpreted, &r);
                (interpreted, m.coords)
            }
            None => (r.molecule, arrays(&r.coords)),
        };
        super::mol2_charges::repair(&mut molecule, &coords);
        if coords.iter().all(|p| p[2] == 0.0) {
            // Flat coordinates set no square-planar or other polyhedral
            // configuration.
            super::mol2_charges::clear_polyhedral(&mut molecule);
        }
        let mut s = HubStructure::from_molecule(molecule, Some(coords), r.name);
        s.partial_charges = charges;
        out.push(s);
    }
    Ok(out)
}

/// The RDKit MOL2 interpretation does not read `UNITY_ATOM_ATTR`, so an
/// explicit formal charge written there (a sulfur anion, say) would be lost.
/// An explicit charge attribute is the file's own statement and wins.
fn apply_unity_charges(molecule: &mut chematic_core::Molecule, r: &crate::Mol2Record) {
    for group in &r.unity_atom_attributes {
        if !group
            .attributes
            .iter()
            .any(|(name, _)| name.eq_ignore_ascii_case("charge"))
        {
            continue;
        }
        let Some(index) = r.atoms.iter().position(|a| a.atom_id == group.atom_id) else {
            continue;
        };
        let idx = chematic_core::AtomIdx(index as u32);
        if index < molecule.atom_count() {
            molecule.set_charge(idx, r.molecule.atom(idx).charge);
        }
    }
}

pub(super) fn cml(text: &str) -> Result<Vec<HubStructure>, String> {
    let blocks = cml_molecules(text);
    if blocks.len() > 1 {
        let mut out = Vec::new();
        for b in blocks {
            out.extend(cml_one(&b)?);
        }
        return Ok(out);
    }
    cml_one(text)
}

/// Top-level `<molecule>` elements of a CML file, each as its own document.
fn cml_molecules(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let (mut depth, mut start, mut at) = (0usize, 0usize, 0usize);
    while let Some(k) = text[at..].find("molecule") {
        let i = at + k;
        at = i + "molecule".len();
        let bytes = text.as_bytes();
        let open = i >= 1 && bytes[i - 1] == b'<';
        // Compare bytes: `i - 2` may fall inside a character.
        let close = i >= 2 && &bytes[i - 2..i] == b"</";
        let delimited = matches!(
            bytes.get(at),
            Some(b' ' | b'>' | b'/' | b'\n' | b'\t' | b'\r')
        );
        if open && delimited {
            if depth == 0 {
                start = i - 1;
            }
            // A self-closing `<molecule/>` holds no atoms.
            let end = text[at..].find('>').map_or(text.len(), |e| at + e);
            if !text[..end].ends_with('/') {
                depth += 1;
            }
        } else if close && depth > 0 {
            depth -= 1;
            if depth == 0 {
                let end = text[at..].find('>').map_or(text.len(), |e| at + e);
                out.push(format!(
                    "<cml xmlns=\"http://www.xml-cml.org/schema\">{}</cml>",
                    &text[start..=end.min(text.len() - 1)]
                ));
            }
        }
    }
    out
}

fn cml_one(text: &str) -> Result<Vec<HubStructure>, String> {
    let mut v = cml_graph(text)?;
    for s in &mut v {
        if let Some(m) = s.molecule.as_mut() {
            super::cml_stereo::apply(text, m);
            // `hydrogenCount` on every atom, as Open Babel writes it.
            super::inchi::plain_hydrogens(m);
        }
    }
    Ok(v)
}

fn cml_graph(text: &str) -> Result<Vec<HubStructure>, String> {
    let (m, three_d) = match crate::parse_cml_with_3d(text) {
        Ok(v) => v,
        // The 3D reader takes one direct molecule; the graph reader is broader.
        Err(_) => {
            let (m, flat) = crate::parse_cml(text).map_err(|e| e.to_string())?;
            let pos = (flat.len() == m.atom_count() && !flat.is_empty())
                .then(|| flat.iter().map(|&(x, y)| [x, y, 0.0]).collect());
            let mut s = HubStructure::from_molecule(m, pos, String::new());
            s.two_dimensional = s.positions.is_some();
            return Ok(vec![s]);
        }
    };
    if let Some(p) = three_d {
        let mut m = m;
        // Stereo marks absent (Open Babel writes none): read them from 3D.
        if m.atoms()
            .all(|(_, a)| a.chirality == chematic_core::Chirality::None)
        {
            crate::mol2_tripos::perceive_mol2_stereo_from_coordinates(
                &mut m,
                &super::graph::tuples3(&p),
            );
        }
        return Ok(vec![HubStructure::from_molecule(m, Some(p), String::new())]);
    }
    let (m2, flat) = crate::parse_cml(text).map_err(|e| e.to_string())?;
    if flat.len() == m2.atom_count() && !flat.is_empty() {
        let mut s = HubStructure::from_molecule(
            m2,
            Some(flat.iter().map(|&(x, y)| [x, y, 0.0]).collect()),
            String::new(),
        );
        s.two_dimensional = true;
        return Ok(vec![s]);
    }
    Ok(vec![HubStructure::from_molecule(m, None, String::new())])
}

pub(super) fn cdxml(text: &str) -> Result<Vec<HubStructure>, String> {
    let all = crate::parse_cdxml_all(text).map_err(|e| e.to_string())?;
    Ok(all
        .into_iter()
        .map(|(mut m, c)| {
            // `NumHydrogens` on labelled atoms, as ChemDraw writes them.
            super::inchi::plain_hydrogens(&mut m);
            // CDXML points, y down -> Å with a median bond of 1.5 Å, y up.
            let mut lengths: Vec<f64> = m
                .bonds()
                .map(|(_, b)| {
                    let (p, q) = (c[b.atom1.0 as usize], c[b.atom2.0 as usize]);
                    (p.0 - q.0).hypot(p.1 - q.1)
                })
                .filter(|l| l.is_finite() && *l > 0.0)
                .collect();
            lengths.sort_by(f64::total_cmp);
            let scale = lengths
                .get(lengths.len() / 2)
                .map_or(1.5 / 14.4, |median| 1.5 / median);
            let pos = c
                .iter()
                .map(|&(x, y)| [x * scale, -y * scale, 0.0])
                .collect();
            let mut s = HubStructure::from_molecule(m, Some(pos), String::new());
            s.two_dimensional = true;
            s
        })
        .collect())
}

pub(super) fn pdb(text: &str) -> Result<Vec<HubStructure>, String> {
    let title = text
        .lines()
        .find_map(|l| {
            l.strip_prefix("COMPND")
                .or_else(|| l.strip_prefix("HEADER"))
        })
        .map(|t| t.trim().to_string())
        .unwrap_or_default();
    // One structure per MODEL; only the first alternate location is kept.
    let mut models: Vec<String> = vec![String::new()];
    for line in text.lines() {
        if line.starts_with("ENDMDL") {
            models.push(String::new());
            continue;
        }
        if line.starts_with("ATOM  ") || line.starts_with("HETATM") {
            let alt = line.as_bytes().get(16).copied().unwrap_or(b' ');
            if !matches!(alt, b' ' | b'A' | b'1') {
                continue;
            }
            let last = models.last_mut().expect("at least one model");
            last.push_str(line);
            last.push('\n');
        }
    }
    let limits = chematic_3d::PdbParseLimits {
        max_atoms: 10_000_000,
        ..chematic_3d::PdbParseLimits::default()
    };
    let mut out = Vec::new();
    for (k, model) in models.iter().filter(|m| !m.is_empty()).enumerate() {
        let atoms = chematic_3d::parse_pdb_atoms_strict(model, &limits)
            .map_err(|e| format!("model {}: {e}", k + 1))?;
        let mut numbers = Vec::with_capacity(atoms.len());
        for (a, line) in atoms.iter().zip(model.lines()) {
            numbers.push(pdb_element(a, line).map_or(0, |e| e.atomic_number()));
        }
        // Blank PDB charge fields are unspecified, not an explicit zero.
        let formal_charges: Vec<Option<i8>> = model
            .lines()
            .enumerate()
            .map(|(i, line)| {
                let field = line.get(78..80).or_else(|| line.get(78..)).unwrap_or("");
                if field.trim().is_empty() {
                    Ok(None)
                } else {
                    crate::pdb_conect::charge(line, i + 1)
                        .map(Some)
                        .map_err(|e| e.to_string())
                }
            })
            .collect::<Result<_, _>>()?;
        let residues = atoms
            .iter()
            .zip(model.lines())
            .map(|(a, line)| crate::HubResidueAtom {
                atom_name: line.get(12..16).unwrap_or(&a.name).to_string(),
                residue_name: a.res_name.trim().to_string(),
                residue_number: a.res_seq,
                chain: a.chain_id.to_string().trim().to_string(),
                hetero: line.starts_with("HETATM"),
            })
            .collect();
        let mut s = HubStructure {
            title: title.clone(),
            atomic_numbers: numbers,
            positions: Some(atoms.iter().map(|a| [a.x, a.y, a.z]).collect()),
            implicit_hydrogens: true,
            formal_charges: formal_charges
                .iter()
                .any(Option::is_some)
                .then_some(formal_charges),
            residues: Some(residues),
            ..HubStructure::default()
        };
        if s.atomic_numbers.contains(&0) {
            let bad = atoms
                .iter()
                .zip(&s.atomic_numbers)
                .find(|(_, z)| **z == 0)
                .map(|(a, _)| a.name.clone())
                .unwrap_or_default();
            return Err(format!("atom '{}' has no recognizable element", bad.trim()));
        }
        s.title = title.clone();
        out.push(s);
    }
    Ok(out)
}

/// Element of a PDB atom: the element columns (any case), else the atom
/// name (columns 13-14: a blank column 13 means a one-letter element).
fn pdb_element(a: &chematic_3d::PdbAtom, line: &str) -> Option<Element> {
    let field = a.element.trim();
    if !field.is_empty() {
        let mut chars = field.chars().filter(char::is_ascii_alphabetic);
        let first = chars.next()?.to_ascii_uppercase();
        let rest: String = chars.map(|c| c.to_ascii_lowercase()).collect();
        if let Some(e) = Element::from_symbol(&format!("{first}{rest}")) {
            return Some(e);
        }
    }
    let name = line.get(12..16).unwrap_or("");
    let bytes = name.as_bytes();
    let first = *bytes.first()? as char;
    if first == ' ' || first.is_ascii_digit() {
        let c = *bytes.get(1)? as char;
        return Element::from_symbol(&c.to_ascii_uppercase().to_string());
    }
    // A name starting in column 13 holds a two-letter element (CL, FE),
    // except hydrogen names such as HB12.
    if first.eq_ignore_ascii_case(&'h') {
        return Some(Element::H);
    }
    if let Some(second) = bytes
        .get(1)
        .map(|&b| b as char)
        .filter(char::is_ascii_alphabetic)
    {
        let two = format!(
            "{}{}",
            first.to_ascii_uppercase(),
            second.to_ascii_lowercase()
        );
        if let Some(e) = Element::from_symbol(&two) {
            return Some(e);
        }
    }
    Element::from_symbol(&first.to_ascii_uppercase().to_string())
}

fn xyz(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    // Extended-XYZ comment lines carry the cell (`Lattice="..."`).
    let frames = if text.contains("Lattice=") {
        crate::parse_extxyz_all(text).or_else(|_| crate::parse_xyz_all(text))
    } else {
        crate::parse_xyz_all(text)
    }
    .map_err(|e| e.to_string())?;
    let out = frames
        .into_iter()
        .map(|f| {
            let elements: Vec<Element> = f.atoms.iter().map(|a| a.element).collect();
            let pos = f.atoms.iter().map(|a| [a.x, a.y, a.z]).collect();
            let mut s = HubStructure::from_atoms(&elements, pos, f.comment.trim());
            s.charge = xyz_comment_charge(&f.comment);
            if let Some(l) = f.lattice {
                s.cell = Some([[l[0], l[1], l[2]], [l[3], l[4], l[5]], [l[6], l[7], l[8]]]);
            }
            s
        })
        .collect();
    // XYZ files are multi-molecule files, not trajectories: keep every frame.
    let _ = o;
    Ok(out)
}

/// Total charge from an XYZ comment line's `charge=<int>` (or
/// `total_charge=`) key, as extended XYZ writers such as ASE record it.
fn xyz_comment_charge(comment: &str) -> Option<i32> {
    comment.split_whitespace().find_map(|token| {
        let (key, value) = token.split_once('=')?;
        let key = key.trim_matches('"');
        (key.eq_ignore_ascii_case("charge") || key.eq_ignore_ascii_case("total_charge"))
            .then(|| value.trim_matches('"').parse().ok())
            .flatten()
    })
}

fn tinker(text: &str) -> Result<Vec<HubStructure>, String> {
    let t = crate::parse_tinker_xyz(text).map_err(|e| e.to_string())?;
    let mut elements = Vec::with_capacity(t.atoms.len());
    for a in &t.atoms {
        let letters: String = a
            .name
            .chars()
            .take_while(char::is_ascii_alphabetic)
            .collect();
        let element = element_from_label(&letters)
            .ok_or_else(|| format!("atom {}: no element in name '{}'", a.index, a.name))?;
        elements.push(element);
    }
    let pos = t.atoms.iter().map(|a| a.position_angstrom).collect();
    Ok(vec![HubStructure::from_atoms(
        &elements,
        pos,
        t.title.clone(),
    )])
}

/// Element of a label such as `CA`, `Cl`, `HW`: two letters when they form a
/// symbol and the label is not an all-caps biomolecular name, else one.
pub(super) fn element_from_label(letters: &str) -> Option<Element> {
    let mut chars = letters.chars();
    let first = chars.next()?.to_ascii_uppercase();
    if let Some(second) = chars.next() {
        let two: String = [first, second.to_ascii_lowercase()].iter().collect();
        if second.is_ascii_lowercase()
            && let Some(e) = Element::from_symbol(&two)
        {
            return Some(e);
        }
        if matches!(two.as_str(), "Cl" | "Br")
            && let Some(e) = Element::from_symbol(&two)
        {
            return Some(e);
        }
    }
    Element::from_symbol(&first.to_string())
}

fn molden(text: &str) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_molden(text).map_err(|e| e.to_string())?;
    let atoms = r.atoms.as_ref().ok_or("no [Atoms] section".to_string())?;
    let scale = match atoms.unit {
        crate::MoldenLengthUnit::Angstrom => 1.0,
        crate::MoldenLengthUnit::Bohr => crate::FCHK_BOHR_ANGSTROM,
    };
    let elements: Vec<Element> = atoms
        .atoms
        .iter()
        .map(|a| {
            Element::from_atomic_number(a.atomic_number)
                .ok_or_else(|| format!("atom {}: atomic number {}", a.index, a.atomic_number))
        })
        .collect::<Result<_, _>>()?;
    let pos = atoms
        .atoms
        .iter()
        .map(|a| a.position.map(|v| v * scale))
        .collect();
    Ok(vec![HubStructure::from_atoms(
        &elements,
        pos,
        String::new(),
    )])
}

fn xsf(text: &str, o: &HubOptions) -> Result<Vec<HubStructure>, String> {
    let r = crate::parse_xsf(text).map_err(|e| e.to_string())?;
    let mut out = Vec::with_capacity(r.frames.len());
    for k in 0..r.frames.len() {
        let g = r.frame_geometry(k).map_err(|e| e.to_string())?;
        let mut s = HubStructure::from_atoms(&g.elements, g.positions, String::new());
        s.cell = g.cell;
        out.push(s);
    }
    Ok(select(out, o))
}
