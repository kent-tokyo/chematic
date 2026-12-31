//! Standard IUPAC InChI generation via the vendored IUPAC InChI C library (v1.07.5).
//!
//! Enabled only with the `native-inchi` feature. On `wasm32-unknown-unknown`
//! the C library is built with clang against a small C library shim
//! (`wasm-libc/` and `wasm_libc.rs`).
//!
//! # Stereo note
//! Tetrahedral stereo (/t, /m, /s) and E/Z double bond stereo (/b) are included.
//! Formula, connectivity, hydrogen, charge and isotope layers are bit-exact with
//! the IUPAC reference.

#[cfg(any(target_family = "wasm", test))]
mod c_format;
mod convert;
pub(crate) mod ffi;
#[cfg(target_family = "wasm")]
mod wasm_libc;

use chematic_core::Molecule;
use std::ffi::{CStr, CString};
use std::os::raw::c_char;

use convert::ConvertError;
pub(crate) use convert::{
    has_unrepresentable_multi_h_stereocenter, has_unresolved_specified_tetrahedral_stereo,
    unresolved_specified_tetrahedral_stereo_atoms,
};

use ffi::{FreeStdINCHI, GetStdINCHI, GetStdINCHIKeyFromStdINCHI, InchiInput, InchiOutput};

/// The IUPAC InChI C library's command-line option prefix character is fixed
/// at the *library's own* compile time (`INCHI_OPTION_PREFX` in `mode.h`:
/// `/` on Windows, `-` everywhere else) -- `cfg(windows)` matches it here
/// since the vendored C library and this Rust code are always built for the
/// same target.
#[cfg(windows)]
const SNON_OPTION: &CStr = c"/SNon";
#[cfg(not(windows))]
const SNON_OPTION: &CStr = c"-SNon";

/// Error returned by [`standard_inchi`] and [`standard_inchi_key`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum InchiError {
    /// The C library returned a null InChI pointer.
    NullOutput,
    /// The C library returned an error or fatal code.
    LibError(String),
    /// The input string contained an interior NUL byte.
    InvalidInput(String),
    /// Aromatic bonds in the molecule could not be Kekulized.
    ///
    /// Occurs for some complex fused ring systems. The IUPAC C library
    /// requires explicit single/double/triple bonds; aromatic bonds must be
    /// converted first.
    KekulizationFailed(String),
}

impl std::fmt::Display for InchiError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NullOutput => write!(f, "InChI library returned null output"),
            Self::LibError(msg) => write!(f, "InChI library error: {msg}"),
            Self::InvalidInput(msg) => write!(f, "invalid InChI input: {msg}"),
            Self::KekulizationFailed(msg) => write!(f, "Kekulization failed: {msg}"),
        }
    }
}

impl std::error::Error for InchiError {}

/// The molecule RDKit 2026.03.1's `Chem.MolFromInchi(inchi)` builds before
/// its `removeHs`, sanitization and stereo perception: the IUPAC library's
/// `GetStructFromINCHI` output post-processed as RDKit's `InchiToMol` does
/// (see `chematic_smiles::rdkit_molecule_from_inchi_output`).
/// `chematic_smiles::rdkit_canonical_smiles` on the result gives
/// `Chem.MolToSmiles(Chem.MolFromInchi(inchi))`.
pub fn rdkit_mol_from_inchi(inchi: &str) -> Result<Molecule, InchiError> {
    let c_inchi = CString::new(inchi).map_err(|e| InchiError::InvalidInput(e.to_string()))?;
    let mut inchi_buf = c_inchi.into_bytes_with_nul();
    let mut options = [0 as c_char];
    let mut input = ffi::InchiInputInchi {
        sz_inchi: inchi_buf.as_mut_ptr() as *mut c_char,
        sz_options: options.as_mut_ptr(),
    };
    // SAFETY: all-zero is the documented initial state of the output struct.
    let mut output: ffi::InchiOutputStruct = unsafe { std::mem::zeroed() };
    // SAFETY: `input` points to live NUL-terminated buffers for the call;
    // `output` is freed below with the matching free function.
    let ret = unsafe { ffi::GetStructFromINCHI(&mut input, &mut output) };
    let result = if ret == 0 || ret == 1 {
        let n_atoms = output.num_atoms.max(0) as usize;
        let n_stereo = output.num_stereo0d.max(0) as usize;
        // SAFETY: on success the library allocated `num_atoms` atoms and
        // `num_stereo0D` stereo elements (or null pointers when zero).
        let atoms: &[ffi::InchiAtom] = if n_atoms == 0 || output.atom.is_null() {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(output.atom, n_atoms) }
        };
        let stereo: &[ffi::InchiStereo0D] = if n_stereo == 0 || output.stereo0d.is_null() {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(output.stereo0d, n_stereo) }
        };
        let out_atoms: Vec<chematic_smiles::InchiOutputAtom> = atoms
            .iter()
            .map(|a| {
                let name: Vec<u8> = a
                    .elname
                    .iter()
                    .take_while(|&&c| c != 0)
                    .map(|&c| c as u8)
                    .collect();
                let nb = a.num_bonds.max(0) as usize;
                chematic_smiles::InchiOutputAtom {
                    element: String::from_utf8_lossy(&name).into_owned(),
                    bonds: (0..nb.min(ffi::MAXVAL))
                        .map(|k| (a.neighbor[k] as usize, a.bond_type[k], a.bond_stereo[k]))
                        .collect(),
                    num_iso_h: a.num_iso_h,
                    isotopic_mass: a.isotopic_mass,
                    radical: a.radical,
                    charge: a.charge,
                }
            })
            .collect();
        let out_stereo: Vec<chematic_smiles::InchiOutputStereo0D> = stereo
            .iter()
            .map(|s| chematic_smiles::InchiOutputStereo0D {
                neighbor: s.neighbor,
                central_atom: s.central_atom,
                stereo_type: s.stereo_type,
                parity: s.parity,
            })
            .collect();
        chematic_smiles::rdkit_molecule_from_inchi_output(&out_atoms, &out_stereo)
            .map_err(|e| InchiError::LibError(e.to_string()))
    } else {
        let msg = if output.sz_message.is_null() {
            format!("GetStructFromINCHI returned {ret}")
        } else {
            // SAFETY: the library's message is NUL-terminated.
            unsafe { CStr::from_ptr(output.sz_message) }
                .to_string_lossy()
                .into_owned()
        };
        Err(InchiError::LibError(msg))
    };
    // SAFETY: frees exactly what `GetStructFromINCHI` allocated.
    unsafe { ffi::FreeStructFromINCHI(&mut output) };
    result
}

/// Generate a standard IUPAC InChI string using the vendored InChI C library.
///
/// Layers included: formula, connectivity (/c), hydrogen (/h), charge (/q if non-zero),
/// isotope (/i if present), tetrahedral stereo (/t, /m, /s) and E/Z double bond stereo (/b).
///
/// Preserves declared axial stereo of allenes. Returns an error for declared
/// axial stereo on longer cumulenes, or if conversion or the C library fails.
/// C library warnings are accepted as success (return code 1).
pub fn standard_inchi(mol: &Molecule) -> Result<String, InchiError> {
    generate_standard_inchi(mol, std::ptr::null(), None)
}

/// Standard InChI after RDKit-compatible SMILES hydrogen suppression.
///
/// This opt-in profile models the hydrogen-removal step of RDKit's default
/// SMILES reader. It is intended for comparisons where `mol` was parsed from
/// SMILES; it does not change [`standard_inchi`]'s graph-preserving behavior.
/// Sanitization failures and failed projections are returned as errors. This
/// does not promise parity for all other RDKit sanitization or stereo rules.
pub fn standard_inchi_rdkit_hydrogen_model(mol: &Molecule) -> Result<String, InchiError> {
    // Hydrogen suppression can erase the axial metadata before standard_inchi
    // sees it, so reject it on the original graph.
    reject_declared_axial_stereo(mol)?;
    if !mol.atoms().any(|(_, a)| a.element.atomic_number() == 1) {
        return standard_inchi(mol);
    }
    let model = chematic_smiles::rdkit_sanitized_model(mol)
        .map_err(|e| InchiError::InvalidInput(format!("RDKit hydrogen model: {e}")))?;
    if model.removed_h_neighbors.iter().all(|&n| n == 0) {
        return standard_inchi(mol);
    }
    let suppressed = chematic_smiles::rdkit_hydrogen_suppressed(mol).ok_or_else(|| {
        InchiError::InvalidInput("RDKit hydrogen model could not be projected".to_string())
    })?;
    standard_inchi(&suppressed)
}

/// Generate standard InChI from the port's sanitized RDKit SMILES model.
///
/// Unlike [`standard_inchi`], this opt-in profile can change the molecule's
/// hydrogen and aromatic-bond representation. It is intended for molecules
/// read from SMILES, not for preserving arbitrary file metadata. Failure to
/// sanitize or project the model is an error; parity is not guaranteed for
/// every input. The model does not preserve enhanced stereo groups,
/// atropisomer annotations or allene stereo. InChI equality does not establish
/// that such distinctions were represented. The input molecule is not modified.
pub fn standard_inchi_rdkit_smiles_model(mol: &Molecule) -> Result<String, InchiError> {
    // The model's projection does not represent an isolated hydrogen radical.
    // Its one-atom graph has no aromaticity, bonds or stereo to normalize.
    if mol.atom_count() == 1
        && mol
            .atoms()
            .all(|(_, a)| !a.wildcard && a.element.atomic_number() == 1)
    {
        chematic_smiles::rdkit_sanitized_model(mol)
            .map_err(|e| InchiError::InvalidInput(format!("RDKit SMILES model: {e}")))?;
        return standard_inchi(mol);
    }
    let model = chematic_smiles::rdkit_sanitized_molecule(mol)
        .map_err(|e| InchiError::InvalidInput(format!("RDKit SMILES model: {e}")))?;
    standard_inchi(&model)
}

/// [`standard_inchi`] with atom coordinates (Å, one per atom in index
/// order) passed to the InChI library as well, as RDKit and Open Babel do
/// for a molecule read from a file. The library then also finds the
/// double-bond stereo of bonds that only its own normalization makes
/// double (an aminopyridinium written as an iminopyridine) or that the
/// graph does not mark. Coordinates of the wrong length are ignored.
pub fn standard_inchi_with_positions(
    mol: &Molecule,
    positions: &[[f64; 3]],
) -> Result<String, InchiError> {
    generate_standard_inchi(mol, std::ptr::null(), Some(positions))
}

/// Generate a standard IUPAC InChI string with stereo perception suppressed
/// at generation time, via the InChI C API's own `SNon` option ("exclude
/// stereo" -- one of the options explicitly documented as compatible with
/// `GetStdINCHI`'s standard-format enforcement, unlike e.g. `/SRel`). This
/// clears the library's internal `REQ_MODE_STEREO` bit before any stereo
/// perception runs, so the returned string has no `/b`, `/t`, `/m`, or `/s`
/// layer at all -- **not** a full InChI string with those layers stripped
/// out afterward by this crate.
///
/// `pub(crate)`: used only by [`crate::dedup::IdentityPolicy::StereoIgnored`].
pub(crate) fn standard_inchi_no_stereo(mol: &Molecule) -> Result<String, InchiError> {
    generate_standard_inchi(mol, SNON_OPTION.as_ptr(), None)
}

/// A fallback model may change only aromatic bond representations. Keep all
/// atoms, explicit and implicit hydrogen counts, isotopes, charges and the
/// connectivity of the original graph. Unsupported stereo forms remain out
/// of scope; tetrahedral tags and bond directions are copied from the source.
fn aromatic_fallback_preserves_graph(original: &Molecule, model: &Molecule) -> bool {
    use chematic_core::{BondOrder, Chirality};
    if original.atom_count() != model.atom_count()
        || original.bond_count() != model.bond_count()
        || original.has_atropisomers()
        || !original.stereo_groups().is_empty()
    {
        return false;
    }
    for (idx, atom) in original.atoms() {
        let other = model.atom(idx);
        if atom.element.atomic_number() == 1
            || atom.wildcard
            || (atom.chirality != Chirality::None
                && (!atom.chirality.is_tetrahedral()
                    || original.stereo_neighbor_order(idx).is_none()))
            || original.is_allene_stereo(idx)
            || atom.element != other.element
            || atom.isotope != other.isotope
            || atom.charge != other.charge
            || atom
                .hydrogen_count
                .is_some_and(|h| other.hydrogen_count != Some(h))
            || original.implicit_hydrogen_count(idx) != model.implicit_hydrogen_count(idx)
        {
            return false;
        }
    }
    for (idx, bond) in original.bonds() {
        if original.bond_stereo_is_unspecified(idx) {
            return false;
        }
        let Some((_, other)) = model.bond_between(bond.atom1, bond.atom2) else {
            return false;
        };
        match bond.order {
            BondOrder::Aromatic
                if matches!(
                    other.order,
                    BondOrder::Single | BondOrder::Double | BondOrder::Aromatic
                ) => {}
            BondOrder::Single | BondOrder::Double | BondOrder::Triple
                if bond.order == other.order => {}
            BondOrder::Up | BondOrder::Down
                if matches!(
                    other.order,
                    BondOrder::Single | BondOrder::Up | BondOrder::Down
                ) => {}
            _ => return false,
        }
    }
    true
}

fn reject_declared_axial_stereo(mol: &Molecule) -> Result<(), InchiError> {
    if mol.atoms().any(|(idx, _)| mol.is_allene_stereo(idx)) {
        return Err(InchiError::InvalidInput(
            "standard InChI generation does not yet support declared allene/cumulene axial stereo"
                .into(),
        ));
    }
    Ok(())
}

/// Convert the input graph, falling back to RDKit-model bond orders only
/// when the original aromatic bonds cannot be kekulized.
fn inchi_input_atoms(
    mol: &Molecule,
) -> Result<(Vec<ffi::InchiAtom>, Vec<ffi::InchiStereo0D>), InchiError> {
    match convert::mol_to_inchi_atoms(mol) {
        Ok(result) => Ok(result),
        Err(ConvertError::KekulizationFailed(msg)) => {
            // Only attempt recovery after the ordinary path refused the graph.
            // The model can normalize or discard information; accept it only
            // where the index-preserving graph checks above succeed.
            chematic_smiles::with_rdkit_model_molecule(mol, |model| {
                if !aromatic_fallback_preserves_graph(mol, model) {
                    return None;
                }
                let model_kekule = chematic_core::kekulize(model).ok()?;
                let model_kekule = chematic_core::apply_kekule(model, &model_kekule);
                let mut bonds = chematic_core::KekuleResult::new();
                for (idx, bond) in mol.bonds() {
                    if bond.order == chematic_core::BondOrder::Aromatic {
                        let (_, target) = model_kekule.bond_between(bond.atom1, bond.atom2)?;
                        if !matches!(
                            target.order,
                            chematic_core::BondOrder::Single | chematic_core::BondOrder::Double
                        ) {
                            return None;
                        }
                        bonds.insert(idx, target.order);
                    }
                }
                // Apply only bond orders to the original graph. This copies
                // its stereo-neighbor order and direction side channels.
                let restored = chematic_core::apply_kekule(mol, &bonds);
                convert::mol_to_inchi_atoms(&restored).ok()
            })
            .ok_or(InchiError::KekulizationFailed(msg))
        }
    }
}

/// With coordinates the library reads E/Z from the drawing, so a double bond
/// declared unspecified has to say so (`INCHI_BOND_STEREO_DOUBLE_EITHER`).
/// The first `mol.atom_count()` atoms are the graph atoms in index order.
fn mark_open_double_bonds(mol: &Molecule, atoms: &mut [ffi::InchiAtom]) {
    const DOUBLE_EITHER: i8 = 3;
    for (idx, bond) in mol.bonds() {
        if !mol.bond_stereo_is_unspecified(idx) {
            continue;
        }
        let ends = [bond.atom1.0 as usize, bond.atom2.0 as usize];
        for (from, to) in [(ends[0], ends[1]), (ends[1], ends[0])] {
            let atom = &mut atoms[from];
            let listed = atom.num_bonds.max(0) as usize;
            if let Some(k) = atom.neighbor[..listed]
                .iter()
                .position(|&n| n as usize == to)
            {
                atom.bond_stereo[k] = DOUBLE_EITHER;
            }
        }
    }
}

/// Give each hydrogen added for a stereocentre (the atoms past the graph's)
/// a 3D position away from the centre's other neighbours. Left at the origin
/// it would decide the parity in place of the geometry.
fn place_added_hydrogens(atoms: &mut [ffi::InchiAtom], graph_atoms: usize) {
    if atoms.iter().take(graph_atoms).all(|a| a.z == 0.0) {
        return;
    }
    for h in graph_atoms..atoms.len() {
        let centre = atoms[h].neighbor[0] as usize;
        let origin = [atoms[centre].x, atoms[centre].y, atoms[centre].z];
        let mut away = [0.0f64; 3];
        for (i, a) in atoms.iter().take(graph_atoms).enumerate() {
            let listed = |x: &ffi::InchiAtom, n: usize| {
                x.neighbor[..x.num_bonds.max(0) as usize].contains(&(n as i16))
            };
            if i == centre || !(listed(a, centre) || listed(&atoms[centre], i)) {
                continue;
            }
            let v = [a.x - origin[0], a.y - origin[1], a.z - origin[2]];
            let length = v.iter().map(|c| c * c).sum::<f64>().sqrt();
            if length > 0.0 {
                for (sum, c) in away.iter_mut().zip(v) {
                    *sum -= c / length;
                }
            }
        }
        let length = away.iter().map(|c| c * c).sum::<f64>().sqrt();
        // A flat centre leaves no side to take; the parity stays undefined.
        let scale = if length > 1e-6 { 1.0 / length } else { 0.0 };
        atoms[h].x = origin[0] + away[0] * scale;
        atoms[h].y = origin[1] + away[1] * scale;
        atoms[h].z = origin[2] + away[2] * scale;
    }
}

/// Shared worker behind [`standard_inchi`] and [`standard_inchi_no_stereo`].
/// `options` is either null (default: full stereo) or a NUL-terminated
/// options string understood by the InChI C library's option parser.
fn generate_standard_inchi(
    mol: &Molecule,
    options: *const c_char,
    positions: Option<&[[f64; 3]]>,
) -> Result<String, InchiError> {
    // InChI has no dummy atom. A wildcard holds a placeholder carbon, which
    // must not reach the library as a real one.
    if mol.atoms().any(|(_, a)| a.wildcard) {
        return Err(InchiError::InvalidInput(
            "standard InChI is not defined for wildcard (*) atoms".into(),
        ));
    }
    if options.is_null()
        && mol
            .atoms()
            .any(|(idx, _)| mol.is_allene_stereo(idx) && convert::allene_stereo(mol, idx).is_none())
    {
        return Err(InchiError::InvalidInput(
            "standard InChI generation does not support this declared allene/cumulene axial stereo"
                .into(),
        ));
    }
    let cleaned = convert::rdkit_halogen_oxo_cleanup(mol);
    let mol = cleaned.as_ref().unwrap_or(mol);
    let reverted = convert::rdkit_reverse_cleanup(mol);
    let mol = reverted.as_ref().unwrap_or(mol);
    let (mut atoms, mut stereo) = inchi_input_atoms(mol)?;
    // The first `atom_count` InChI atoms are the graph atoms in index order.
    if let Some(p) = positions.filter(|p| p.len() == mol.atom_count()) {
        for (a, q) in atoms.iter_mut().zip(p) {
            [a.x, a.y, a.z] = *q;
        }
        place_added_hydrogens(&mut atoms, p.len());
        mark_open_double_bonds(mol, &mut atoms);
    }

    generate_from_input(&mut atoms, &mut stereo, options)
}

/// Generate Standard InChI from an unperceived connection table and its
/// source-order coordinates. Up/Down mean wedges at atom1, not SMILES
/// directions. Stereo comes from the drawing only. No tetrahedral tags,
/// 0D parities or RDKit cleanup are applied. Use standard_inchi for SMILES.
/// An absent hydrogen count requests native inference. Pass one radical
/// code per atom (0 none, 1 singlet, 2 doublet, 3 triplet). Aromatic bonds
/// are passed as alternating bonds. Unsupported bond orders return an error.
pub fn standard_inchi_from_drawing(
    mol: &Molecule,
    positions: &[[f64; 3]],
    radicals: &[u8],
) -> Result<String, InchiError> {
    use chematic_core::BondOrder;
    let invalid = |msg: &str| InchiError::InvalidInput(msg.into());
    if radicals.len() != mol.atom_count()
        || radicals.iter().any(|&r| r > 3)
        || mol.atom_count() > 32766
        || mol.atom_count() != positions.len()
        || positions.iter().flatten().any(|v| !v.is_finite())
    {
        return Err(invalid(
            "invalid drawing size, coordinates or radical codes",
        ));
    }
    let mut atoms = Vec::with_capacity(mol.atom_count());
    for ((idx, atom), &[x, y, z]) in mol.atoms().zip(positions) {
        if atom.wildcard || mol.degree(idx) > ffi::MAXVAL {
            return Err(invalid("unsupported atom or degree in drawing"));
        }
        let mut a = ffi::InchiAtom {
            x,
            y,
            z,
            radical: radicals[idx.0 as usize] as i8,
            charge: atom.charge,
            ..Default::default()
        };
        for (slot, byte) in a.elname.iter_mut().zip(atom.element.symbol().bytes()) {
            *slot = byte as c_char;
        }
        a.num_iso_h[0] = match atom.hydrogen_count {
            Some(h) => {
                i8::try_from(h).map_err(|_| invalid("hydrogen count exceeds InChI range"))?
            }
            None => -1,
        };
        if let Some(mass) = atom.isotope.filter(|&m| m != 0) {
            a.isotopic_mass =
                i16::try_from(mass).map_err(|_| invalid("isotope exceeds InChI range"))?;
        }
        atoms.push(a);
    }
    for (idx, b) in mol.bonds() {
        let unknown = mol.bond_stereo_is_unspecified(idx);
        let (order, stereo) = match b.order {
            BondOrder::Single => (1, if unknown { 4 } else { 0 }),
            BondOrder::Up => (1, 1),
            BondOrder::Down => (1, 6),
            BondOrder::Double => (2, if unknown { 3 } else { 0 }),
            BondOrder::Triple => (3, 0),
            BondOrder::Aromatic => (4, 0),
            _ => return Err(invalid("unsupported drawing bond")),
        };
        // InChI accepts one adjacency per edge. Keep the narrow end first.
        let a = &mut atoms[b.atom1.0 as usize];
        let i = a.num_bonds as usize;
        a.neighbor[i] = b.atom2.0 as i16;
        a.bond_type[i] = order;
        a.bond_stereo[i] = stereo;
        a.num_bonds += 1;
    }
    generate_from_input(&mut atoms, &mut [], std::ptr::null())
}

fn generate_from_input(
    atoms: &mut [ffi::InchiAtom],
    stereo: &mut [ffi::InchiStereo0D],
    options: *const c_char,
) -> Result<String, InchiError> {
    // Guard: InChI is not defined for molecules with no heavy atoms (e.g. [H][H]).
    // The C library returns NullOutput for num_atoms=0; return a clean error instead.
    if atoms.is_empty() {
        return Err(InchiError::InvalidInput(
            "molecule has no heavy atoms; InChI is not defined for pure-hydrogen molecules"
                .to_string(),
        ));
    }

    // The InChI C library uses i16 (AT_NUM / signed short) for atom counts.
    // Guard against silent wrapping: i16::MAX = 32767, but the library rejects
    // anything above its internal NORMALLY_ALLOWED_INP_MAX_ATOMS (1024 by default)
    // anyway. We check here so the error is a clean Rust Err rather than UB.
    if atoms.len() > 32766 {
        return Err(InchiError::InvalidInput(format!(
            "molecule has {} heavy atoms; InChI C library maximum is 32766",
            atoms.len()
        )));
    }

    let mut input = InchiInput {
        atom: atoms.as_mut_ptr(), // non-empty guaranteed by the guard above
        stereo0d: if stereo.is_empty() {
            std::ptr::null_mut()
        } else {
            stereo.as_mut_ptr()
        },
        options,
        num_atoms: atoms.len() as i16,
        num_stereo0d: stereo.len() as i16,
    };

    let mut output = InchiOutput {
        sz_inchi: std::ptr::null_mut(),
        sz_aux_info: std::ptr::null_mut(),
        sz_message: std::ptr::null_mut(),
        sz_log: std::ptr::null_mut(),
    };

    // SAFETY: `input` and `output` are valid; we free `output` before returning.
    let ret = unsafe { GetStdINCHI(&mut input, &mut output) };

    // ret: 0=OK, 1=warning (both success), 2=error, 3=fatal
    if ret > 1 {
        let msg = if output.sz_message.is_null() {
            String::from("unknown error")
        } else {
            unsafe {
                CStr::from_ptr(output.sz_message)
                    .to_string_lossy()
                    .into_owned()
            }
        };
        unsafe { FreeStdINCHI(&mut output) };
        return Err(InchiError::LibError(msg));
    }

    if output.sz_inchi.is_null() {
        unsafe { FreeStdINCHI(&mut output) };
        return Err(InchiError::NullOutput);
    }

    let inchi = unsafe {
        CStr::from_ptr(output.sz_inchi)
            .to_string_lossy()
            .into_owned()
    };
    unsafe { FreeStdINCHI(&mut output) };
    Ok(inchi)
}

/// Compute the standard 27-character InChIKey from a standard InChI string.
pub fn standard_inchi_key(inchi_str: &str) -> Result<String, InchiError> {
    let c_inchi = CString::new(inchi_str).map_err(|e| InchiError::InvalidInput(e.to_string()))?;

    // 27 characters + null terminator = 28 bytes.
    let mut key_buf = vec![0 as c_char; 28];

    // SAFETY: `c_inchi` is valid; `key_buf` is 28 bytes as required.
    let ret = unsafe { GetStdINCHIKeyFromStdINCHI(c_inchi.as_ptr(), key_buf.as_mut_ptr()) };

    if ret != 0 {
        return Err(InchiError::LibError(format!(
            "GetStdINCHIKeyFromStdINCHI returned error code {ret}"
        )));
    }

    let key = unsafe {
        CStr::from_ptr(key_buf.as_ptr())
            .to_string_lossy()
            .into_owned()
    };
    Ok(key)
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    fn mol(s: &str) -> Molecule {
        parse(s).unwrap_or_else(|e| panic!("parse {s:?}: {e}"))
    }

    #[test]
    fn aromatic_recovery_rejects_graph_and_stereo_changes() {
        use chematic_core::{AtomIdx, BondIdx, BondOrder, Chirality, MoleculeBuilder};
        let original = mol("c1ccccc1");
        assert!(aromatic_fallback_preserves_graph(&original, &original));
        let kekule = chematic_core::kekulize(&original).unwrap();
        let changed = chematic_core::apply_kekule(&original, &kekule);
        assert!(aromatic_fallback_preserves_graph(&original, &changed));
        // A single isolated double bond changes the inferred H counts and is
        // not a valid graph-preserving conversion of the whole aromatic ring.
        let mut changed = original.clone();
        changed.set_bond_order(BondIdx(0), BondOrder::Double);
        assert!(!aromatic_fallback_preserves_graph(&original, &changed));
        let mut changed = original.clone();
        changed.remove_bond(BondIdx(0));
        assert!(!aromatic_fallback_preserves_graph(&original, &changed));
        let mut builder = MoleculeBuilder::from_molecule(&original);
        builder.set_atom_hydrogen_count(AtomIdx(0), Some(0));
        assert!(!aromatic_fallback_preserves_graph(
            &original,
            &builder.build()
        ));
        let mut builder = MoleculeBuilder::from_molecule(&original);
        builder.set_atom_charge(AtomIdx(0), 1);
        assert!(!aromatic_fallback_preserves_graph(
            &original,
            &builder.build()
        ));
        let mut stereo = original.clone();
        stereo.set_chirality(AtomIdx(0), Chirality::Clockwise);
        assert!(!aromatic_fallback_preserves_graph(&stereo, &stereo));
        let mut direction = original.clone();
        direction.set_bond_direction(BondIdx(0), BondOrder::Up);
        assert!(aromatic_fallback_preserves_graph(&direction, &direction));
        let mut unspecified = original.clone();
        unspecified.set_bond_stereo_unspecified(BondIdx(0));
        assert!(!aromatic_fallback_preserves_graph(
            &unspecified,
            &unspecified
        ));
        let labelled = mol("[13c]1ccccc1");
        assert!(!aromatic_fallback_preserves_graph(&labelled, &original));
        let mut axial = original.clone();
        axial.set_atropisomer(
            BondIdx(0),
            chematic_core::bond::Atropisomer {
                references: [AtomIdx(5), AtomIdx(2)],
                clockwise: true,
            },
        );
        assert!(!aromatic_fallback_preserves_graph(&axial, &axial));
        let with_h = mol("[H]c1ccccc1");
        assert!(!aromatic_fallback_preserves_graph(&with_h, &with_h));
        // A sanitized model may aromatize an explicitly single ring bond.
        // The fallback must reject it independently of whether a future core
        // Kekulé matcher can handle the source graph without falling back.
        let explicit_single = mol("c1cc-ncc1");
        chematic_smiles::with_rdkit_model_molecule(&explicit_single, |model| {
            assert!(!aromatic_fallback_preserves_graph(&explicit_single, model));
        });
    }

    #[test]
    fn aromatic_recovery_respects_inchi_no_stereo_option() {
        let molecule = mol(r"C(/n1:C:ncc1)([se]1c(cccc1)OCC(C)C)=C(/CN(C)C)C");
        let with_stereo = standard_inchi(&molecule).unwrap();
        let without_stereo = standard_inchi_no_stereo(&molecule).unwrap();
        assert!(with_stereo.contains("/b18-16+"));
        assert!(!without_stereo.contains("/b"));
    }

    /// `standard_inchi_no_stereo` must produce a string with no `/b`, `/t`,
    /// `/m`, or `/s` layer at all (generation-time suppression), not the
    /// full string with those layers cut out afterward -- there is no
    /// string-splitting/substring-removal step anywhere in this function.
    #[test]
    fn no_stereo_generation_omits_all_stereo_layers() {
        // (E)-but-2-ene: standard_inchi has a /b layer.
        let ez = mol("C/C=C/C");
        let full = standard_inchi(&ez).unwrap();
        assert!(full.contains("/b"), "sanity: full InChI has /b: {full}");
        let no_stereo = standard_inchi_no_stereo(&ez).unwrap();
        for tag in ["/b", "/t", "/m", "/s"] {
            assert!(
                !no_stereo.contains(tag),
                "SNon output must have no {tag} layer: {no_stereo}"
            );
        }

        // L-alanine: standard_inchi has /t (+ /m/s).
        let ala = mol("N[C@@H](C)C(=O)O");
        let full = standard_inchi(&ala).unwrap();
        assert!(full.contains("/t"), "sanity: full InChI has /t: {full}");
        let no_stereo = standard_inchi_no_stereo(&ala).unwrap();
        for tag in ["/b", "/t", "/m", "/s"] {
            assert!(
                !no_stereo.contains(tag),
                "SNon output must have no {tag} layer: {no_stereo}"
            );
        }
    }

    /// An E/Z pair must produce byte-identical output under `SNon`
    /// generation (both entirely lack stereo now), even though their full
    /// `standard_inchi` output differs.
    #[test]
    fn no_stereo_generation_collapses_ez_pair() {
        let e = mol("C/C=C/C");
        let z = mol("C/C=C\\C");
        assert_ne!(standard_inchi(&e).unwrap(), standard_inchi(&z).unwrap());
        assert_eq!(
            standard_inchi_no_stereo(&e).unwrap(),
            standard_inchi_no_stereo(&z).unwrap()
        );
    }

    /// Same, for an enantiomer pair (tetrahedral stereo).
    #[test]
    fn no_stereo_generation_collapses_enantiomer_pair() {
        let l = mol("N[C@@H](C)C(=O)O");
        let d = mol("N[C@H](C)C(=O)O");
        assert_ne!(standard_inchi(&l).unwrap(), standard_inchi(&d).unwrap());
        assert_eq!(
            standard_inchi_no_stereo(&l).unwrap(),
            standard_inchi_no_stereo(&d).unwrap()
        );
    }

    /// Non-stereo layers (formula, connectivity, H, isotope) must be
    /// unaffected by `SNon` -- it suppresses stereo perception only.
    #[test]
    fn no_stereo_generation_preserves_non_stereo_layers() {
        let d4 = mol("[2H]C([2H])([2H])[2H]");
        let full = standard_inchi(&d4).unwrap();
        let no_stereo = standard_inchi_no_stereo(&d4).unwrap();
        assert!(full.contains("/i1D4"), "sanity: {full}");
        assert!(
            no_stereo.contains("/i1D4"),
            "isotope layer must survive SNon: {no_stereo}"
        );
    }
}

// Tests a symbol and a fix of the vendored sources.
#[cfg(all(test, not(chematic_system_inchi)))]
mod cell_index_tests;

#[cfg(test)]
mod open_double_bond_tests {
    use super::*;

    #[test]
    fn positions_do_not_give_an_open_double_bond_a_parity() {
        let mut mol = chematic_smiles::parse("CC=CC").unwrap();
        let double = mol
            .bonds()
            .find(|(_, b)| b.order == chematic_core::BondOrder::Double)
            .map(|(i, _)| i)
            .unwrap();
        let positions = [
            [0.0, 0.0, 0.0],
            [1.3, 0.75, 0.0],
            [2.6, 0.0, 0.0],
            [3.9, 0.75, 0.0],
        ];
        let drawn = standard_inchi_with_positions(&mol, &positions).unwrap();
        assert!(drawn.contains("/b"), "{drawn}");
        mol.set_bond_stereo_unspecified(double);
        let open = standard_inchi_with_positions(&mol, &positions).unwrap();
        assert!(!open.contains("/b") || open.ends_with('?'), "{open}");
    }
}
