//! `MolStandardize::TautomerEnumerator` (RDKit 2026.03.1 `Tautomer.cpp`,
//! `TautomerCatalog/tautomerTransforms.in`) with the default
//! `CleanupParameters`: `enumerate`, `canonicalize` (`pickCanonical` with
//! `TautomerScoringFunctions::scoreTautomer`) and the scoring functions.
//!
//! The enumeration walks RDKit's `std::map<std::string, Tautomer>` (keyed by
//! canonical SMILES) the way RDKit does, including entries inserted ahead
//! of or behind the iterator, so the transforms run in the same order and
//! the `maxTransforms`/`maxTautomers` limits cut at the same place.

use std::collections::{BTreeMap, HashMap};
use std::ops::Bound::{Excluded, Unbounded};
use std::sync::OnceLock;

mod written;

use super::kekulize::{CANT_KEKULIZE, kekulize_full};
use super::mol::{Atom, Bond, BondStereo, BondType, ChiralTag, Mol};
use super::rank::rank_mol_atoms;
use super::sanitize::{adjust_hs, set_conjugation, set_hybridization};
use super::smarts_match::{self, Query, QuerySet, SignatureBits};
use super::stereo::{is_atom_bridgehead, legacy_stereo_perception};
use super::{RdkitSmilesError, RdkitSmilesParams, aromaticity, write};

/// `defaults::defaultTautomerTransforms`: name, SMARTS, bond types,
/// charges.
const TRANSFORMS: [(&str, &str, &str, &str); 37] = [
    (
        "1,3 (thio)keto/enol f",
        "[CX4!H0R{0-2}]-[C;z{1-2}]=[O,S,Se,Te;X1]",
        "",
        "",
    ),
    (
        "1,3 (thio)keto/enol r",
        "[O,S,Se,Te;X2!H0]-[#6;z{1-2}]=[C,cz{0-1}R{0-1}]",
        "",
        "",
    ),
    (
        "1,5 (thio)keto/enol f",
        "[CX4z0,NX3;!H0]-[C]=[C][Cz1H0]=[O,S,Se,Te;X1]",
        "",
        "",
    ),
    (
        "1,5 (thio)keto/enol r",
        "[O,S,Se,Te;X2!H0]-[Cz1H0]=[C]-[C]=[Cz0,N]",
        "",
        "",
    ),
    (
        "aliphatic imine f",
        "[CX4R{0-2}!H0]-[Cz1]=[NX2;N!H0,$(N-a)]",
        "",
        "",
    ),
    (
        "aliphatic imine r",
        "[NX3;NH2,$([NH1]-a)]-[C;z{1-2}]=[CX3]",
        "",
        "",
    ),
    ("special imine f", "[Nz0!H0]-[C]=[Cz0X3R0]", "", ""),
    ("special imine r", "[Cz0R0X4!H0]-[c]=[nz0]", "", ""),
    (
        "special imine r2",
        "[Cz0R0X4!H0]-[cr6](=[cr6])-[nr6H0z0]",
        "==-",
        "",
    ),
    (
        "1,3 aromatic heteroatom H shift f",
        "[#7+0!H0]-[#6R1]=[O,#7X2+0]",
        "",
        "",
    ),
    (
        "1,3 aromatic heteroatom H shift ",
        "[O,#7+0;!H0]-[#6R1]=[#7+0X2]",
        "",
        "",
    ),
    (
        "1,3 heteroatom H shift",
        "[#7+0,S,O,Se,Te;!H0]-[#7X2,#6,#15X3H0]=[#7+0,#16,#8,Se,Te]",
        "",
        "",
    ),
    (
        "1,5 aromatic heteroatom H shift",
        "[#7+0,#16,#8;!H0]-[#6,#7]=[#6]-[#6,#7]=[#7+0,#16,#8;H0]",
        "",
        "",
    ),
    (
        "1,5 aromatic heteroatom H shift ",
        "[#7+0,#16,#8,Se,Te;!H0]-[#6,nX2]=[#6,nX2]-[#6,#7X2]=[#7X2+0,S,O,Se,Te]",
        "",
        "",
    ),
    (
        "1,5 aromatic heteroatom H shift r",
        "[#7+0,S,O,Se,Te;!H0]-[#6,#7X2]=[#6,nX2]-[#6,nX2]=[#7+0,#16,#8,Se,Te]",
        "",
        "",
    ),
    (
        "1,7 aromatic heteroatom H shift f",
        "[#7+0,#8,#16,Se,Te;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6]-[#6,#7X2]=[#7X2+0,S,O,Se,Te,Cz0X3]",
        "",
        "",
    ),
    (
        "1,7 aromatic heteroatom H shift r",
        "[#7+0,S,O,Se,Te,Cz0X4;!H0]-[#6,#7X2]=[#6]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[NX2,S,O,Se,Te]",
        "",
        "",
    ),
    (
        "1,9 aromatic heteroatom H shift f",
        "[#7+0,O;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#7+0,O]",
        "",
        "",
    ),
    (
        "1,11 aromatic heteroatom H shift f",
        "[#7+0,O;!H0]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#6,nX2]-[#6,nX2]=[#7X2+0,O]",
        "",
        "",
    ),
    (
        "furanone f",
        "[O,S,N;!H0]-[#6z2r5]=,:[#6X3r5;$([#6]([#6;r5])=,:[#6X3r5])]",
        "",
        "",
    ),
    (
        "furanone r",
        "[#6r5!H0;$([#6]([#6r5])[#6r5])][#6z2r5]=[O,S,N]",
        "",
        "",
    ),
    ("keten/ynol f", "[C!H0]=[C]=[O,S,Se,Te;X1]", "#-", ""),
    ("keten/ynol r", "[O,S,Se,Te;!H0X2]-[C]#[C]", "==", ""),
    (
        "ionic nitro/aci-nitro f",
        "[C!H0]-[N+;$([N][O-])]=[O]",
        "",
        "",
    ),
    (
        "ionic nitro/aci-nitro r",
        "[O!H0]-[N+;$([N][O-])]=[C]",
        "",
        "",
    ),
    ("oxim/nitroso f", "[O!H0]-[Nz1]=[C]", "", ""),
    ("oxim/nitroso r", "[C!H0]-[Nz1]=[O]", "", ""),
    (
        "oxim/nitroso via phenol f",
        "[O!H0]-[N]=[C]-[C]=[C]-[C]=[OH0]",
        "",
        "",
    ),
    (
        "oxim/nitroso via phenol r",
        "[O!H0]-[c]=,:[c][c]=,:[c]-[N]=[OH0]",
        "",
        "",
    ),
    ("cyano/iso-cyanic acid f", "[O!H0]-[C]#[N]", "==", ""),
    ("cyano/iso-cyanic acid r", "[N!H0]=[C]=[O]", "#-", ""),
    (
        "formamidinesulfinic acid f",
        "[O,N;!H0]-[C]=[S,Se,Te;v6]=[O]",
        "=--",
        "",
    ),
    (
        "formamidinesulfinic acid r",
        "[O!H0]-[S,Se,Te;v4]-[C]=[O,N]",
        "==-",
        "",
    ),
    ("isocyanide f", "[C-0!H0]#[N+0]", "#", "-+"),
    ("isocyanide r", "[N+!H0]#[C-]", "#", "-+"),
    ("phosphonic acid f", "[OH]-[PX3H0]", "=", ""),
    ("phosphonic acid r", "[PX4H]=[O]", "-", ""),
];

/// `TautomerTransform`.
struct Transform {
    bond_types: Vec<BondType>,
    charges: Vec<i32>,
}

/// The transforms and, at the same indices, their SMARTS.
fn transforms() -> &'static (Vec<Transform>, QuerySet) {
    static T: OnceLock<(Vec<Transform>, QuerySet)> = OnceLock::new();
    T.get_or_init(|| {
        let queries = QuerySet::new(TRANSFORMS.iter().map(|t| smarts_match::parse(t.1)));
        let transforms = TRANSFORMS
            .iter()
            .map(|&(_, _, bonds, charges)| Transform {
                // `stringToBondType`
                bond_types: bonds
                    .chars()
                    .filter_map(|c| match c {
                        '-' => Some(BondType::Single),
                        '=' => Some(BondType::Double),
                        '#' => Some(BondType::Triple),
                        ':' => Some(BondType::Aromatic),
                        _ => None,
                    })
                    .collect(),
                // `stringToCharge`
                charges: charges
                    .chars()
                    .map(|c| match c {
                        '+' => 1,
                        '0' => 0,
                        '-' => -1,
                        _ => panic!("Charge symbol not recognised."),
                    })
                    .collect(),
            })
            .collect();
        (transforms, queries)
    })
}

/// `getDefaultTautomerScoreSubstructs`: SMARTS and score.
const SCORE_TERMS: [(&str, i32); 12] = [
    ("[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]", 25),
    ("[#6]=[N][OH]", 4),
    ("[#6]=,:[#8]", 2),
    ("[#7]=,:[#8]", 2),
    ("[#15]=,:[#8]", 2),
    ("[C]=[!#1;!#6]", 1),
    ("[C](=[!#1;!#6])[!#1;!#6]", 2),
    ("[c]=!@[N]", -1),
    ("[CX4H3]", 1),
    ("[#7]C(=[NR0])[#7H0]", 1),
    ("[#7;R][#6;R]([N])=[#7;R]", 2),
    ("[#6]=[N+]([O-])[OH]", -4),
];

/// The SMARTS of [`SCORE_TERMS`].
fn score_terms() -> &'static QuerySet {
    static T: OnceLock<QuerySet> = OnceLock::new();
    T.get_or_init(|| QuerySet::new(SCORE_TERMS.iter().map(|t| smarts_match::parse(t.0))))
}

/// The score of the given [`SCORE_TERMS`] in `mol`.
fn score_terms_in(mol: &Mol, known: &mut SignatureBits, terms: impl Iterator<Item = usize>) -> i32 {
    let matcher = score_terms().on(mol, known);
    terms
        .map(|i| matcher.substruct_match(i).len() as i32 * SCORE_TERMS[i].1)
        .sum()
}

/// RDKit 2026.09 `SubstructTerm` pre-screen of each default term, in
/// [`SCORE_TERMS`] order: the atomic numbers that must be present and a
/// bond-order-agnostic SMARTS that must match the input (`""`: none).
const SCORE_TERM_SCREENS: [(&[u8], &str); 12] = [
    (&[6], "[#6]1(~[#6]~[#6]~[#6](~[#6]~[#6]~1)~[N,S,O])~[N,S,O]"),
    (&[6, 7, 8], "[#6]~[#7]~[#8]"),
    (&[6, 8], "[#6]~[#8]"),
    (&[7, 8], "[#7]~[#8]"),
    (&[15, 8], "[#15]~[#8]"),
    (&[6], "[C]~[!#1;!#6]"),
    (&[6], "[C](~[!#1;!#6])~[!#1;!#6]"),
    (&[6, 7], "[c]~[N]"),
    (&[6], ""),
    (&[6, 7], "[#7]~[#6]~[#7]"),
    (&[6, 7], "[#7]~[#6](~[N])~[#7]"),
    (&[6, 7, 8], "[#6]~[#7](~[#8])~[#8]"),
];

fn score_term_screens() -> &'static [Option<Query>] {
    static T: OnceLock<Vec<Option<Query>>> = OnceLock::new();
    T.get_or_init(|| {
        SCORE_TERM_SCREENS
            .iter()
            .map(|&(_, s)| (!s.is_empty()).then(|| smarts_match::parse(s)))
            .collect()
    })
}

/// RDKit 2026.09 `getRelevantSubstructTermIndices`: the default terms whose
/// elements are all present in `mol` and whose connectivity screen matches
/// it. `canonicalize` scores tautomers with these terms only, as RDKit's
/// `makeOptimizedScorer` does (so `[c]=!@[N]` never counts for an input
/// without aromatic carbon, even when a tautomer has one).
fn relevant_score_terms(mol: &Mol) -> Vec<usize> {
    let present: std::collections::HashSet<u32> = mol.atoms.iter().map(|a| a.anum).collect();
    let screens = score_term_screens();
    (0..SCORE_TERMS.len())
        .filter(|&i| {
            SCORE_TERM_SCREENS[i]
                .0
                .iter()
                .all(|&z| present.contains(&u32::from(z)))
                && screens[i]
                    .as_ref()
                    .is_none_or(|q| !smarts_match::substruct_match(q, mol).is_empty())
        })
        .collect()
}

/// `makeOptimizedScorer(input)` applied to `mol`.
fn score_tautomer_filtered(mol: &Mol, known: &mut SignatureBits, terms: &[usize]) -> i32 {
    let substructs = score_terms_in(mol, known, terms.iter().copied());
    score_rings(mol) + substructs + score_hetero_hs(mol)
}

/// RDKit 2026.09 `detail::countSpecifiedStereo`: chiral-tagged atoms plus
/// double bonds with stereo beyond `STEREOANY`.
fn count_specified_stereo(mol: &Mol) -> usize {
    mol.atoms
        .iter()
        .filter(|a| a.chiral != ChiralTag::Unspecified)
        .count()
        + mol
            .bonds
            .iter()
            .filter(|b| b.stereo > BondStereo::Any)
            .count()
}

/// `TautomerScoringFunctions::scoreRings`.
pub(crate) fn score_rings(mol: &Mol) -> i32 {
    let mut score = 0;
    let Some(ri) = mol.rings.as_ref() else {
        return 0;
    };
    for bring in &ri.bond_rings {
        let mut all_c = true;
        let mut all_aromatic = true;
        for &b in bring {
            let bond = &mol.bonds[b];
            if !bond.aromatic {
                all_aromatic = false;
                break;
            }
            if mol.atoms[bond.begin].anum != 6 || mol.atoms[bond.end].anum != 6 {
                all_c = false;
            }
        }
        if all_aromatic {
            score += 100;
            if all_c {
                score += 150;
            }
        }
    }
    score
}

/// `TautomerScoringFunctions::scoreSubstructs` with the default terms.
pub(crate) fn score_substructs(mol: &Mol) -> i32 {
    score_terms_in(mol, &mut SignatureBits::new(), 0..SCORE_TERMS.len())
}

/// `TautomerScoringFunctions::scoreHeteroHs`.
pub(crate) fn score_hetero_hs(mol: &Mol) -> i32 {
    let mut score = 0;
    for a in 0..mol.atoms.len() {
        if matches!(mol.atoms[a].anum, 15 | 16 | 34 | 52) {
            score -= mol.total_num_hs(a) as i32;
        }
    }
    score
}

/// `TautomerScoringFunctions::scoreTautomer`.
pub(crate) fn score_tautomer(mol: &Mol) -> i32 {
    score_rings(mol) + score_substructs(mol) + score_hetero_hs(mol)
}

/// `TautomerEnumeratorStatus`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RdkitTautomerStatus {
    Completed = 0,
    MaxTautomersReached = 1,
    MaxTransformsReached = 2,
    Canceled = 3,
}

/// `Tautomer`.
pub(crate) struct Tautomer {
    pub mol: Mol,
    kekulized: Mol,
    n_modified_atoms: usize,
    n_modified_bonds: usize,
    done: bool,
    /// `_StereochemDone` is a non-computed property (see [`smiles`]).
    flag_kept: bool,
}

/// `TautomerEnumeratorResult`.
pub(crate) struct EnumerateResult {
    /// `d_tautomers`: canonical SMILES (as stored) to tautomer.
    pub tautomers: BTreeMap<String, Tautomer>,
    pub status: RdkitTautomerStatus,
    pub modified_atoms: Vec<bool>,
    pub modified_bonds: Vec<bool>,
}

/// The enumerator's settings (`CleanupParameters` defaults).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Settings {
    pub max_tautomers: usize,
    pub max_transforms: usize,
    pub reassign_stereo: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            max_tautomers: 1000,
            max_transforms: 1000,
            reassign_stereo: true,
        }
    }
}

/// `MolToSmiles(mol)`; `flag_kept`: the molecule's `_StereochemDone` is a
/// non-computed property (set by `setTautomerStereoAndIsoHs` without
/// `reassignStereo`), which edited fragment copies keep.
fn smiles(mol: &Mol, flag_kept: bool) -> Result<String, RdkitSmilesError> {
    if flag_kept {
        write::mol_to_smiles_flag_kept(mol, &RdkitSmilesParams::default())
    } else {
        write::mol_to_smiles(mol, &RdkitSmilesParams::default())
    }
}

/// `MolOps::Kekulize(mol, markAtomsBonds=false, canonical=true)`.
fn kekulize_canonical(mol: &mut Mol) -> Result<(), RdkitSmilesError> {
    let ranks = rank_mol_atoms(mol);
    kekulize_full(mol, Some(&ranks), false)
}

/// Whether bond `b` of `taut` counts as a ring bond for the bond stereo
/// contract.
fn is_ring_bond(taut: &Mol, b: usize) -> bool {
    let bond = &taut.bonds[b];
    taut.num_bond_rings(b) != 0
        || (taut.num_atom_rings(bond.begin) != 0 && taut.num_atom_rings(bond.end) != 0)
}

/// `TautomerEnumerator::setTautomerStereoAndIsoHs` with
/// `removeSp3Stereo=removeBondStereo=removeIsotopicHs=true`.
fn set_tautomer_stereo(
    mol: &Mol,
    taut: &mut Mol,
    modified_atoms: &[bool],
    modified_bonds: &[bool],
    reassign_stereo: bool,
) -> bool {
    let mut modified = false;
    for a in 0..mol.atoms.len() {
        if !modified_atoms[a] {
            continue;
        }
        let t = &mut taut.atoms[a];
        modified |= t.chiral != ChiralTag::Unspecified;
        t.chiral = ChiralTag::Unspecified;
        t.chiral_perm = 0;
        t.cip_code = None;
    }
    for b in 0..mol.bonds.len() {
        if !modified_bonds[b] {
            continue;
        }
        let mut clear_dirs = Vec::new();
        let bond = &mol.bonds[b];
        if bond.bt == BondType::Double && bond.stereo > BondStereo::Any {
            for atom in [bond.begin, bond.end] {
                for &ob in &mol.atom_bonds[atom] {
                    if mol.bonds[ob].dir.is_set() {
                        clear_dirs.push(ob);
                    }
                }
            }
        }
        let double = taut.bonds[b].bt == BondType::Double;
        let ring = double && is_ring_bond(taut, b);
        let target = if double && !ring {
            BondStereo::Any
        } else {
            BondStereo::None
        };
        modified |= taut.bonds[b].stereo != target;
        taut.bonds[b].stereo = target;
        taut.bonds[b].stereo_atoms.clear();
        for bi in clear_dirs {
            taut.bonds[bi].dir = super::mol::BondDir::None;
        }
    }
    if reassign_stereo {
        legacy_stereo_perception(taut, true, false);
        for b in 0..taut.bonds.len() {
            if !modified_bonds[b] {
                continue;
            }
            if taut.bonds[b].bt != BondType::Double {
                taut.bonds[b].stereo = BondStereo::None;
                taut.bonds[b].stereo_atoms.clear();
                continue;
            }
            taut.bonds[b].stereo = if is_ring_bond(taut, b) {
                BondStereo::None
            } else {
                BondStereo::Any
            };
            taut.bonds[b].stereo_atoms.clear();
        }
    }
    modified
}

/// The first key after `key` (`std::map` iteration).
fn next_key(map: &BTreeMap<String, Tautomer>, key: &str) -> Option<String> {
    map.range::<str, _>((Excluded(key), Unbounded))
        .next()
        .map(|(k, _)| k.clone())
}

/// The partial `sanitizeMol` RDKit runs on each product:
/// `SANITIZE_KEKULIZE | SANITIZE_SETAROMATICITY | SANITIZE_SETCONJUGATION |
/// SANITIZE_SETHYBRIDIZATION | SANITIZE_ADJUSTHS`. `Ok(false)`: a
/// `KekulizeException` (the product is skipped).
fn sanitize_product(product: &mut Mol, rings: &[Vec<usize>]) -> Result<bool, RdkitSmilesError> {
    product.update_property_cache(false)?;
    match kekulize_full(product, None, true) {
        Ok(()) => {}
        Err(RdkitSmilesError::Sanitization(msg)) if msg.starts_with(CANT_KEKULIZE) => {
            return Ok(false);
        }
        Err(e) => return Err(e),
    }
    aromaticity::set_aromaticity_with_rings(product, rings);
    set_conjugation(product);
    set_hybridization(product);
    adjust_hs(product)?;
    Ok(true)
}

/// Products already handled since the last [`normalize_result`]. Different
/// paths often reach one product, and until entries are renamed there it can
/// only give a SMILES that `tautomers` holds.
#[derive(Default)]
struct SeenProducts(HashMap<u64, Vec<KnownProduct>>);

/// Atoms, bonds and context of one recorded product.
type KnownProduct = (Vec<Atom>, Vec<Bond>, usize);

impl SeenProducts {
    /// Record a product; `false` when an identical one was recorded before.
    /// `context` stands for whatever else its handling depends on. Rings are
    /// not compared: every product has the input's skeleton.
    fn insert(&mut self, mol: &Mol, context: usize) -> bool {
        let mut hash = context as u64;
        let mut add = |v: u64| hash = (hash ^ v).wrapping_mul(0x100_0000_01b3).rotate_left(23);
        for a in &mol.atoms {
            add(u64::from(a.num_explicit_hs) << 8 | (a.charge as u64 & 0xff));
        }
        for b in &mol.bonds {
            add(b.bt as u64);
        }
        let known = self.0.entry(hash).or_default();
        if known
            .iter()
            .any(|(atoms, bonds, c)| *c == context && *atoms == mol.atoms && *bonds == mol.bonds)
        {
            return false;
        }
        known.push((mol.atoms.clone(), mol.bonds.clone(), context));
        true
    }

    fn clear(&mut self) {
        self.0.clear();
    }
}

struct Seen {
    /// [`aromaticity::aromaticity_rings`], which no transform changes.
    rings: Vec<Vec<usize>>,
    /// Before sanitizing.
    raw: SeenProducts,
    /// After sanitizing and stereo cleanup.
    finished: SeenProducts,
    written: written::Written,
    /// Whether the input is one fragment, so every product is.
    connected: bool,
}

fn apply_match(
    mol: &Mol,
    kmol: &Mol,
    (transform, query): (&Transform, &Query),
    m: &[usize],
    res: &mut EnumerateResult,
    seen: &mut Seen,
    settings: &Settings,
) -> Result<(), RdkitSmilesError> {
    let mut product = kmol.clone();
    let first = m[0];
    let last = *m.last().expect("non-empty match");
    res.modified_atoms[first] = true;
    res.modified_atoms[last] = true;
    let first_hs = product.total_num_hs(first);
    product.atoms[first].num_explicit_hs = first_hs.saturating_sub(1);
    let last_hs = product.total_num_hs(last);
    product.atoms[last].num_explicit_hs = last_hs + 1;
    product.atoms[first].no_implicit = true;
    product.atoms[last].no_implicit = true;
    for (bi, qb) in (0..query.num_bonds()).enumerate() {
        let (qa, qz) = query.bond_atoms(qb);
        let b = product
            .bond_between(m[qa], m[qz])
            .expect("required bond not found");
        if !transform.bond_types.is_empty() {
            product.bonds[b].bt = transform.bond_types[bi];
        } else {
            match product.bonds[b].bt {
                BondType::Single => product.bonds[b].bt = BondType::Double,
                BondType::Double => product.bonds[b].bt = BondType::Single,
                _ => {}
            }
        }
        res.modified_bonds[b] = true;
    }
    if !transform.charges.is_empty() {
        for (ci, &a) in m.iter().enumerate() {
            product.atoms[a].charge += transform.charges[ci];
        }
    }
    // The flags are only ever set, so their number identifies them.
    let n_modified = res.modified_atoms.iter().filter(|&&x| x).count()
        + res.modified_bonds.iter().filter(|&&x| x).count();
    if !seen.raw.insert(&product, n_modified) {
        return Ok(());
    }
    if !sanitize_product(&mut product, &seen.rings)? {
        return Ok(());
    }
    set_tautomer_stereo(
        mol,
        &mut product,
        &res.modified_atoms,
        &res.modified_bonds,
        settings.reassign_stereo,
    );
    if !seen.finished.insert(&product, 0) {
        return Ok(());
    }
    let tsmiles = seen
        .written
        .smiles(&product, !settings.reassign_stereo, seen.connected)?;
    if res.tautomers.contains_key(&tsmiles) {
        return Ok(());
    }
    for i in 0..mol.bonds.len() {
        if mol.bonds[i].bt != product.bonds[i].bt && !res.modified_bonds[i] {
            res.modified_bonds[i] = true;
        }
    }
    let mut kekulized_product = product.clone();
    kekulize_canonical(&mut kekulized_product)?;
    let n_atoms = res.modified_atoms.iter().filter(|&&x| x).count();
    let n_bonds = res.modified_bonds.iter().filter(|&&x| x).count();
    res.tautomers.insert(
        tsmiles,
        Tautomer {
            mol: product,
            kekulized: kekulized_product,
            n_modified_atoms: n_atoms,
            n_modified_bonds: n_bonds,
            done: false,
            flag_kept: !settings.reassign_stereo,
        },
    );
    Ok(())
}

fn normalize_result(
    mol: &Mol,
    res: &mut EnumerateResult,
    settings: &Settings,
    seen: &mut Seen,
) -> Result<bool, RdkitSmilesError> {
    let mut completed = true;
    let max_atoms = res.modified_atoms.iter().filter(|&&x| x).count();
    let max_bonds = res.modified_bonds.iter().filter(|&&x| x).count();
    let mut cursor = res.tautomers.keys().next().cloned();
    while let Some(key) = cursor {
        let t = res.tautomers.get_mut(&key).expect("current tautomer");
        if !t.done {
            completed = false;
        }
        if (t.n_modified_atoms < max_atoms || t.n_modified_bonds < max_bonds)
            && set_tautomer_stereo(
                mol,
                &mut t.mol,
                &res.modified_atoms,
                &res.modified_bonds,
                settings.reassign_stereo,
            )
        {
            let mut stored = res.tautomers.remove(&key).expect("current tautomer");
            let after = next_key(&res.tautomers, &key);
            stored.n_modified_atoms = max_atoms;
            stored.n_modified_bonds = max_bonds;
            let new_key = seen
                .written
                .smiles(&stored.mol, stored.flag_kept, seen.connected)?;
            if res.tautomers.contains_key(&new_key) {
                cursor = after;
            } else {
                res.tautomers.insert(new_key.clone(), stored);
                cursor = Some(new_key);
            }
        } else {
            cursor = next_key(&res.tautomers, &key);
        }
    }
    Ok(completed)
}

/// `TautomerEnumerator::enumerate(mol)`; `mol` as `MolFromSmiles` leaves
/// it.
pub(crate) fn enumerate(
    mol: &Mol,
    settings: &Settings,
) -> Result<EnumerateResult, RdkitSmilesError> {
    enumerate_with_callback(mol, settings, None)
}

pub(crate) type Callback<'a> = dyn FnMut(usize, &EnumerateResult) -> bool + 'a;

pub(crate) fn enumerate_with_callback(
    mol: &Mol,
    settings: &Settings,
    mut callback: Option<&mut Callback<'_>>,
) -> Result<EnumerateResult, RdkitSmilesError> {
    let (transforms, queries) = transforms();
    let smi = smiles(mol, false)?;
    let mut taut = mol.clone();
    if (0..taut.atoms.len()).any(|a| taut.needs_update_property_cache(a)) {
        taut.update_property_cache(false)?;
    }
    if taut.rings.is_none() {
        taut.find_rings()?;
    }
    let mut kekulized = taut.clone();
    kekulize_canonical(&mut kekulized)?;
    let mut seen = Seen {
        rings: aromaticity::aromaticity_rings(&taut),
        raw: SeenProducts::default(),
        finished: SeenProducts::default(),
        written: written::Written::default(),
        connected: write::mol_frags(&kekulized).len() == 1,
    };
    let mut res = EnumerateResult {
        tautomers: BTreeMap::new(),
        status: RdkitTautomerStatus::Completed,
        modified_atoms: vec![false; mol.atoms.len()],
        modified_bonds: vec![false; mol.bonds.len()],
    };
    res.tautomers.insert(
        smi,
        Tautomer {
            mol: taut,
            kekulized,
            n_modified_atoms: 0,
            n_modified_bonds: 0,
            done: false,
            flag_kept: false,
        },
    );
    let mut completed = false;
    let mut bail_out = false;
    let mut n_transforms = 0usize;
    let mut known = SignatureBits::new();
    while !completed && !bail_out {
        let mut cursor = res.tautomers.keys().next().cloned();
        while let Some(key) = cursor {
            if !res.tautomers[&key].done {
                let kmol = res.tautomers[&key].kekulized.clone();
                let matcher = queries.on(&kmol, &mut known);
                for (i, transform) in transforms.iter().enumerate() {
                    if bail_out {
                        break;
                    }
                    let matches = matcher.substruct_match(i);
                    if matches.is_empty() {
                        continue;
                    }
                    n_transforms += 1;
                    for m in &matches {
                        if n_transforms >= settings.max_transforms {
                            res.status = RdkitTautomerStatus::MaxTransformsReached;
                            bail_out = true;
                        } else if res.tautomers.len() >= settings.max_tautomers {
                            res.status = RdkitTautomerStatus::MaxTautomersReached;
                            bail_out = true;
                        } else if callback.as_mut().is_some_and(|cb| !cb(n_transforms, &res)) {
                            res.status = RdkitTautomerStatus::Canceled;
                            bail_out = true;
                        }
                        if bail_out {
                            break;
                        }
                        let transform = (transform, queries.query(i));
                        apply_match(mol, &kmol, transform, m, &mut res, &mut seen, settings)?;
                    }
                }
                res.tautomers.get_mut(&key).expect("current tautomer").done = true;
            }
            cursor = next_key(&res.tautomers, &key);
        }
        completed = normalize_result(mol, &mut res, settings, &mut seen)?;
        seen.raw.clear();
        seen.finished.clear();
        if bail_out
            && res.tautomers.len() < settings.max_tautomers
            && res.status == RdkitTautomerStatus::MaxTautomersReached
        {
            res.status = RdkitTautomerStatus::Completed;
            bail_out = false;
        }
    }
    Ok(res)
}

/// Single carbon bonds in small bridged rings where a new double bond
/// would produce a strained bridgehead alkene (RDKit #9849). This check
/// leaves exocyclic double bonds and pre-existing bridgehead alkenes alone.
fn small_bridgehead_bonds(mol: &Mol, modified_bonds: &[bool]) -> Vec<usize> {
    let Some(rings) = &mol.rings else {
        return Vec::new();
    };
    mol.bonds
        .iter()
        .enumerate()
        .filter(|&(idx, bond)| {
            modified_bonds[idx]
                && bond.bt == BondType::Single
                && mol.atoms[bond.begin].anum == 6
                && mol.atoms[bond.end].anum == 6
                && !rings.bond_members(idx).is_empty()
                && rings
                    .bond_members(idx)
                    .iter()
                    .all(|&ring| rings.bond_rings[ring].len() < 8)
                && (is_atom_bridgehead(mol, bond.begin) || is_atom_bridgehead(mol, bond.end))
        })
        .map(|(idx, _)| idx)
        .collect()
}

/// `TautomerEnumerator::canonicalize(mol)` (default scoring): the
/// canonical tautomer, with `assignStereochemistry(cleanIt, force)` run on
/// it, and its score.
/// A candidate that creates a small-ring bridgehead alkene is excluded.
pub(crate) fn canonicalize(mol: &Mol) -> Result<(Mol, i32), RdkitSmilesError> {
    let settings = Settings {
        reassign_stereo: false,
        ..Settings::default()
    };
    let res = enumerate(mol, &settings)?;
    // RDKit 2026.09: scored with the terms the input can match, ties broken
    // by retained stereo, then by SMILES (`pickCanonical`).
    let terms = relevant_score_terms(mol);
    let mut known = SignatureBits::new();
    let mut best: Option<(&String, &Tautomer, i32, usize)> = None;
    if res.tautomers.len() == 1 {
        let (k, t) = res.tautomers.iter().next().expect("one tautomer");
        best = Some((k, t, score_tautomer_filtered(&t.mol, &mut known, &terms), 0));
    } else {
        let bridgehead_bonds = small_bridgehead_bonds(mol, &res.modified_bonds);
        for (k, t) in &res.tautomers {
            if bridgehead_bonds
                .iter()
                .any(|&b| t.mol.bonds[b].bt == BondType::Double)
            {
                continue;
            }
            let score = score_tautomer_filtered(&t.mol, &mut known, &terms);
            let stereo = count_specified_stereo(&t.mol);
            let better = best.is_none_or(|(bk, _, bs, bst)| {
                score > bs || (score == bs && (stereo > bst || (stereo == bst && k < bk)))
            });
            if better {
                best = Some((k, t, score, stereo));
            }
        }
    }
    let (_, t, score, _) = best.expect("at least the input tautomer");
    let mut out = t.mol.clone();
    legacy_stereo_perception(&mut out, true, false);
    Ok((out, score))
}

#[cfg(test)]
mod shared_matcher_tests {
    use super::*;

    /// The shared matcher answers as a search of each query on its own,
    /// with one `SignatureBits` kept across molecules.
    #[test]
    fn shared_matcher_equals_one_search_per_query() {
        let (transforms, queries) = transforms();
        let mut known = SignatureBits::new();
        let mut known_terms = SignatureBits::new();
        for smiles in [
            "CC(=O)CC(C)=O",
            "Oc1ccccn1",
            "O=c1cc[nH]c(=O)[nH]1",
            "CC(=N)Nc1ccccc1",
            "C[N+](=O)[O-]",
            "OP(O)C=C=O",
            "N#CO.[C-]#[NH+]",
            "O=C1C=CC(=C/C1=C/c1ccc(O)cc1)[2H]",
            "CC(=O)NC1=NC(=O)c2[nH]cnc2N1.CC(O)=CC(=O)C=CN",
            // More atoms than an atom set of the candidate filter holds.
            &format!("CC(=O)CC(C)=O.Oc1ccccn1.{}O", "C".repeat(130)),
        ] {
            let mol = super::super::rdkit_mol_sanitized(&crate::parse(smiles).unwrap()).unwrap();
            let matcher = queries.on(&mol, &mut known);
            for i in 0..transforms.len() {
                let alone = smarts_match::parse(TRANSFORMS[i].1);
                assert_eq!(
                    matcher.substruct_match(i),
                    smarts_match::substruct_match(&alone, &mol),
                    "{smiles} {}",
                    TRANSFORMS[i].1
                );
            }
            let terms = score_terms().on(&mol, &mut known_terms);
            for (i, (smarts, _)) in SCORE_TERMS.iter().enumerate() {
                assert_eq!(
                    terms.substruct_match(i),
                    smarts_match::substruct_match(&smarts_match::parse(smarts), &mol),
                    "{smiles} {smarts}"
                );
            }
        }
    }
}
