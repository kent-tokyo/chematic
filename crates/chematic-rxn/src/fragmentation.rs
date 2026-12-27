//! RDKit-compatible BRICS and RECAP fragmentation.
//!
//! Ports `rdkit.Chem.BRICS` (Degen et al., ChemMedChem 3, 1503, 2008) and
//! `rdkit.Chem.Recap` (Lewell et al., JCICS 38, 511, 1998) on top of the
//! RDKit reaction profile ([`run_reactants_traced_rdkit_2026_03_6_detailed`])
//! and RDKit canonical SMILES ([`chematic_smiles::rdkit_canonical_smiles`]).
//! Fragment SMILES are the strings RDKit's `BRICSDecompose`, `BreakBRICSBonds`
//! and `RecapDecompose` produce, including `[n*]` attachment labels.
//!
//! ```
//! use chematic_rxn::fragmentation::{BricsDecomposeOptions, brics_decompose};
//! let mol = chematic_smiles::parse("CCCOCC").unwrap();
//! let frags = brics_decompose(&mol, &BricsDecomposeOptions::default()).unwrap();
//! assert_eq!(frags, vec!["[3*]O[3*]", "[4*]CC", "[4*]CCC"]);
//! ```

use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::OnceLock;

use chematic_core::{Atom, AtomIdx, BondIdx, BondOrder, Molecule};
use chematic_smarts::QueryMolecule;

use crate::transform::{
    RdkitDetailedProfileOutcome, ReactionTransformLimits, TransformError,
    run_reactants_traced_rdkit_2026_03_6_detailed,
};

/// Why a BRICS or RECAP decomposition could not be reproduced.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum FragmentationError {
    /// A fragmentation template could not be applied.
    Reaction(String),
    /// The RDKit reaction profile cannot reproduce RDKit for this input.
    Unsupported(String),
    /// RDKit-compatible SMILES could not be written for a fragment.
    Smiles(String),
    /// A product failed RDKit sanitization; RDKit's Python implementation
    /// raises in this case.
    Sanitization,
    /// A bond passed to [`break_brics_bonds`] does not exist.
    MissingBond(u32, u32),
    /// A label passed to [`break_brics_bonds`] is not a BRICS label.
    InvalidLabel(String),
}

impl core::fmt::Display for FragmentationError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Reaction(e) => write!(f, "fragmentation template failed: {e}"),
            Self::Unsupported(e) => write!(f, "RDKit reaction semantics unsupported: {e}"),
            Self::Smiles(e) => write!(f, "fragment SMILES failed: {e}"),
            Self::Sanitization => write!(f, "a fragment failed RDKit sanitization"),
            Self::MissingBond(a, b) => write!(f, "no bond between atoms {a} and {b}"),
            Self::InvalidLabel(l) => write!(f, "invalid BRICS label {l:?}"),
        }
    }
}

impl std::error::Error for FragmentationError {}

impl From<TransformError> for FragmentationError {
    fn from(e: TransformError) -> Self {
        Self::Reaction(e.to_string())
    }
}

// ---------------------------------------------------------------------------
// BRICS definitions (rdkit/Chem/BRICS.py)
// ---------------------------------------------------------------------------

const ENVIRONS: &[(&str, &str)] = &[
    ("L1", "[C;D3]([#0,#6,#7,#8])(=O)"),
    ("L3", "[O;D2]-;!@[#0,#6,#1]"),
    ("L4", "[C;!D1;!$(C=*)]-;!@[#6]"),
    (
        "L5",
        "[N;!D1;!$(N=*);!$(N-[!#6;!#16;!#0;!#1]);!$([N;R]@[C;R]=O)]",
    ),
    ("L6", "[C;D3;!R](=O)-;!@[#0,#6,#7,#8]"),
    ("L7a", "[C;D2,D3]-[#6]"),
    ("L7b", "[C;D2,D3]-[#6]"),
    ("L8", "[C;!R;!D1;!$(C!-*)]"),
    ("L9", "[n;+0;$(n(:[c,n,o,s]):[c,n,o,s])]"),
    ("L10", "[N;R;$(N(@C(=O))@[C,N,O,S])]"),
    ("L11", "[S;D2](-;!@[#0,#6])"),
    ("L12", "[S;D4]([#6,#0])(=O)(=O)"),
    ("L13", "[C;$(C(-;@[C,N,O,S])-;@[N,O,S])]"),
    ("L14", "[c;$(c(:[c,n,o,s]):[n,o,s])]"),
    ("L14b", "[c;$(c(:[c,n,o,s]):[n,o,s])]"),
    ("L15", "[C;$(C(-;@C)-;@C)]"),
    ("L16", "[c;$(c(:c):c)]"),
    ("L16b", "[c;$(c(:c):c)]"),
];

/// `reactionDefs`: groups of `(env1, env2, bond)` in RDKit's order.
const REACTION_DEFS: &[&[(&str, &str, &str)]] = &[
    &[("1", "3", "-"), ("1", "5", "-"), ("1", "10", "-")],
    &[
        ("3", "4", "-"),
        ("3", "13", "-"),
        ("3", "14", "-"),
        ("3", "15", "-"),
        ("3", "16", "-"),
    ],
    &[("4", "5", "-"), ("4", "11", "-")],
    &[
        ("5", "12", "-"),
        ("5", "14", "-"),
        ("5", "16", "-"),
        ("5", "13", "-"),
        ("5", "15", "-"),
    ],
    &[
        ("6", "13", "-"),
        ("6", "14", "-"),
        ("6", "15", "-"),
        ("6", "16", "-"),
    ],
    &[("7a", "7b", "=")],
    &[
        ("8", "9", "-"),
        ("8", "10", "-"),
        ("8", "13", "-"),
        ("8", "14", "-"),
        ("8", "15", "-"),
        ("8", "16", "-"),
    ],
    &[
        ("9", "13", "-"),
        ("9", "14", "-"),
        ("9", "15", "-"),
        ("9", "16", "-"),
    ],
    &[
        ("10", "13", "-"),
        ("10", "14", "-"),
        ("10", "15", "-"),
        ("10", "16", "-"),
    ],
    &[
        ("11", "13", "-"),
        ("11", "14", "-"),
        ("11", "15", "-"),
        ("11", "16", "-"),
    ],
    &[("13", "14", "-"), ("13", "15", "-"), ("13", "16", "-")],
    &[("14", "14", "-"), ("14", "15", "-"), ("14", "16", "-")],
    &[("15", "16", "-")],
    &[("16", "16", "-")],
];

fn environ(label: &str) -> &'static str {
    let key = format!("L{label}");
    ENVIRONS
        .iter()
        .find(|(k, _)| *k == key)
        .map(|(_, v)| *v)
        .expect("BRICS environment")
}

fn strip_letters(label: &str) -> String {
    label.chars().filter(|c| !c.is_ascii_alphabetic()).collect()
}

/// The BRICS reaction SMARTS, grouped as RDKit's `BRICS.smartsGps`.
pub fn brics_reaction_smarts() -> &'static [Vec<String>] {
    static GROUPS: OnceLock<Vec<Vec<String>>> = OnceLock::new();
    GROUPS.get_or_init(|| {
        REACTION_DEFS
            .iter()
            .map(|group| {
                group
                    .iter()
                    .map(|(g1, g2, bnd)| {
                        format!(
                            "[$({}):1]{bnd};!@[$({}):2]>>[{}*]-[*:1].[{}*]-[*:2]",
                            environ(g1),
                            environ(g2),
                            strip_letters(g1),
                            strip_letters(g2)
                        )
                    })
                    .collect()
            })
            .collect()
    })
}

struct BondMatcher {
    env1: &'static str,
    env2: &'static str,
    label1: String,
    label2: String,
    /// The bond type `FragmentOnBRICSBonds` gives the dummy bonds (`=`
    /// for L7, `-` otherwise).
    order: BondOrder,
    query: QueryMolecule,
}

struct BricsMatchers {
    environs: Vec<(&'static str, QueryMolecule)>,
    bonds: Vec<BondMatcher>,
}

fn brics_matchers() -> &'static BricsMatchers {
    static M: OnceLock<BricsMatchers> = OnceLock::new();
    M.get_or_init(|| {
        let environs = ENVIRONS
            .iter()
            .map(|(k, sma)| {
                (
                    *k,
                    chematic_smarts::parse_smarts(sma).expect("BRICS environ"),
                )
            })
            .collect();
        let mut bonds = Vec::new();
        for group in REACTION_DEFS {
            for (g1, g2, bnd) in group.iter() {
                let patt = format!("[$({})]{bnd};!@[$({})]", environ(g1), environ(g2));
                bonds.push(BondMatcher {
                    env1: ENVIRONS
                        .iter()
                        .find(|(k, _)| *k == format!("L{g1}"))
                        .unwrap()
                        .0,
                    env2: ENVIRONS
                        .iter()
                        .find(|(k, _)| *k == format!("L{g2}"))
                        .unwrap()
                        .0,
                    label1: strip_letters(g1),
                    label2: strip_letters(g2),
                    order: if *bnd == "=" {
                        BondOrder::Double
                    } else {
                        BondOrder::Single
                    },
                    query: chematic_smarts::parse_smarts(&patt).expect("BRICS bond pattern"),
                });
            }
        }
        BricsMatchers { environs, bonds }
    })
}

/// One bond `FindBRICSBonds` reports: the matched atom pair in pattern
/// order and the BRICS labels of its two ends.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BricsBond {
    /// `(first, second)` atom indices, in the order RDKit reports them.
    pub atoms: (u32, u32),
    /// BRICS environment labels (`"1"`..`"16"`) of the two ends.
    pub labels: (String, String),
}

/// `BRICS.FindBRICSBonds(mol)` (deterministic order).
///
/// The patterns are matched on the RDKit-parity aromatic view of `mol`
/// (what `Chem.MolFromSmiles` would hold), so a Kekulé-drawn ring is
/// searched as aromatic, as in RDKit. `mol` itself is not modified and atom
/// indices refer to it.
pub fn find_brics_bonds(mol: &Molecule) -> Vec<BricsBond> {
    chematic_perception::with_rdkit_parity_view(mol, |view| {
        // A molecule RDKit cannot kekulize is matched as given.
        find_brics_bonds_on(view.unwrap_or(mol))
    })
}

fn find_brics_bonds_on(mol: &Molecule) -> Vec<BricsBond> {
    let m = brics_matchers();
    let one = chematic_smarts::MatchConfig {
        max_matches: Some(1),
        ..Default::default()
    };
    let present: HashMap<&str, bool> = m
        .environs
        .iter()
        .map(|(k, q)| {
            (
                *k,
                !chematic_smarts::find_matches_with_config(q, mol, &one).is_empty(),
            )
        })
        .collect();
    let mut done: HashSet<(u32, u32)> = HashSet::new();
    let mut out = Vec::new();
    for b in &m.bonds {
        if !present[b.env1] || !present[b.env2] {
            continue;
        }
        for hit in chematic_smarts::find_matches(&b.query, mol) {
            let (a0, a1) = (hit[&0].0, hit[&1].0);
            if done.contains(&(a0, a1)) || done.contains(&(a1, a0)) {
                continue;
            }
            done.insert((a0, a1));
            out.push(BricsBond {
                atoms: (a0, a1),
                labels: (b.label1.clone(), b.label2.clone()),
            });
        }
    }
    out
}

fn label_isotope(label: &str) -> Result<u16, FragmentationError> {
    label
        .parse::<u16>()
        .ok()
        .filter(|v| (1..=16).contains(v))
        .ok_or_else(|| FragmentationError::InvalidLabel(label.to_string()))
}

/// One bond to cut: each end with its partner and the isotope label of the
/// dummy that replaces the partner, in the order the dummies are appended.
struct Cut {
    ends: [(u32, u32, u16); 2],
    order: BondOrder,
}

/// `BRICS.BreakBRICSBonds(mol, bonds)`: cut each bond and cap both ends
/// with isotope-labelled dummy atoms. The result keeps all pieces in one
/// (disconnected) molecule; dummy atoms are appended after the original
/// atoms.
///
/// With `bonds = None` (or empty) this is RDKit's `FragmentOnBRICSBonds`,
/// which is what `BreakBRICSBonds` calls then: it matches the BRICS bond
/// types on the RDKit-parity aromatic view from the most specific rule to
/// the most general one, so a bond matched by several rules gets the labels
/// of the last rule in [`brics_reaction_smarts`] order (for example
/// `[13*]` rather than `[4*]` on a ring carbon of a glycoside). These labels
/// can differ from the ones [`find_brics_bonds`] reports. With explicit
/// `bonds`, the given labels are used, each end's dummy is added in the
/// given atom order and bonded with the original bond order, as in RDKit's
/// Python code.
pub fn break_brics_bonds(
    mol: &Molecule,
    bonds: Option<&[BricsBond]>,
) -> Result<Molecule, FragmentationError> {
    let cuts = match bonds {
        Some(b) if !b.is_empty() => explicit_cuts(mol, b)?,
        _ => fragment_on_brics_cuts(mol),
    };
    fragment_on_cuts(mol, &cuts)
}

fn explicit_cuts(mol: &Molecule, bonds: &[BricsBond]) -> Result<Vec<Cut>, FragmentationError> {
    bonds
        .iter()
        .map(|b| {
            let (x, y) = b.atoms;
            let (_, bond) = mol
                .bond_between(AtomIdx(x), AtomIdx(y))
                .ok_or(FragmentationError::MissingBond(x, y))?;
            Ok(Cut {
                ends: [
                    (x, y, label_isotope(&b.labels.0)?),
                    (y, x, label_isotope(&b.labels.1)?),
                ],
                order: bond.order,
            })
        })
        .collect()
}

/// `MolFragmenter::fragmentOnBRICSBonds` (RDKit `MolFragmenter.cpp`).
fn fragment_on_brics_cuts(mol: &Molecule) -> Vec<Cut> {
    chematic_perception::with_rdkit_parity_view(mol, |view| {
        let view = view.unwrap_or(mol);
        let m = brics_matchers();
        let one = chematic_smarts::MatchConfig {
            max_matches: Some(1),
            ..Default::default()
        };
        let present: HashMap<&str, bool> = m
            .environs
            .iter()
            .map(|(k, q)| {
                (
                    *k,
                    !chematic_smarts::find_matches_with_config(q, view, &one).is_empty(),
                )
            })
            .collect();
        let mut used: HashSet<BondIdx> = HashSet::new();
        let mut cuts = Vec::new();
        // "the bond definitions are organized (more or less) general ->
        // specific, so loop over them backwards"; the first rule wins.
        for b in m.bonds.iter().rev() {
            if !present[b.env1] || !present[b.env2] {
                continue;
            }
            // The view has the input's atoms and bonds.
            let hits = chematic_smarts::find_matches(&b.query, view)
                .into_iter()
                .filter_map(|hit| {
                    let (a0, a1) = (hit[&0].0, hit[&1].0);
                    let (bi, bond) = mol.bond_between(AtomIdx(a0), AtomIdx(a1))?;
                    Some((bi, bond, a0))
                });
            for (bi, bond, a0) in hits {
                if !used.insert(bi) {
                    continue;
                }
                let label = |atom: u32| {
                    let l = if atom == a0 { &b.label1 } else { &b.label2 };
                    l.parse::<u16>().expect("BRICS label")
                };
                let (begin, end) = (bond.atom1.0, bond.atom2.0);
                // The first dummy replaces the begin atom on the end atom.
                cuts.push(Cut {
                    ends: [(end, begin, label(end)), (begin, end, label(begin))],
                    order: b.order,
                });
            }
        }
        cuts
    })
}

fn fragment_on_cuts(mol: &Molecule, cuts: &[Cut]) -> Result<Molecule, FragmentationError> {
    let mut out = mol.clone();
    let mut by_index: Vec<u32> = cuts
        .iter()
        .map(|c| {
            let (x, y) = (c.ends[0].0, c.ends[0].1);
            mol.bond_between(AtomIdx(x), AtomIdx(y))
                .map(|(bi, _)| bi.0)
                .ok_or(FragmentationError::MissingBond(x, y))
        })
        .collect::<Result<_, _>>()?;
    by_index.sort_unstable_by_key(|&e| std::cmp::Reverse(e));
    by_index.dedup();
    for &bi in &by_index {
        out.remove_bond(BondIdx(bi));
    }
    // FragmentOnBonds keeps each stereocentre's configuration: the dummy
    // takes the cut partner's place in the neighbour order.
    for cut in cuts {
        for &(end, partner, isotope) in &cut.ends {
            let mut dummy = Atom::wildcard();
            dummy.isotope = Some(isotope);
            let d = out.add_atom(dummy);
            out.add_bond(AtomIdx(end), d, cut.order)
                .map_err(|e| FragmentationError::Reaction(e.to_string()))?;
            if let Some(neighbors) = out.stereo_neighbor_order(AtomIdx(end)) {
                let replaced: Vec<u32> = neighbors
                    .iter()
                    .map(|&n| if n == partner { d.0 } else { n })
                    .collect();
                out.set_stereo_neighbor_order(AtomIdx(end), replaced);
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------
// Shared reaction-driven decomposition
// ---------------------------------------------------------------------------

struct Product {
    smiles: String,
    molecule: Molecule,
    explicit_atoms: usize,
}

/// SMILES of the products written so far in one decomposition. Different cuts
/// of a chain give the same product record many times over, and writing its
/// canonical SMILES is most of the work.
#[derive(Default)]
struct SmilesMemo(HashMap<u64, Vec<(Molecule, String)>>);

impl SmilesMemo {
    fn smiles(&mut self, mol: &Molecule) -> Result<String, FragmentationError> {
        let mut hasher = DefaultHasher::new();
        for (_, atom) in mol.atoms() {
            (atom.element.atomic_number(), atom.isotope, atom.charge).hash(&mut hasher);
        }
        for (_, bond) in mol.bonds() {
            (bond.atom1, bond.atom2).hash(&mut hasher);
        }
        let known = self.0.entry(hasher.finish()).or_default();
        if let Some((_, smiles)) = known.iter().find(|(m, _)| m.is_same_record(mol)) {
            return Ok(smiles.clone());
        }
        let smiles = chematic_smiles::rdkit_canonical_smiles(mol)
            .map_err(|e| FragmentationError::Smiles(e.to_string()))?;
        known.push((mol.clone(), smiles.clone()));
        Ok(smiles)
    }
}

/// Run one single-reactant fragmentation template the way the Python
/// implementations do: every product set, each product sanitized and
/// written as canonical SMILES, products ordered by `(atom count, index)`.
fn run_fragment_template(
    smarts: &str,
    mol: &Molecule,
    memo: &mut SmilesMemo,
) -> Result<Vec<Vec<Product>>, FragmentationError> {
    let limits = ReactionTransformLimits { max_matches: 1000 };
    let outcome = run_reactants_traced_rdkit_2026_03_6_detailed(smarts, &[mol], &limits)?;
    let report = match outcome {
        RdkitDetailedProfileOutcome::Report(r) => r,
        RdkitDetailedProfileOutcome::Unsupported(u) => {
            return Err(FragmentationError::Unsupported(u.reason_code().to_string()));
        }
    };
    if !report.rejected_products.is_empty() {
        return Err(FragmentationError::Sanitization);
    }
    let mut sets = Vec::with_capacity(report.report.products.len());
    for set in report.report.products {
        let mut prods = Vec::with_capacity(set.len());
        for traced in set {
            let smiles = memo.smiles(&traced.molecule)?;
            prods.push(Product {
                smiles,
                explicit_atoms: traced.molecule.atom_count(),
                molecule: traced.molecule,
            });
        }
        // `tSeq.sort()` over (nats, idx): stable sort by atom count.
        prods.sort_by_key(|p| p.explicit_atoms);
        sets.push(prods);
    }
    Ok(sets)
}

fn heavy_non_dummy(p: &Product) -> usize {
    p.explicit_atoms
        .saturating_sub(p.smiles.chars().filter(|&c| c == '*').count())
}

// ---------------------------------------------------------------------------
// BRICSDecompose
// ---------------------------------------------------------------------------

/// Options of `BRICS.BRICSDecompose`.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct BricsDecomposeOptions {
    /// `minFragmentSize` (default 1): fragments with fewer non-dummy atoms
    /// veto the cut that produced them.
    pub min_fragment_size: usize,
    /// `keepNonLeafNodes`: also return partially decomposed pieces and the
    /// input.
    pub keep_non_leaf_nodes: bool,
    /// `singlePass`: cut one bond at a time from the input only.
    pub single_pass: bool,
    /// `onlyUseReactions`: `(group, reaction)` indices into
    /// [`brics_reaction_smarts`]; `None` uses every reaction.
    pub only_use_reactions: Option<Vec<(usize, usize)>>,
}

impl Default for BricsDecomposeOptions {
    fn default() -> Self {
        Self {
            min_fragment_size: 1,
            keep_non_leaf_nodes: false,
            single_pass: false,
            only_use_reactions: None,
        }
    }
}

/// `BRICS.BRICSDecompose(mol, ...)` as sorted RDKit canonical SMILES.
pub fn brics_decompose(
    mol: &Molecule,
    options: &BricsDecomposeOptions,
) -> Result<Vec<String>, FragmentationError> {
    Ok(brics_decompose_molecules(mol, options)?
        .into_iter()
        .map(|(s, _)| s)
        .collect())
}

/// `BRICSDecompose(..., returnMols=True)`: each fragment with its SMILES,
/// sorted by SMILES.
pub fn brics_decompose_molecules(
    mol: &Molecule,
    options: &BricsDecomposeOptions,
) -> Result<Vec<(String, Molecule)>, FragmentationError> {
    let root = chematic_smiles::rdkit_canonical_smiles(mol)
        .map_err(|e| FragmentationError::Smiles(e.to_string()))?;
    let mut all_nodes: HashSet<String> = HashSet::new();
    let mut found: HashMap<String, Molecule> = HashMap::new();
    all_nodes.insert(root.clone());
    found.insert(root.clone(), mol.clone());
    let mut active: VecDeque<(String, Molecule)> = VecDeque::from([(root, mol.clone())]);
    let only = options.only_use_reactions.as_ref();
    let mut memo = SmilesMemo::default();

    for (gp_idx, group) in brics_reaction_smarts().iter().enumerate() {
        let mut new_pool: VecDeque<(String, Molecule)> = VecDeque::new();
        while let Some((n_smi, cur)) = active.pop_front() {
            let mut matched = false;
            for (rxn_idx, smarts) in group.iter().enumerate() {
                if let Some(only) = only
                    && !only.is_empty()
                    && !only.contains(&(gp_idx, rxn_idx))
                {
                    continue;
                }
                for prods in run_fragment_template(smarts, &cur, &mut memo)? {
                    let seq_ok = options.min_fragment_size == 0
                        || prods
                            .iter()
                            .all(|p| heavy_non_dummy(p) >= options.min_fragment_size);
                    if !seq_ok {
                        continue;
                    }
                    matched = true;
                    for p in prods {
                        if all_nodes.insert(p.smiles.clone()) {
                            if !options.single_pass {
                                active.push_back((p.smiles.clone(), p.molecule.clone()));
                            }
                            found.insert(p.smiles, p.molecule);
                        }
                    }
                }
            }
            if options.single_pass || options.keep_non_leaf_nodes || !matched {
                new_pool.push_back((n_smi, cur));
            }
        }
        active = new_pool;
    }

    let mut out: Vec<(String, Molecule)> = if options.single_pass || options.keep_non_leaf_nodes {
        found.into_iter().collect()
    } else {
        active.into_iter().collect()
    };
    out.sort_by(|a, b| a.0.cmp(&b.0));
    out.dedup_by(|a, b| a.0 == b.0);
    Ok(out)
}

// ---------------------------------------------------------------------------
// RECAP (rdkit/Chem/Recap.py)
// ---------------------------------------------------------------------------

/// The 12 RECAP reaction SMARTS in RDKit's order.
pub const RECAP_REACTION_SMARTS: &[&str] = &[
    "[#7;+0;D2,D3:1]!@C(!@=O)!@[#7;+0;D2,D3:2]>>*[#7:1].[#7:2]*",
    "[C;!$(C([#7])[#7]):1](=!@[O:2])!@[#7;+0;!D1:3]>>*[C:1]=[O:2].*[#7:3]",
    "[C:1](=!@[O:2])!@[O;+0:3]>>*[C:1]=[O:2].[O:3]*",
    "[N;!D1;+0;!$(N-C=[#7,#8,#15,#16])](-!@[*:1])-!@[*:2]>>*[*:1].[*:2]*",
    "[#7;R;D3;+0:1]-!@[*:2]>>*[#7:1].[*:2]*",
    "[#6:1]-!@[O;+0]-!@[#6:2]>>[#6:1]*.*[#6:2]",
    "[C:1]=!@[C:2]>>[C:1]*.*[C:2]",
    "[n;+0:1]-!@[C:2]>>[n:1]*.[C:2]*",
    "[O:3]=[C:4]-@[N;+0:1]-!@[C:2]>>[O:3]=[C:4]-[N:1]*.[C:2]*",
    "[c:1]-!@[c:2]>>[c:1]*.*[c:2]",
    "[n;+0:1]-!@[c:2]>>[n:1]*.*[c:2]",
    "[#7;+0;D2,D3:1]-!@[S:2](=[O:3])=[O:4]>>[#7:1]*.*[S:2](=[O:3])=[O:4]",
];

/// Options of `Recap.RecapDecompose`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct RecapOptions {
    /// `minFragmentSize` (default 0). With 0, products that are empty, `C`,
    /// `CC` or `CCC` after removing dummies veto the cut, as in RDKit.
    pub min_fragment_size: usize,
    /// `onlyUseReactions`: indices into [`RECAP_REACTION_SMARTS`].
    pub only_use_reactions: Option<Vec<usize>>,
}

/// One node of a RECAP hierarchy.
#[derive(Clone)]
pub struct RecapNode {
    /// RDKit canonical SMILES of the node.
    pub smiles: String,
    /// The node's molecule.
    pub molecule: Molecule,
    /// Child node indices, keyed by SMILES in discovery order.
    pub children: Vec<usize>,
    /// Parent node indices in discovery order.
    pub parents: Vec<usize>,
}

/// `Recap.RecapDecompose` result: node 0 is the input molecule.
#[derive(Clone)]
pub struct RecapHierarchy {
    /// All nodes; index 0 is the root.
    pub nodes: Vec<RecapNode>,
}

impl RecapHierarchy {
    /// The root node (the input molecule).
    pub fn root(&self) -> &RecapNode {
        &self.nodes[0]
    }

    /// Index of the node with this SMILES.
    pub fn find(&self, smiles: &str) -> Option<usize> {
        self.nodes.iter().position(|n| n.smiles == smiles)
    }

    fn collect(&self, node: usize, terminal_only: bool, out: &mut BTreeMap<String, usize>) {
        let mut seen = HashSet::new();
        let mut stack = vec![node];
        while let Some(n) = stack.pop() {
            for &c in &self.nodes[n].children {
                if !terminal_only || self.nodes[c].children.is_empty() {
                    out.insert(self.nodes[c].smiles.clone(), c);
                }
                if seen.insert(c) {
                    stack.push(c);
                }
            }
        }
    }

    /// `GetAllChildren()` of `node`: every descendant, sorted by SMILES.
    pub fn all_children(&self, node: usize) -> BTreeMap<String, usize> {
        let mut out = BTreeMap::new();
        self.collect(node, false, &mut out);
        out
    }

    /// `GetLeaves()` of `node`: descendants without children (the standard
    /// RECAP fragment set), sorted by SMILES.
    pub fn leaves(&self, node: usize) -> BTreeMap<String, usize> {
        let mut out = BTreeMap::new();
        self.collect(node, true, &mut out);
        out
    }

    /// `getUltimateParents()` of `node`.
    pub fn ultimate_parents(&self, node: usize) -> Vec<usize> {
        let mut res = Vec::new();
        let mut stack = vec![node];
        let mut seen = HashSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n) {
                continue;
            }
            if self.nodes[n].parents.is_empty() {
                if !res.contains(&n) {
                    res.push(n);
                }
            } else {
                stack.extend(self.nodes[n].parents.iter().rev().copied());
            }
        }
        res
    }
}

const RECAP_TRIVIAL: [&str; 4] = ["", "C", "CC", "CCC"];

/// `Recap.RecapDecompose(mol, minFragmentSize, onlyUseReactions)`.
pub fn recap_decompose(
    mol: &Molecule,
    options: &RecapOptions,
) -> Result<RecapHierarchy, FragmentationError> {
    let root = chematic_smiles::rdkit_canonical_smiles(mol)
        .map_err(|e| FragmentationError::Smiles(e.to_string()))?;
    let mut nodes = vec![RecapNode {
        smiles: root.clone(),
        molecule: mol.clone(),
        children: Vec::new(),
        parents: Vec::new(),
    }];
    let mut index: HashMap<String, usize> = HashMap::from([(root, 0)]);
    let mut active: VecDeque<usize> = VecDeque::from([0]);
    let mut memo = SmilesMemo::default();
    while let Some(n) = active.pop_front() {
        for (rxn_idx, smarts) in RECAP_REACTION_SMARTS.iter().enumerate() {
            if let Some(only) = options.only_use_reactions.as_ref()
                && !only.is_empty()
                && !only.contains(&rxn_idx)
            {
                continue;
            }
            // Borrowed, not cloned: a clone drops the perception cached on
            // the molecule, and every template would redo it.
            let sets = run_fragment_template(smarts, &nodes[n].molecule, &mut memo)?;
            for prods in sets {
                let seq_ok = prods.iter().all(|p| {
                    if options.min_fragment_size > 0 {
                        heavy_non_dummy(p) >= options.min_fragment_size
                    } else {
                        let stripped = p.smiles.replace('*', "").replace("()", "");
                        !RECAP_TRIVIAL.contains(&stripped.as_str())
                    }
                });
                if !seq_ok {
                    continue;
                }
                for p in prods {
                    let child = match index.get(&p.smiles) {
                        Some(&c) => c,
                        None => {
                            let c = nodes.len();
                            nodes.push(RecapNode {
                                smiles: p.smiles.clone(),
                                molecule: p.molecule,
                                children: Vec::new(),
                                parents: Vec::new(),
                            });
                            index.insert(p.smiles, c);
                            active.push_back(c);
                            c
                        }
                    };
                    if !nodes[child].parents.contains(&n) {
                        nodes[child].parents.push(n);
                    }
                    if !nodes[n].children.contains(&child) {
                        nodes[n].children.push(child);
                    }
                }
            }
        }
    }
    Ok(RecapHierarchy { nodes })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(s: &str) -> Molecule {
        chematic_smiles::parse(s).unwrap()
    }

    #[test]
    fn brics_docstring_examples() {
        let m = p("CCCOCc1cc(c2ncccc2)ccc1");
        assert_eq!(
            brics_decompose(&m, &BricsDecomposeOptions::default()).unwrap(),
            vec![
                "[14*]c1ccccn1",
                "[16*]c1cccc([16*])c1",
                "[3*]O[3*]",
                "[4*]CCC",
                "[4*]C[8*]"
            ]
        );
        let opts = BricsDecomposeOptions {
            keep_non_leaf_nodes: true,
            min_fragment_size: 3,
            ..Default::default()
        };
        assert_eq!(
            brics_decompose(&p("CCCOCC"), &opts).unwrap(),
            vec!["CCCOCC", "[3*]OCC", "[4*]CCC"]
        );
    }

    #[test]
    fn find_and_break_brics_bonds() {
        let m = p("CCCOCCC(=O)c1ccccc1");
        let bonds = find_brics_bonds(&m);
        let got: Vec<_> = bonds
            .iter()
            .map(|b| (b.atoms, (b.labels.0.as_str(), b.labels.1.as_str())))
            .collect();
        assert_eq!(
            got,
            vec![
                ((3, 2), ("3", "4")),
                ((3, 4), ("3", "4")),
                ((6, 8), ("6", "16"))
            ]
        );
        let broken = break_brics_bonds(&m, None).unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&broken).unwrap(),
            "[16*]c1ccccc1.[3*]O[3*].[4*]CCC.[4*]CCC([6*])=O"
        );
    }

    fn bonds_of(m: &Molecule) -> Vec<String> {
        find_brics_bonds(m)
            .iter()
            .map(|b| format!("{},{},{},{}", b.atoms.0, b.atoms.1, b.labels.0, b.labels.1))
            .collect()
    }

    fn broken(m: &Molecule, bonds: Option<&[BricsBond]>) -> String {
        chematic_smiles::rdkit_canonical_smiles(&break_brics_bonds(m, bonds).unwrap()).unwrap()
    }

    #[test]
    fn kekule_rings_are_searched_as_aromatic() {
        // RDKit 2026.09.3 values; NCI rows the evaluator reported missing.
        let m = p("S(SC1=NC2=CC=CC=C2S1)C3=NC4=C(S3)C=CC=C4");
        let kekule_atoms: Vec<_> = m.atoms().map(|(_, a)| a.aromatic).collect();
        assert_eq!(bonds_of(&m), vec!["0,11,11,14", "1,2,11,14"]);
        assert_eq!(
            broken(&m, None),
            "[11*]SS[11*].[14*]c1nc2ccccc2s1.[14*]c1nc2ccccc2s1"
        );
        // The input is not aromatized in place.
        assert_eq!(
            m.atoms().map(|(_, a)| a.aromatic).collect::<Vec<_>>(),
            kekule_atoms
        );

        let m = p("CC(C)(C)C1=C(O)C=C(C(=C1)O)C(C)(C)C");
        assert_eq!(bonds_of(&m), vec!["1,4,8,16", "12,8,8,16"]);
        assert_eq!(
            broken(&m, None),
            "[16*]c1cc(O)c([16*])cc1O.[8*]C(C)(C)C.[8*]C(C)(C)C"
        );
        // Same answer as the aromatic spelling.
        let aromatic = p("CC(C)(C)c1c(O)cc(c(c1)O)C(C)(C)C");
        assert_eq!(bonds_of(&aromatic), bonds_of(&m));
    }

    #[test]
    fn default_break_uses_fragment_on_brics_bonds_labels() {
        // FindBRICSBonds labels the ring carbon [4*] for the ether bond, but
        // FragmentOnBRICSBonds (most specific rule first) labels it [13*].
        let m = p("CO[C]1(CO)OC[CH](O)[CH](O)[CH]1O");
        assert_eq!(bonds_of(&m), vec!["1,2,3,4", "3,2,8,13"]);
        assert_eq!(
            broken(&m, None),
            "[13*]C1([13*])OCC(O)C(O)C1O.[3*]OC.[8*]CO"
        );
        // Explicit bonds keep the labels they are given.
        let found = find_brics_bonds(&m);
        assert_eq!(
            broken(&m, Some(&found)),
            "[3*]OC.[4*]C1([13*])OCC(O)C(O)C1O.[8*]CO"
        );
    }

    #[test]
    fn explicit_bonds_are_checked() {
        let m = p("CCCOCC");
        let bad = |atoms, l: &str| BricsBond {
            atoms,
            labels: (l.to_string(), "4".to_string()),
        };
        assert_eq!(
            break_brics_bonds(&m, Some(&[bad((0, 5), "3")])).err(),
            Some(FragmentationError::MissingBond(0, 5))
        );
        assert_eq!(
            break_brics_bonds(&m, Some(&[bad((3, 2), "17")])).err(),
            Some(FragmentationError::InvalidLabel("17".to_string()))
        );
        assert_eq!(broken(&m, Some(&[bad((3, 2), "3")])), "[3*]OCC.[4*]CCC");
    }

    #[test]
    fn recap_docstring_example() {
        let h =
            recap_decompose(&p("C1CC1Oc1ccccc1-c1ncc(OC)cc1"), &RecapOptions::default()).unwrap();
        let leaves: Vec<_> = h.leaves(0).into_keys().collect();
        assert_eq!(leaves, vec!["*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*"]);
        assert_eq!(h.root().children.len(), 4);
        assert_eq!(h.all_children(0).len(), 5);
    }
    #[test]
    fn brics_options_match_rdkit() {
        // RDKit 2026.09.3 BRICS.BRICSDecompose with each option.
        let m = p("CCCOCc1cc(c2ncccc2)ccc1");
        let single = BricsDecomposeOptions {
            single_pass: true,
            ..Default::default()
        };
        assert_eq!(
            brics_decompose(&m, &single).unwrap(),
            vec![
                "CCCOCc1cccc(-c2ccccn2)c1",
                "[14*]c1ccccn1",
                "[16*]c1cccc(-c2ccccn2)c1",
                "[16*]c1cccc(COCCC)c1",
                "[3*]OCCC",
                "[3*]OCc1cccc(-c2ccccn2)c1",
                "[4*]CCC",
                "[4*]Cc1cccc(-c2ccccn2)c1",
                "[8*]COCCC"
            ]
        );
        let min = BricsDecomposeOptions {
            min_fragment_size: 4,
            ..Default::default()
        };
        assert_eq!(
            brics_decompose(&m, &min).unwrap(),
            vec!["[14*]c1ccccn1", "[3*]OCCC", "[4*]Cc1cccc([16*])c1"]
        );
        let only = BricsDecomposeOptions {
            only_use_reactions: Some(vec![(0, 0)]),
            ..Default::default()
        };
        assert_eq!(
            brics_decompose(&m, &only).unwrap(),
            vec!["CCCOCc1cccc(-c2ccccn2)c1"]
        );
        let mols = brics_decompose_molecules(&m, &BricsDecomposeOptions::default()).unwrap();
        assert_eq!(mols.len(), 5);
        for (smi, mol) in &mols {
            assert_eq!(&chematic_smiles::rdkit_canonical_smiles(mol).unwrap(), smi);
        }
    }

    #[test]
    fn break_brics_bonds_explicit_and_errors() {
        let m = p("CCCOCCC(=O)c1ccccc1");
        let bonds = find_brics_bonds(&m);
        let broken = break_brics_bonds(&m, Some(&bonds[2..])).unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&broken).unwrap(),
            "[16*]c1ccccc1.[6*]C(=O)CCOCCC"
        );
        // Chiral centre at the cut keeps its parity (RDKit 2026.09.3).
        let chiral = p("CC[C@H](C)OCC");
        let cut = break_brics_bonds(&chiral, None).unwrap();
        assert_eq!(
            chematic_smiles::rdkit_canonical_smiles(&cut).unwrap(),
            "[3*]O[3*].[4*]CC.[4*][C@@H](C)CC"
        );

        let missing = [BricsBond {
            atoms: (0, 5),
            labels: ("3".into(), "4".into()),
        }];
        let err = break_brics_bonds(&m, Some(&missing)).err().unwrap();
        assert_eq!(err, FragmentationError::MissingBond(0, 5));
        assert_eq!(err.to_string(), "no bond between atoms 0 and 5");
        for bad in ["0", "17", "x"] {
            let b = [BricsBond {
                atoms: (2, 3),
                labels: (bad.into(), "4".into()),
            }];
            let err = break_brics_bonds(&m, Some(&b)).err().unwrap();
            assert_eq!(err, FragmentationError::InvalidLabel(bad.into()));
            assert!(err.to_string().contains("invalid BRICS label"));
        }
    }

    #[test]
    fn fragmentation_error_display() {
        let cases = [
            (
                FragmentationError::Reaction("r".into()),
                "fragmentation template failed: r",
            ),
            (
                FragmentationError::Unsupported("u".into()),
                "RDKit reaction semantics unsupported: u",
            ),
            (
                FragmentationError::Smiles("s".into()),
                "fragment SMILES failed: s",
            ),
            (
                FragmentationError::Sanitization,
                "a fragment failed RDKit sanitization",
            ),
        ];
        for (e, msg) in cases {
            assert_eq!(e.to_string(), msg);
        }
        let t = TransformError::ReactantCountMismatch {
            expected: 1,
            got: 2,
        };
        let msg = t.to_string();
        assert_eq!(
            FragmentationError::from(t),
            FragmentationError::Reaction(msg)
        );
        let dyn_err: &dyn std::error::Error = &FragmentationError::Sanitization;
        assert!(dyn_err.source().is_none());
    }

    #[test]
    fn recap_options_and_navigation_match_rdkit() {
        // RDKit 2026.09.3 Recap.RecapDecompose.
        let m = p("C1CC1Oc1ccccc1-c1ncc(OC)cc1");
        let h = recap_decompose(&m, &RecapOptions::default()).unwrap();
        let root_smiles = h.root().smiles.clone();
        assert_eq!(root_smiles, "COc1ccc(-c2ccccc2OC2CC2)nc1");
        let children = h.all_children(0);
        let expected_parents = [
            ("*C1CC1", 2),
            ("*c1ccccc1-c1ccc(OC)cn1", 1),
            ("*c1ccccc1*", 2),
            ("*c1ccc(OC)cn1", 2),
            ("*c1ccccc1OC1CC1", 1),
        ];
        for (smi, n_parents) in expected_parents {
            let idx = h.find(smi).unwrap();
            assert_eq!(children[smi], idx);
            assert_eq!(h.nodes[idx].parents.len(), n_parents, "{smi}");
            assert_eq!(h.ultimate_parents(idx), vec![0], "{smi}");
        }
        assert_eq!(h.ultimate_parents(0), vec![0]);
        assert_eq!(h.find("CCCC"), None);

        let expected = vec!["*c1ccc(OC)cn1", "*c1ccccc1OC1CC1"];
        let min = RecapOptions {
            min_fragment_size: 4,
            ..Default::default()
        };
        let got: Vec<_> = recap_decompose(&m, &min)
            .unwrap()
            .leaves(0)
            .into_keys()
            .collect();
        assert_eq!(got, expected);
        let only = RecapOptions {
            only_use_reactions: Some(vec![9]),
            ..Default::default()
        };
        let got: Vec<_> = recap_decompose(&m, &only)
            .unwrap()
            .leaves(0)
            .into_keys()
            .collect();
        assert_eq!(got, expected);
    }
}
