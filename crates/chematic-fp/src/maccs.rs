//! MACCS 166-bit structural keys fingerprint.
//!
//! Bit i (0-indexed) corresponds to MACCS key (i+1).
//! SMARTS patterns match the official RDKit MACCSkeys.py definitions.
//!
//! Keys without a SMARTS pattern follow RDKit's `GenMACCSKeys`:
//! - Key 1  (index 0):   never set (RDKit leaves ISOTOPE unimplemented, `'?'`)
//! - Key 125 (index 124): more than one ring whose bonds are all aromatic,
//!   over RDKit's ring info (symmetrized SSSR) of the RDKit-parity
//!   aromaticity view
//! - Key 166 (index 165): fragment count > 1 (disconnected molecule)
//!
//! For count-based keys the second tuple element is the minimum count:
//! the bit is set when `matches.len() > min_count`.

use chematic_core::Molecule;
use chematic_smarts::{
    AtomPrimitive, AtomQuery, MatchConfig, QueryMolecule, SmartsSet,
    match_vf2::{element_presence, has_at_least_distinct_embeddings, required_element_mask},
    parse_smarts,
};

const FIRST_EMBEDDING: MatchConfig = MatchConfig {
    max_matches: Some(1),
    use_chirality: false,
    use_isotopes: false,
    uniquify: false,
    max_visit_budget: None,
};

use crate::bitvec::BitVec2048;

/// `(smarts, min_count)` pairs for all 166 MACCS keys (index = key - 1).
/// Empty string or "?" → special-case key handled in `maccs()`.
static MACCS_SMARTS: &[(&str, usize)] = &[
    ("?", 0),                                                   // key 1  - ISOTOPE (special)
    ("[#104]", 0),                                              // key 2  - Atomic num >103
    ("[#32,#33,#34,#50,#51,#52,#82,#83,#84]", 0),               // key 3  - Group IVa,Va,VIa
    ("[Ac,Th,Pa,U,Np,Pu,Am,Cm,Bk,Cf,Es,Fm,Md,No,Lr]", 0),       // key 4  - Actinide
    ("[Sc,Ti,Y,Zr,Hf]", 0),                                     // key 5  - Group IIIB,IVB
    ("[La,Ce,Pr,Nd,Pm,Sm,Eu,Gd,Tb,Dy,Ho,Er,Tm,Yb,Lu]", 0),      // key 6  - Lanthanide
    ("[V,Cr,Mn,Nb,Mo,Tc,Ta,W,Re]", 0),                          // key 7  - Group VB,VIB,VIIB
    ("[!#6;!#1]1~*~*~*~1", 0),                                  // key 8  - 4M heterocycle
    ("[Fe,Co,Ni,Ru,Rh,Pd,Os,Ir,Pt]", 0),                        // key 9  - Group VIII
    ("[Be,Mg,Ca,Sr,Ba,Ra]", 0),                                 // key 10 - Group IIa
    ("*1~*~*~*~1", 0),                                          // key 11 - 4M ring
    ("[Cu,Zn,Ag,Cd,Au,Hg]", 0),                                 // key 12 - Group IB,IIB
    ("[#8]~[#7](~[#6])~[#6]", 0),                               // key 13 - ON(C)C
    ("[#16]-[#16]", 0),                                         // key 14 - S-S
    ("[#8]~[#6](~[#8])~[#8]", 0),                               // key 15 - OC(O)O
    ("[!#6;!#1]1~*~*~1", 0),                                    // key 16 - 3M heterocycle
    ("[#6]#[#6]", 0),                                           // key 17 - alkyne
    ("[#5,#13,#31,#49,#81]", 0),                                // key 18 - Group IIIA
    ("*1~*~*~*~*~*~*~1", 0),                                    // key 19 - 7M ring
    ("[#14]", 0),                                               // key 20 - Si
    ("[#6]=[#6](~[!#6;!#1])~[!#6;!#1]", 0),                     // key 21 - C=C(Q)Q
    ("*1~*~*~1", 0),                                            // key 22 - 3M ring
    ("[#7]~[#6](~[#8])~[#8]", 0),                               // key 23 - NC(O)O
    ("[#7]-[#8]", 0),                                           // key 24 - N-O
    ("[#7]~[#6](~[#7])~[#7]", 0),                               // key 25 - NC(N)N
    ("[#6]=;@[#6](@*)@*", 0), // key 26 - C=C(Q)Q in ring (RDKit MACCSkeys.py verbatim)
    ("[I]", 0),               // key 27 - I
    ("[!#6;!#1]~[CH2]~[!#6;!#1]", 0), // key 28 - QCH2Q
    ("[#15]", 0),             // key 29 - P
    ("[#6]~[!#6;!#1](~[#6])(~[#6])~*", 0), // key 30 - CQ(C)(C)A
    ("[!#6;!#1]~[F,Cl,Br,I]", 0), // key 31 - QX
    ("[#6]~[#16]~[#7]", 0),   // key 32 - CSN
    ("[#7]~[#16]", 0),        // key 33 - NS
    ("[CH2]=*", 0),           // key 34 - CH2=A
    ("[Li,Na,K,Rb,Cs,Fr]", 0), // key 35 - Alkali metal
    ("[#16R]", 0),            // key 36 - S heterocycle
    ("[#7]~[#6](~[#8])~[#7]", 0), // key 37 - NC(O)N
    ("[#7]~[#6](~[#6])~[#7]", 0), // key 38 - NC(C)N
    ("[#8]~[#16](~[#8])~[#8]", 0), // key 39 - OS(O)O
    ("[#16]-[#8]", 0),        // key 40 - S-O
    ("[#6]#[#7]", 0),         // key 41 - nitrile
    ("F", 0),                 // key 42 - F
    ("[!#6;!#1;!H0]~*~[!#6;!#1;!H0]", 0), // key 43 - QHAQH
    ("[!#1;!#6;!#7;!#8;!#9;!#14;!#15;!#16;!#17;!#35;!#53]", 0), // key 44 - OTHER
    ("[#6]=[#6]~[#7]", 0),    // key 45 - C=CN
    ("Br", 0),                // key 46 - Br
    ("[#16]~*~[#7]", 0),      // key 47 - SAN
    ("[#8]~[!#6;!#1](~[#8])(~[#8])", 0), // key 48 - OQ(O)O
    ("[!+0]", 0),             // key 49 - charged atom
    ("[#6]=[#6](~[#6])~[#6]", 0), // key 50 - C=C(C)C
    ("[#6]~[#16]~[#8]", 0),   // key 51 - CSO
    ("[#7]~[#7]", 0),         // key 52 - N-N
    ("[!#6;!#1;!H0]~*~*~*~[!#6;!#1;!H0]", 0), // key 53 - QHAAAQH
    ("[!#6;!#1;!H0]~*~*~[!#6;!#1;!H0]", 0), // key 54 - QHAAQH
    ("[#8]~[#16]~[#8]", 0),   // key 55 - OSO
    ("[#8]~[#7](~[#8])~[#6]", 0), // key 56 - ON(O)C
    ("[#8R]", 0),             // key 57 - O heterocycle
    ("[!#6;!#1]~[#16]~[!#6;!#1]", 0), // key 58 - QSQ
    ("[#16]!:*:*", 0),        // key 59 - S-nonarom-arom chain
    ("[#16]=[#8]", 0),        // key 60 - S=O
    ("*~[#16](~*)~*", 0),     // key 61 - AS(A)A
    ("*@*!@*@*", 0),          // key 62 - ring-open-ring
    ("[#7]=[#8]", 0),         // key 63 - N=O
    ("*@*!@[#16]", 0),        // key 64 - ring-open-S
    ("c:n", 0),               // key 65 - aromatic C-N
    ("[#6]~[#6](~[#6])(~[#6])~*", 0), // key 66 - quaternary C
    ("[!#6;!#1]~[#16]", 0),   // key 67 - QS
    ("[!#6;!#1;!H0]~[!#6;!#1;!H0]", 0), // key 68 - QHQH
    ("[!#6;!#1]~[!#6;!#1;!H0]", 0), // key 69 - QQH
    ("[!#6;!#1]~[#7]~[!#6;!#1]", 0), // key 70 - QNQ
    ("[#7]~[#8]", 0),         // key 71 - N-O (any bond)
    ("[#8]~*~*~[#8]", 0),     // key 72 - O..O (2 bonds)
    ("[#16]=*", 0),           // key 73 - S=A
    ("[CH3]~*~[CH3]", 0),     // key 74 - CH3-A-CH3
    ("*!@[#7]@*", 0),         // key 75 - open-N-ring
    ("[#6]=[#6](~*)~*", 0),   // key 76 - C=C(A)A
    ("[#7]~*~[#7]", 0),       // key 77 - N-A-N
    ("[#6]=[#7]", 0),         // key 78 - C=N
    ("[#7]~*~*~[#7]", 0),     // key 79 - N-A-A-N
    ("[#7]~*~*~*~[#7]", 0),   // key 80 - N-A-A-A-N
    ("[#16]~*(~*)~*", 0),     // key 81 - S(A)A
    ("*~[CH2]~[!#6;!#1;!H0]", 0), // key 82 - A-CH2-QH
    ("[!#6;!#1]1~*~*~*~*~1", 0), // key 83 - 5M heterocycle
    ("[NH2]", 0),             // key 84 - NH2
    ("[#6]~[#7](~[#6])~[#6]", 0), // key 85 - tertiary N
    ("[C;H2,H3][!#6;!#1][C;H2,H3]", 0), // key 86 - CH2/CH3 Q CH2/CH3
    ("[F,Cl,Br,I]!@*@*", 0),  // key 87 - X-open-ring
    ("[#16]", 0),             // key 88 - any S
    ("[#8]~*~*~*~[#8]", 0),   // key 89 - O..O (3 bonds)
    (
        "[$([!#6;!#1;!H0]~*~*~[CH2]~*),$([!#6;!#1;!H0;R]1@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~[R]1@[R]@[CH2;R]1)]",
        0,
    ), // key 90
    (
        "[$([!#6;!#1;!H0]~*~*~*~[CH2]~*),$([!#6;!#1;!H0;R]1@[R]@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~[R]1@[R]@[R]@[CH2;R]1),$([!#6;!#1;!H0]~*~[R]1@[R]@[CH2;R]1)]",
        0,
    ), // key 91
    ("[#8]~[#6](~[#7])~[#6]", 0), // key 92 - OC(N)C
    ("[!#6;!#1]~[CH3]", 0),   // key 93 - Q-CH3
    ("[!#6;!#1]~[#7]", 0),    // key 94 - Q-N
    ("[#7]~*~*~[#8]", 0),     // key 95 - N-A-A-O
    ("*1~*~*~*~*~1", 0),      // key 96 - 5M ring
    ("[#7]~*~*~*~[#8]", 0),   // key 97 - N-A-A-A-O
    ("[!#6;!#1]1~*~*~*~*~*~1", 0), // key 98 - 6M heterocycle
    ("[#6]=[#6]", 0),         // key 99 - C=C
    ("*~[CH2]~[#7]", 0),      // key 100 - A-CH2-N
    (
        "[$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1),$([R]@1@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]@[R]1)]",
        0,
    ), // key 101 - 8-14M ring (the 14-membered alternative was missing)
    ("[!#6;!#1]~[#8]", 0),    // key 102 - Q-O
    ("Cl", 0),                // key 103 - Cl
    ("[!#6;!#1;!H0]~*~[CH2]~*", 0), // key 104 - QH-A-CH2-A
    ("*@*(@*)@*", 0),         // key 105 - ring branch
    ("[!#6;!#1]~*(~[!#6;!#1])~[!#6;!#1]", 0), // key 106 - QA(Q)Q
    ("[F,Cl,Br,I]~*(~*)~*", 0), // key 107 - X-A(A)A
    ("[CH3]~*~*~*~[CH2]~*", 0), // key 108 - CH3-A-A-A-CH2-A
    ("*~[CH2]~[#8]", 0),      // key 109 - A-CH2-O
    ("[#7]~[#6]~[#8]", 0),    // key 110 - NCO
    ("[#7]~*~[CH2]~*", 0),    // key 111 - N-A-CH2-A
    ("*~*(~*)(~*)~*", 0),     // key 112 - branched atom
    ("[#8]!:*:*", 0),         // key 113 - O-nonarom-arom
    ("[CH3]~[CH2]~*", 0),     // key 114 - CH3-CH2-A
    ("[CH3]~*~[CH2]~*", 0),   // key 115 - CH3-A-CH2-A
    ("[$([CH3]~*~*~[CH2]~*),$([CH3]~*1~*~[CH2]1)]", 0), // key 116 - CH3-A-A-CH2
    ("[#7]~*~[#8]", 0),       // key 117 - N-A-O
    ("[$(*~[CH2]~[CH2]~*),$(*1~[CH2]~[CH2]1)]", 1), // key 118 - ACH2CH2A > 1
    ("[#7]=*", 0),            // key 119 - N=A
    ("[!#6;R]", 1),           // key 120 - het in ring > 1
    ("[#7;R]", 0),            // key 121 - N heterocycle
    ("*~[#7](~*)~*", 0),      // key 122 - AN(A)A
    ("[#8]~[#6]~[#8]", 0),    // key 123 - OCO
    ("[!#6;!#1]~[!#6;!#1]", 0), // key 124 - QQ
    ("?", 0),                 // key 125 - aromatic ring > 1 (special)
    ("*!@[#8]!@*", 0),        // key 126 - A-open-O-open-A
    ("*@*!@[#8]", 1),         // key 127 - ring-open-O > 1
    (
        "[$(*~[CH2]~*~*~*~[CH2]~*),$([R]1@[CH2;R]@[R]@[R]@[R]@[CH2;R]1),$(*~[CH2]~[R]1@[R]@[R]@[CH2;R]1),$(*~[CH2]~*~[R]1@[R]@[CH2;R]1)]",
        0,
    ), // key 128
    (
        "[$(*~[CH2]~*~*~[CH2]~*),$([R]1@[CH2;R]@[R]@[R]@[CH2;R]1),$(*~[CH2]~[R]1@[R]@[CH2;R]1),$(*~[CH2]~*1~*~[CH2]1)]",
        0,
    ), // key 129
    ("[!#6;!#1]~[!#6;!#1]", 1), // key 130 - QQ > 1
    ("[!#6;!#1;!H0]", 1),     // key 131 - QH > 1
    ("[#8]~*~[CH2]~*", 0),    // key 132 - O-A-CH2-A
    ("*@*!@[#7]", 0),         // key 133 - ring-open-N
    ("[F,Cl,Br,I]", 0),       // key 134 - halogen
    ("[#7]!:*:*", 0),         // key 135 - N-nonarom-arom
    ("[#8]=*", 1),            // key 136 - O=A > 1
    ("[!C;!c;R]", 0),         // key 137 - non-C in ring
    ("[!#6;!#1]~[CH2]~*", 1), // key 138 - QCH2A > 1
    ("[O;!H0]", 0),           // key 139 - OH
    ("[#8]", 3),              // key 140 - O > 3
    ("[CH3]", 2),             // key 141 - CH3 > 2
    ("[#7]", 1),              // key 142 - N > 1
    ("*@*!@[#8]", 0),         // key 143 - ring-open-O
    ("*!:*:*!:*", 0),         // key 144 - nonarom-arom-nonarom
    ("*1~*~*~*~*~*~1", 1),    // key 145 - 6M ring > 1
    ("[#8]", 2),              // key 146 - O > 2
    ("[$(*~[CH2]~[CH2]~*),$([R]1@[CH2;R]@[CH2;R]1)]", 0), // key 147 - ACH2CH2A
    ("*~[!#6;!#1](~*)~*", 0), // key 148 - AQ(A)A
    ("[C;H3,H4]", 1),         // key 149 - CH3 > 1
    ("*!@*@*!@*", 0),         // key 150 - open-ring-open
    ("[#7;!H0]", 0),          // key 151 - NH
    ("[#8]~[#6](~[#6])~[#6]", 0), // key 152 - OC(C)C
    ("[!#6;!#1]~[CH2]~*", 0), // key 153 - QCH2A
    ("[#6]=[#8]", 0),         // key 154 - C=O
    ("*!@[CH2]!@*", 0),       // key 155 - open-CH2-open
    ("[#7]~*(~*)~*", 0),      // key 156 - NA(A)A
    ("[#6]-[#8]", 0),         // key 157 - C-O
    ("[#6]-[#7]", 0),         // key 158 - C-N
    ("[#8]", 1),              // key 159 - O > 1
    ("[C;H3,H4]", 0),         // key 160 - CH3
    ("[#7]", 0),              // key 161 - N
    ("[a]", 0),               // key 162 - aromatic atom
    ("*1~*~*~*~*~*~1", 0),    // key 163 - 6M ring
    ("[#8]", 0),              // key 164 - O
    ("[R]", 0),               // key 165 - ring atom
    ("?", 0),                 // key 166 - fragments > 1 (special)
];

// Two distinct aromatic simple cycles require cycle rank at least two in
// the aromatic-bond subgraph. Parallel edges and loops can only weaken this
// necessary condition, so unusual multigraphs remain safe to pass through.
fn aromatic_cycle_rank_at_least_two(mol: &Molecule) -> bool {
    let mut parent: Vec<usize> = (0..mol.atom_count()).collect();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut cycles = 0;
    for (_, bond) in mol.bonds() {
        if bond.order != chematic_core::BondOrder::Aromatic {
            continue;
        }
        let a = root(&mut parent, bond.atom1.0 as usize);
        let b = root(&mut parent, bond.atom2.0 as usize);
        if a == b {
            cycles += 1;
            if cycles == 2 {
                return true;
            }
        } else {
            parent[a] = b;
        }
    }
    false
}

fn count_aromatic_rings(mol: &Molecule) -> usize {
    // RDKit key 125 counts rings of the molecule's RingInfo (symmetrized
    // SSSR) whose *bonds* are all aromatic, after RDKit aromaticity.
    chematic_perception::find_symmetrized_sssr(mol)
        .rings()
        .iter()
        .filter(|ring| {
            (0..ring.len()).all(|i| {
                mol.bond_between(ring[i], ring[(i + 1) % ring.len()])
                    .is_some_and(|(_, bond)| bond.order == chematic_core::BondOrder::Aromatic)
            })
        })
        .count()
}

/// MACCS SMARTS parsed once per process, split by how a key is decided.
struct MaccsQueries {
    /// Existence keys (`min_count == 0`) as one compiled set, and the MACCS
    /// bit index of each set entry.
    existence: SmartsSet,
    existence_bits: Vec<usize>,
    /// Count keys: `(bit, query, required element mask, min_count)`.
    counted: Vec<(usize, QueryMolecule, u128, usize)>,
    /// Existence keys of the form `*1~*~...~1`: `(bit, ring size)`.
    any_rings: Vec<(usize, usize)>,
    ring_shapes: SmartsSet,
    ring_shape_bits: Vec<usize>,
    recursive_sets: Vec<(usize, SmartsSet)>,
}

/// The ring size `k` when `pattern` is `*1~*~...~1` (k wildcard atoms joined
/// by any-bonds into one cycle).
fn any_ring_size(pattern: &str) -> Option<usize> {
    let inner = pattern.strip_prefix("*1")?.strip_suffix("~1")?;
    let k = 1 + inner.matches("~*").count();
    (k >= 3 && inner.len() == 2 * (k - 1)).then_some(k)
}

/// `true` when the graph has a simple cycle of exactly `k` atoms, over every
/// bond (`~` matches any bond and `*` any atom, so this is exactly whether
/// `*1~*~...~1` has an embedding). Searched in the 2-core, which holds every
/// cycle, from each atom as the cycle's smallest index.
fn cycle_core(mol: &Molecule) -> (Vec<Vec<usize>>, Vec<bool>) {
    let n = mol.atom_count();
    let adj: Vec<Vec<usize>> = (0..n)
        .map(|i| {
            let mut v: Vec<usize> = mol
                .neighbors(chematic_core::AtomIdx(i as u32))
                .map(|(nb, _)| nb.0 as usize)
                .filter(|&nb| nb != i)
                .collect();
            v.sort_unstable();
            v.dedup();
            v
        })
        .collect();
    // 2-core: repeatedly drop atoms with fewer than two live neighbours.
    let mut degree: Vec<usize> = adj.iter().map(Vec::len).collect();
    let mut alive = vec![true; n];
    let mut stack: Vec<usize> = (0..n).filter(|&i| degree[i] < 2).collect();
    while let Some(a) = stack.pop() {
        if !alive[a] {
            continue;
        }
        alive[a] = false;
        for &b in &adj[a] {
            if alive[b] {
                degree[b] -= 1;
                if degree[b] == 1 {
                    stack.push(b);
                }
            }
        }
    }
    (adj, alive)
}

fn has_simple_cycle_in_core(adj: &[Vec<usize>], alive: &[bool], k: usize) -> bool {
    let n = adj.len();
    if n < k {
        return false;
    }
    fn extend(
        adj: &[Vec<usize>],
        alive: &[bool],
        on_path: &mut [bool],
        start: usize,
        last: usize,
        len: usize,
        k: usize,
    ) -> bool {
        if len == k {
            return adj[last].binary_search(&start).is_ok();
        }
        for &next in &adj[last] {
            if next > start && alive[next] && !on_path[next] {
                on_path[next] = true;
                let found = extend(adj, alive, on_path, start, next, len + 1, k);
                on_path[next] = false;
                if found {
                    return true;
                }
            }
        }
        false
    }
    let mut on_path = vec![false; n];
    (0..n).filter(|&s| alive[s]).any(|s| {
        on_path[s] = true;
        let found = extend(adj, alive, &mut on_path, s, s, 1, k);
        on_path[s] = false;
        found
    })
}

// Key 145 counts different sets of six atoms participating in a simple
// six-cycle. Different traversals on the same atoms are one match.
fn has_two_six_cycles(adj: &[Vec<usize>], alive: &[bool]) -> bool {
    fn extend(
        adj: &[Vec<usize>],
        alive: &[bool],
        path: &mut [usize; 6],
        len: usize,
        first: &mut Option<[usize; 6]>,
    ) -> bool {
        if len == 6 {
            if adj[path[5]].binary_search(&path[0]).is_err() {
                return false;
            }
            let mut atoms = *path;
            atoms.sort_unstable();
            if let Some(previous) = first {
                return *previous != atoms;
            }
            *first = Some(atoms);
            return false;
        }
        for &next in &adj[path[len - 1]] {
            if next > path[0] && alive[next] && !path[..len].contains(&next) {
                path[len] = next;
                if extend(adj, alive, path, len + 1, first) {
                    return true;
                }
            }
        }
        false
    }
    if alive.iter().filter(|&&x| x).count() < 6 {
        return false;
    }
    let mut first = None;
    let mut path = [0; 6];
    for start in 0..adj.len() {
        if alive[start] {
            path[0] = start;
            if extend(adj, alive, &mut path, 1, &mut first) {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
fn has_simple_cycle(mol: &Molecule, k: usize) -> bool {
    let (adjacency, alive) = cycle_core(mol);
    has_simple_cycle_in_core(&adjacency, &alive, k)
}

// Each alternative of a single-atom recursive disjunction can be searched
// independently, stopping at the first match.
fn recursive_alternatives(query: &QueryMolecule) -> Option<Vec<QueryMolecule>> {
    fn collect(atom: &AtomQuery, out: &mut Vec<QueryMolecule>) -> bool {
        match atom {
            AtomQuery::Or(a, b) => collect(a, out) && collect(b, out),
            AtomQuery::Primitive(AtomPrimitive::Recursive(inner)) => {
                out.push((**inner).clone());
                true
            }
            _ => false,
        }
    }
    if query.atoms.len() != 1 || !query.bonds.is_empty() {
        return None;
    }
    let mut alternatives = Vec::new();
    collect(&query.atoms[0].query, &mut alternatives).then_some(alternatives)
}

fn maccs_queries() -> &'static MaccsQueries {
    static QUERIES: std::sync::OnceLock<MaccsQueries> = std::sync::OnceLock::new();
    QUERIES.get_or_init(|| {
        let mut existence = Vec::new();
        let mut existence_bits = Vec::new();
        let mut counted = Vec::new();
        let mut any_rings = Vec::new();
        let mut ring_shapes = Vec::new();
        let mut ring_shape_bits = Vec::new();
        let mut recursive_sets = Vec::new();
        for (bit, &(pattern, min_count)) in MACCS_SMARTS.iter().enumerate() {
            // Placeholder ("?"/empty) and unparsable patterns leave the bit unset.
            if pattern == "?" || pattern.is_empty() {
                continue;
            }
            if min_count == 0
                && let Some(k) = any_ring_size(pattern)
            {
                any_rings.push((bit, k));
                continue;
            }
            let Ok(query) = parse_smarts(pattern) else {
                continue;
            };
            if bit == 100 || bit == 144 {
                continue;
            } else if [61, 104, 149].contains(&bit) {
                ring_shapes.push(query);
                ring_shape_bits.push(bit);
            } else if (bit == 127 || bit == 128)
                && let Some(alternatives) = recursive_alternatives(&query)
            {
                recursive_sets.push((
                    bit,
                    SmartsSet::new(alternatives).with_config(FIRST_EMBEDDING),
                ));
            } else if min_count == 0 {
                existence.push(query);
                existence_bits.push(bit);
            } else {
                let required = required_element_mask(&query);
                counted.push((bit, query, required, min_count));
            }
        }
        MaccsQueries {
            existence: SmartsSet::new(existence).with_config(FIRST_EMBEDDING),
            existence_bits,
            counted,
            any_rings,
            ring_shapes: SmartsSet::new(ring_shapes).with_config(FIRST_EMBEDDING),
            ring_shape_bits,
            recursive_sets,
        }
    })
}

/// Compute the MACCS 166-bit structural keys fingerprint for `mol`.
///
/// Bit `i` (0-indexed) corresponds to MACCS key `i+1`. Keys 1, 125, and 166
/// use code-only logic; all other keys use SMARTS matching.
/// For count-based keys (14 total), the bit is set only when the match count
/// exceeds the threshold stored in `MACCS_SMARTS`.
pub fn maccs(mol: &Molecule) -> BitVec2048 {
    if let Some(h) = chematic_smiles::rdkit_hydrogen_suppressed(mol) {
        return maccs(&h);
    }
    // Match on the RDKit-perceived aromatic view (RDKit computes MACCS on a
    // sanitized molecule), so Kekule and aromatic spellings agree.
    chematic_perception::with_rdkit_parity_view(mol, |view| maccs_on(view.unwrap_or(mol)))
}

// Key 101 is a simple 8–14 atom cycle whose atoms and bonds satisfy
// the same ring predicates as SMARTS [R] and @.
fn has_large_smarts_ring(mol: &Molecule) -> bool {
    let rings = chematic_perception::find_sssr_shared(mol);
    let ring_atoms = chematic_perception::ring_atom_flags(mol);
    let mut adjacency = vec![Vec::new(); mol.atom_count()];
    for (_, bond) in mol.bonds() {
        let a = bond.atom1.0 as usize;
        let b = bond.atom2.0 as usize;
        if a != b
            && ring_atoms[a]
            && ring_atoms[b]
            && bond.order != chematic_core::BondOrder::Dative
            && rings
                .rings()
                .iter()
                .any(|ring| ring.contains(&bond.atom1) && ring.contains(&bond.atom2))
        {
            adjacency[a].push(b);
            adjacency[b].push(a);
        }
    }
    for neighbors in &mut adjacency {
        neighbors.sort_unstable();
        neighbors.dedup();
    }
    (8..=14).any(|size| has_simple_cycle_in_core(&adjacency, &ring_atoms, size))
}

// Handle three wildcard-only ring patterns using the same SSSR-based
// bond predicate as SMARTS @. Unusual multigraphs use the matcher.
fn ring_shape_keys(mol: &Molecule) -> Option<[bool; 3]> {
    let rings = chematic_perception::find_sssr_shared(mol);
    let mut adjacency: Vec<Vec<(usize, bool)>> = vec![Vec::new(); mol.atom_count()];
    for (_, bond) in mol.bonds() {
        let a = bond.atom1.0 as usize;
        let b = bond.atom2.0 as usize;
        if a == b || adjacency[a].iter().any(|&(other, _)| other == b) {
            return None;
        }
        let in_ring = bond.order != chematic_core::BondOrder::Dative
            && rings
                .rings()
                .iter()
                .any(|ring| ring.contains(&bond.atom1) && ring.contains(&bond.atom2));
        adjacency[a].push((b, in_ring));
        adjacency[b].push((a, in_ring));
    }
    let mut hits = [false; 3];
    for a in 0..adjacency.len() {
        if adjacency[a].iter().filter(|(_, in_ring)| *in_ring).count() >= 3 {
            hits[1] = true;
        }
        for &(b, middle_ring) in &adjacency[a] {
            if (middle_ring && hits[2]) || (!middle_ring && hits[0]) {
                continue;
            }
            for &(left, left_ring) in &adjacency[a] {
                if left == b || left_ring == middle_ring {
                    continue;
                }
                for &(right, right_ring) in &adjacency[b] {
                    if right != a && right != left && right_ring == left_ring {
                        if middle_ring {
                            hits[2] = true;
                        } else {
                            hits[0] = true;
                        }
                    }
                }
            }
        }
        if hits.iter().all(|&hit| hit) {
            break;
        }
    }
    Some(hits)
}

fn maccs_on(mol: &Molecule) -> BitVec2048 {
    let mut fp = BitVec2048::new();
    let queries = maccs_queries();

    // Uniquified matches are non-empty exactly when any embedding exists, so
    // "count > 0" is the set's existence answer: one shared pass with the
    // same result as one `has_match_with_config` call per key.
    queries
        .existence
        .for_each_match(mol, |i| fp.set(queries.existence_bits[i]));

    let (ring_adjacency, ring_core) = cycle_core(mol);
    // A k-cycle needs at least k atoms in the graph 2-core.
    let ring_core_size = ring_core.iter().filter(|&&alive| alive).count();
    if ring_core_size != 0 || mol.bonds().any(|(_, bond)| bond.atom1 == bond.atom2) {
        if let Some(hits) = ring_shape_keys(mol) {
            for (index, hit) in hits.into_iter().enumerate() {
                if hit {
                    fp.set(queries.ring_shape_bits[index]);
                }
            }
        } else {
            queries
                .ring_shapes
                .for_each_match(mol, |index| fp.set(queries.ring_shape_bits[index]));
        }
    }
    for &(bit, k) in &queries.any_rings {
        if ring_core_size >= k && has_simple_cycle_in_core(&ring_adjacency, &ring_core, k) {
            fp.set(bit);
        }
    }

    if has_two_six_cycles(&ring_adjacency, &ring_core) {
        fp.set(144);
    }

    if ring_core_size >= 8 && has_large_smarts_ring(mol) {
        fp.set(100);
    }

    for (bit, set) in &queries.recursive_sets {
        if set.any_match(mol) {
            fp.set(*bit);
        }
    }

    let elements = element_presence(mol);
    for (bit, query, required, min_count) in &queries.counted {
        if elements & *required != *required {
            continue;
        }
        if has_at_least_distinct_embeddings(query, mol, min_count + 1) {
            fp.set(*bit);
        }
    }

    // Key 1 (index 0) stays unset: RDKit's MACCS definition marks ISOTOPE
    // as unimplemented ('?') and never sets it.

    // Key 125 (index 124): aromatic ring count > 1
    if aromatic_cycle_rank_at_least_two(mol) && count_aromatic_rings(mol) > 1 {
        fp.set(124);
    }

    // Key 166 (index 165): fragment count > 1 (disconnected molecule)
    if !mol.is_connected() {
        fp.set(165);
    }

    fp
}

#[cfg(test)]
mod tests {
    use super::*;
    use chematic_smiles::parse;

    #[test]
    fn six_cycle_count_matches_original_smarts() {
        let query = parse_smarts(MACCS_SMARTS[144].0).unwrap();
        for text in [
            "CCCC",
            "C1CCCCC1",
            "C1CCCCC1.C1CCCCC1",
            "c1ccc2ccccc2c1",
            "C12C3C4C1C5C2C3C45",
            "C1CCC2(CC1)CCCC2",
            "C1CC2CCC1C2",
        ] {
            let molecule = parse(text).unwrap();
            let (adj, core) = cycle_core(&molecule);
            assert_eq!(
                has_two_six_cycles(&adj, &core),
                has_at_least_distinct_embeddings(&query, &molecule, 2),
                "{text}"
            );
        }
    }

    #[test]
    fn aromatic_cycle_screen_preserves_ring_count() {
        for text in [
            "CCCC",
            "c1ccccc1",
            "c1ccccc1.c1ccccc1",
            "c1ccc2ccccc2c1",
            "C1CCCCC1",
            "C1=CC=CC=C1",
        ] {
            let molecule = parse(text).unwrap();
            assert!(
                !(!aromatic_cycle_rank_at_least_two(&molecule)
                    && count_aromatic_rings(&molecule) > 1),
                "{text}"
            );
        }
    }

    #[test]
    fn ring_shapes_match_original_patterns() {
        let bits = [61, 104, 149];
        let queries: Vec<_> = bits
            .iter()
            .map(|&bit| parse_smarts(MACCS_SMARTS[bit].0).unwrap())
            .collect();
        for text in [
            "C1CCCCC1",
            "C1CC1CC1CC1",
            "C1CCC2CCCCC2C1",
            "C12CCCCC1CCCC2",
            "C1CC1.C1CC1",
            "C1CCCCC1CC1CCCCC1",
            "C1C2C3C1C23",
        ] {
            let molecule = parse(text).unwrap();
            let actual = ring_shape_keys(&molecule).unwrap();
            for i in 0..3 {
                let expected = chematic_smarts::has_match_with_config(
                    &queries[i],
                    &molecule,
                    &FIRST_EMBEDDING,
                );
                assert_eq!(actual[i], expected, "{text}, key {}", bits[i] + 1);
            }
        }
    }

    #[test]
    fn large_ring_screen_matches_original_smarts() {
        let query = parse_smarts(MACCS_SMARTS[100].0).unwrap();
        for text in [
            "CCCC",
            "C1CCCCC1",
            "C1CCCCCCC1",
            "C1CCCCCCCCCCCCC1",
            "C1CCCCC1.C1CCCCC1",
            "C12CCCCC1CCCCCC2",
            "C1CC2CCC1C2",
        ] {
            let molecule = parse(text).unwrap();
            let actual = maccs(&molecule).get(100);
            let expected =
                chematic_smarts::has_match_with_config(&query, &molecule, &FIRST_EMBEDDING);
            assert_eq!(actual, expected, "{text}");
        }
    }

    #[test]
    fn any_ring_keys_equal_their_smarts() {
        assert_eq!(any_ring_size("*1~*~*~1"), Some(3));
        assert_eq!(any_ring_size("*1~*~*~*~*~*~*~1"), Some(7));
        assert_eq!(any_ring_size("[#6]1~*~*~1"), None);
        assert_eq!(any_ring_size("*1~*~*-*~1"), None);
        let config = FIRST_EMBEDDING;
        for smiles in [
            "C1CC1",
            "C1CCC1",
            "C12C3C4C1C5C2C3C45",
            "C1CC2CCC1C2",
            "C1CCC2(CC1)CCC2",
            "c1ccc2ccccc2c1",
            "C1CCCCCCCCCCC1",
            "C1CCC2CC3CCCC3CC2C1",
            "[Fe]C1CCC1",
            "C1CC[Fe]2(CC1)CCC2",
            "CCCC.c1ccccc1",
            "C1=CC=CC=C1C1=CC=CC=C1",
            "[2H]C1([2H])CCC1",
            "C12CC1C2",
        ] {
            let m = parse(smiles).unwrap();
            for k in 3..=8 {
                let pattern = format!("*1{}~1", "~*".repeat(k - 1));
                let query = parse_smarts(&pattern).unwrap();
                assert_eq!(
                    has_simple_cycle(&m, k),
                    chematic_smarts::has_match_with_config(&query, &m, &config),
                    "{smiles} k={k}"
                );
            }
        }
    }

    #[test]
    fn ring_core_size_shortcut_preserves_cycle_results() {
        for smiles in [
            "CCCCCCCCCCCCCCCC",
            "C1CC1CCCCCCCCCCCC",
            "C1CCC1.CCCCCCCCC",
            "C1CC2CCC1C2",
            "C12CCCCC1CCCC2",
            "C1CCCCC1.C1CCCCCC1",
        ] {
            let mol = parse(smiles).unwrap();
            let (adj, alive) = cycle_core(&mol);
            let size = alive.iter().filter(|&&atom| atom).count();
            for k in 3..=14 {
                let baseline = has_simple_cycle_in_core(&adj, &alive, k);
                let screened = size >= k && has_simple_cycle_in_core(&adj, &alive, k);
                assert_eq!(baseline, screened, "{smiles} ring size {k}");
            }
        }
    }

    #[test]
    fn existence_set_equals_one_match_per_key() {
        // The compiled set must set exactly the keys a per-key
        // `has_match_with_config` call sets.
        let queries = maccs_queries();
        for smiles in [
            "CC(=O)Oc1ccccc1C(=O)O",
            "C1CC1C2CCC2",
            "O=C1NC(=O)C(c2ccccc2)(CC)C1",
            "[Fe].ClCCl.C#CC(N)S(=O)(=O)O",
            "C1CCCCCC1N=C=S",
            "OC(=O)C(F)(F)F.CN1CCN(CC1)c1ccc2ncccc2c1",
        ] {
            let m = parse(smiles).unwrap();
            chematic_perception::with_rdkit_parity_view(&m, |view| {
                let view = view.unwrap_or(&m);
                let by_set = queries.existence.matching_indices(view);
                let by_key: Vec<usize> = (0..queries.existence.len())
                    .filter(|&i| {
                        chematic_smarts::has_match_with_config(
                            queries.existence.query(i).unwrap(),
                            view,
                            &FIRST_EMBEDDING,
                        )
                    })
                    .collect();
                assert_eq!(by_set, by_key, "{smiles}");
            });
        }
    }

    #[test]
    fn maccs_benzene_has_aromatic_bits() {
        let mol = parse("c1ccccc1").unwrap();
        let fp = maccs(&mol);
        assert!(
            fp.get(161),
            "key 162 (any aromatic atom) should be set for benzene"
        );
        assert!(fp.get(162), "key 163 (6M ring) should be set for benzene");
        assert!(fp.get(164), "key 165 (ring atom) should be set for benzene");
    }

    #[test]
    fn maccs_benzene_aromatic_ring_gt1_not_set() {
        // Benzene has exactly 1 aromatic ring → key 125 should NOT be set
        let mol = parse("c1ccccc1").unwrap();
        let fp = maccs(&mol);
        assert!(
            !fp.get(124),
            "benzene has only 1 aromatic ring; key 125 must be 0"
        );
    }

    #[test]
    fn maccs_naphthalene_aromatic_ring_gt1_set() {
        // Naphthalene has 2 aromatic rings → key 125 should be set
        let mol = parse("c1ccc2ccccc2c1").unwrap();
        let fp = maccs(&mol);
        assert!(
            fp.get(124),
            "naphthalene has 2 aromatic rings; key 125 must be 1"
        );
    }

    #[test]
    fn maccs_ethanol_has_oxygen_bits() {
        let mol = parse("CCO").unwrap();
        let fp = maccs(&mol);
        assert!(fp.get(163), "key 164 (O) should be set for ethanol");
        assert!(fp.get(156), "key 157 (C-O) should be set for ethanol");
        assert!(fp.get(138), "key 139 (OH) should be set for ethanol");
    }

    #[test]
    fn maccs_isotope_key_is_never_set_like_rdkit() {
        // RDKit MACCSkeys.py defines key 1 (ISOTOPE) as '?' and never sets it
        // (RDKit 2026.03.6: GenMACCSKeys([13CH4]) has no bit 1).
        let labeled = parse("[13CH4]").unwrap();
        assert!(
            !maccs(&labeled).get(0),
            "key 1 must stay unset, as in RDKit"
        );
    }

    #[test]
    fn maccs_fragment_key() {
        // NaCl ([Na+].[Cl-]) is disconnected → key 166 should be set
        let salt = parse("[Na+].[Cl-]").unwrap();
        let ethanol = parse("CCO").unwrap();
        assert!(
            maccs(&salt).get(165),
            "key 166 should be set for [Na+].[Cl-]"
        );
        assert!(
            !maccs(&ethanol).get(165),
            "key 166 should not be set for CCO"
        );
    }

    #[test]
    fn maccs_oxygen_count_keys() {
        // Citric acid has 6 O → keys 159/146/140 (O>1, O>2, O>3) should be set
        let citric = parse("OC(CC(O)(C(=O)O)C(=O)O)(C(=O)O)").unwrap();
        let fp = maccs(&citric);
        assert!(fp.get(158), "key 159 (O>1) should be set for citric acid");
        assert!(fp.get(145), "key 146 (O>2) should be set for citric acid");
        assert!(fp.get(139), "key 140 (O>3) should be set for citric acid");
    }

    #[test]
    fn maccs_nitrile_key() {
        let mol = parse("CC#N").unwrap();
        let fp = maccs(&mol);
        assert!(
            fp.get(40),
            "key 41 (C#N nitrile) should be set for acetonitrile"
        );
    }

    #[test]
    fn maccs_bromine_key() {
        let mol = parse("c1ccccc1Br").unwrap();
        let fp = maccs(&mol);
        assert!(fp.get(45), "key 46 (Br) should be set for bromobenzene");
    }

    #[test]
    fn maccs_carbonyl_key() {
        let mol = parse("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let fp = maccs(&mol);
        assert!(fp.get(153), "key 154 (C=O) should be set for aspirin");
    }

    #[test]
    fn maccs_deterministic() {
        let mol = parse("c1ccccc1").unwrap();
        assert_eq!(maccs(&mol), maccs(&mol));
    }

    #[test]
    fn maccs_n_gt1_key() {
        // Ethylenediamine has 2 N → key 142 (N>1) should be set
        let mol = parse("NCCN").unwrap();
        let fp = maccs(&mol);
        assert!(
            fp.get(141),
            "key 142 (N>1) should be set for ethylenediamine"
        );
    }

    #[test]
    fn maccs_key26_ring_double_bond() {
        // RDKit key 26 is `[#6]=;@[#6](@*)@*`: a ring C=C whose second carbon
        // has two further ring bonds. RDKit 2026.03.6 oracle: octalin (fused
        // ring C=C) sets it; cyclohexene and ethylene do not.
        let fused = parse("C1CCC2=C(C1)CCCC2").unwrap();
        assert!(maccs(&fused).get(25), "fused ring C=C should set key 26");
        let cyclohexene = parse("C1=CCCCC1").unwrap();
        assert!(
            !maccs(&cyclohexene).get(25),
            "cyclohexene must not set key 26"
        );
        let ethylene = parse("C=C").unwrap();
        assert!(!maccs(&ethylene).get(25), "acyclic C=C must not set key 26");
    }

    #[test]
    fn all_maccs_smarts_parse() {
        let mut failed = Vec::new();
        for (i, &(pattern, _)) in MACCS_SMARTS.iter().enumerate() {
            if pattern == "?" || pattern.is_empty() {
                continue;
            }
            failed.extend(parse_smarts(pattern).err().map(|_| (i + 1, pattern)));
        }
        assert!(
            failed.is_empty(),
            "MACCS SMARTS parse failures: {:?}",
            failed
        );
    }
}
