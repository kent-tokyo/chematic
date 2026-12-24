use super::*;
use chematic_smiles::parse;

fn mol(s: &str) -> Molecule {
    parse(s).unwrap()
}

#[test]
fn test_aldehyde_non_automorphic_arm_tie() {
    // Aldehyde anchored at the carbonyl carbon; the alpha carbon (one atom
    // out) has an ethyl arm AND an isopropyl arm, both terminating at the
    // SAME BFS depth from the anchor -- the exact same non-automorphic-tie
    // shape that broke find_longest_c_chain, but for chain_from_anchor's
    // functional-group-anchored chains, which an earlier investigation
    // (during this same round) assessed as "not reachable in practice" --
    // wrong, per the same "couldn't find a counterexample != safe" lesson.
    // Both spellings are the SAME molecule (alpha C bonded to CHO, ethyl,
    // and isopropyl), just starting the SMILES from a different arm; before
    // the fix, "O=CC(CC)C(C)C" gave "2-ethyl-3-methylbutanal" (correct) while
    // "CC(C)C(CC)C=O" gave "2-propylbutanal" (wrong chain choice, plus the
    // same branched-isopropyl-mislabeled-as-linear-propyl bug seen in #4).
    assert_eq!(
        name(&mol("O=CC(CC)C(C)C")).unwrap(),
        "2-ethyl-3-methylbutanal"
    );
    assert_eq!(
        name(&mol("CC(C)C(CC)C=O")).unwrap(),
        "2-ethyl-3-methylbutanal"
    );
}

#[test]
fn test_acid_and_amide_non_automorphic_arm_tie() {
    // Same non-automorphic-tie shape (ethyl arm + isopropyl arm at equal
    // depth from the anchor) as test_aldehyde_non_automorphic_arm_tie, for
    // the other two anchor_chain_and_substituents callers: the carboxylic
    // acid and amide paths.
    assert_eq!(
        name(&mol("O=C(O)C(CC)C(C)C")).unwrap(),
        "2-ethyl-3-methylbutanoic acid"
    );
    assert_eq!(
        name(&mol("CC(C)C(CC)C(=O)O")).unwrap(),
        "2-ethyl-3-methylbutanoic acid"
    );
    assert_eq!(
        name(&mol("O=C(N)C(CC)C(C)C")).unwrap(),
        "2-ethyl-3-methylbutanamide"
    );
    assert_eq!(
        name(&mol("CC(C)C(CC)C(=O)N")).unwrap(),
        "2-ethyl-3-methylbutanamide"
    );
}

#[test]
fn test_branched_alkane_non_automorphic_arm_tie() {
    // Tertiary carbon with two ethyl arms + one isopropyl arm: all three
    // arms reach BFS-depth 2, but ethyl-vs-ethyl is automorphic (harmless)
    // while ethyl-vs-isopropyl is NOT: the ethyl+ethyl chain has 1
    // substituent (isopropyl) and the ethyl+isopropyl-arm chain has 2
    // (ethyl+methyl) -- real IUPAC rule P-44.3 prefers the chain with MORE
    // substituents when lengths tie, i.e. "3-ethyl-2-methylpentane".
    //
    // History: a since-reverted find_longest_c_chain tie-break "fix"
    // (smallest-AtomIdx among max-BFS-depth nodes) made THIS exact molecule
    // regress to the wrong chain choice ("3-propylpentane", also
    // mislabeling the branched isopropyl substituent as linear "propyl")
    // for one parse order, while agreeing with the correct answer under
    // every permutation tested -- looked like a pure determinism
    // improvement but was a net-negative change, caught only because this
    // case was checked before shipping. Root-caused and properly fixed via
    // find_longest_c_chain_candidates + a substituent-count comparison in
    // name_branched_alkane (see their doc comments) -- this is no longer a
    // coincidental pass, the algorithm now implements the actual IUPAC rule
    // that decides this case.
    assert_eq!(
        name(&mol("CCC(CC)C(C)C")).unwrap(),
        "3-ethyl-2-methylpentane"
    );
    // Same molecule, respelled starting from the isopropyl arm instead of an
    // ethyl arm -- the winning chain (2 substituents: ethyl + methyl, routing
    // through one isopropyl-derived methyl as chain extension) must still beat
    // the ethyl+ethyl chain (only 1 substituent: the whole isopropyl group),
    // regardless of which arm the SMILES happens to list first.
    assert_eq!(
        name(&mol("CC(C)C(CC)CC")).unwrap(),
        "3-ethyl-2-methylpentane"
    );
}

// --- Existing tests (must remain green) ---------------------------------

#[test]
fn test_alkanes() {
    assert_eq!(name(&mol("C")).unwrap(), "methane");
    assert_eq!(name(&mol("CC")).unwrap(), "ethane");
    assert_eq!(name(&mol("CCC")).unwrap(), "propane");
    assert_eq!(name(&mol("CCCC")).unwrap(), "butane");
    assert_eq!(name(&mol("CCCCC")).unwrap(), "pentane");
    assert_eq!(name(&mol("CCCCCC")).unwrap(), "hexane");
}

#[test]
fn test_alkenes_alkynes() {
    assert_eq!(name(&mol("C=C")).unwrap(), "ethene");
    assert_eq!(name(&mol("CC=C")).unwrap(), "propene");
    assert_eq!(name(&mol("C#C")).unwrap(), "ethyne");
    assert_eq!(name(&mol("CC#C")).unwrap(), "propyne");
}

#[test]
fn test_cycloalkanes() {
    assert_eq!(name(&mol("C1CC1")).unwrap(), "cyclopropane");
    assert_eq!(name(&mol("C1CCC1")).unwrap(), "cyclobutane");
    assert_eq!(name(&mol("C1CCCC1")).unwrap(), "cyclopentane");
    assert_eq!(name(&mol("C1CCCCC1")).unwrap(), "cyclohexane");
}

#[test]
fn test_alcohol() {
    assert_eq!(name(&mol("CO")).unwrap(), "methanol");
    assert_eq!(name(&mol("CCO")).unwrap(), "ethanol");
    assert_eq!(name(&mol("CCCO")).unwrap(), "propan-1-ol");
}

#[test]
fn test_amine() {
    assert_eq!(name(&mol("CN")).unwrap(), "methan-1-amine");
    assert_eq!(name(&mol("CCN")).unwrap(), "ethan-1-amine");
}

#[test]
fn test_haloalkane() {
    assert_eq!(name(&mol("CCCl")).unwrap(), "chloroethane");
    assert_eq!(name(&mol("CCBr")).unwrap(), "bromoethane");
    assert_eq!(name(&mol("CF")).unwrap(), "fluoromethane");
    assert_eq!(name(&mol("CI")).unwrap(), "iodomethane");
}

#[test]
fn test_not_supported() {
    assert!(name(&mol("CC.CC")).is_err()); // disconnected
}

#[test]
fn test_empty() {
    use chematic_core::MoleculeBuilder;
    let mol = MoleculeBuilder::new().build();
    assert_eq!(name(&mol), Err(IupacError::Empty));
}

// --- New: benzene & aromatic heterocycles --------------------------------

#[test]
fn test_benzene() {
    assert_eq!(name(&mol("c1ccccc1")).unwrap(), "benzene");
}

#[test]
fn test_aromatic_heterocycles() {
    assert_eq!(name(&mol("c1ccncc1")).unwrap(), "pyridine");
    assert_eq!(name(&mol("c1ccoc1")).unwrap(), "furan");
    assert_eq!(name(&mol("c1ccsc1")).unwrap(), "thiophene");
    assert_eq!(name(&mol("c1cc[nH]c1")).unwrap(), "pyrrole");
    assert_eq!(name(&mol("c1cnc[nH]1")).unwrap(), "imidazole");
}

// --- New: ketones with position locant -----------------------------------

#[test]
fn test_ketones() {
    assert_eq!(name(&mol("CC(=O)C")).unwrap(), "propan-2-one");
    assert_eq!(name(&mol("CC(=O)CC")).unwrap(), "butan-2-one");
    assert_eq!(name(&mol("CCC(=O)CC")).unwrap(), "pentan-3-one");
    assert_eq!(name(&mol("CCCC(=O)C")).unwrap(), "pentan-2-one");
}

// --- New: carboxylic acids -----------------------------------------------

#[test]
fn test_carboxylic_acids() {
    assert_eq!(name(&mol("CC(=O)O")).unwrap(), "acetic acid");
    assert_eq!(name(&mol("CCC(=O)O")).unwrap(), "propanoic acid");
    assert_eq!(name(&mol("C(=O)O")).unwrap(), "formic acid");
}

// --- New: esters ---------------------------------------------------------

#[test]
fn test_esters() {
    assert_eq!(name(&mol("CC(=O)OC")).unwrap(), "methyl acetate");
    assert_eq!(name(&mol("C(=O)OC")).unwrap(), "methyl formate");
    assert_eq!(name(&mol("CC(=O)OCC")).unwrap(), "ethyl acetate");
}

// --- New: amides ---------------------------------------------------------

#[test]
fn test_amides() {
    assert_eq!(name(&mol("CC(=O)N")).unwrap(), "acetamide");
    assert_eq!(name(&mol("C(=O)N")).unwrap(), "formamide");
    assert_eq!(name(&mol("CCC(=O)N")).unwrap(), "propanamide");
}

// ---- New: branched alkanes (v0.1.101) ------------------------------------

#[test]
fn test_branched_alkanes() {
    assert_eq!(name(&mol("CC(C)C")).unwrap(), "2-methylpropane");
    assert_eq!(name(&mol("CC(C)CC")).unwrap(), "2-methylbutane");
    assert_eq!(name(&mol("CC(C)(C)C")).unwrap(), "2,2-dimethylpropane");
    assert_eq!(name(&mol("CCCC(C)CC")).unwrap(), "3-methylhexane");
}

#[test]
fn test_branched_alkane_lowest_locant() {
    // CCC(C)C = 2-methylbutane (not 3-methylbutane — lower locant wins).
    assert_eq!(name(&mol("CCC(C)C")).unwrap(), "2-methylbutane");
}

// ---- New: substituted benzenes (v0.1.101) --------------------------------

#[test]
fn test_substituted_benzenes() {
    assert_eq!(name(&mol("c1ccccc1O")).unwrap(), "phenol");
    assert_eq!(name(&mol("c1ccccc1N")).unwrap(), "aniline");
    assert_eq!(name(&mol("c1ccccc1Cl")).unwrap(), "chlorobenzene");
    assert_eq!(name(&mol("c1ccccc1Br")).unwrap(), "bromobenzene");
}

#[test]
fn test_substituted_benzene_carbonyl() {
    assert_eq!(name(&mol("c1ccccc1C=O")).unwrap(), "benzaldehyde");
    assert_eq!(name(&mol("c1ccccc1C(=O)O")).unwrap(), "benzoic acid");
}

// ---- New: nitriles (v0.1.101) -------------------------------------------

#[test]
fn test_nitriles() {
    assert_eq!(name(&mol("CC#N")).unwrap(), "acetonitrile");
    assert_eq!(name(&mol("CCC#N")).unwrap(), "propanenitrile");
}

// ---- New Round 2 tests (v0.1.102) ---------------------------------------

#[test]
fn test_thiols() {
    assert_eq!(name(&mol("CS")).unwrap(), "methanethiol");
    assert_eq!(name(&mol("CCS")).unwrap(), "ethanethiol");
    assert_eq!(name(&mol("CCCS")).unwrap(), "propane-1-thiol");
}

#[test]
fn test_alcohol_locants() {
    assert_eq!(name(&mol("CCCCO")).unwrap(), "butan-1-ol");
    assert_eq!(name(&mol("CC(O)C")).unwrap(), "propan-2-ol");
    assert_eq!(name(&mol("CCC(O)C")).unwrap(), "butan-2-ol");
}

#[test]
fn test_disubstituted_benzene() {
    // Para-chlorophenol: OH and Cl are 3 bonds apart in the ring (positions 1 and 4).
    assert_eq!(name(&mol("Oc1ccc(Cl)cc1")).unwrap(), "4-chlorophenol");
    // Meta-chlorophenol: OH and Cl are 2 bonds apart (positions 1 and 3).
    assert_eq!(name(&mol("c1ccc(O)cc1Cl")).unwrap(), "3-chlorophenol");
}

#[test]
fn test_disubstituted_benzene_two_principal_groups() {
    // -OH and -NH2 are both principal-eligible (phenol/aniline); IUPAC seniority
    // (alcohol > amine) must pick phenol as the root regardless of which atom the
    // SMILES happens to list first (attach-point scan order used to decide this).
    assert_eq!(name(&mol("Nc1ccc(O)cc1")).unwrap(), "4-aminophenol");
    assert_eq!(name(&mol("Oc1ccc(N)cc1")).unwrap(), "4-aminophenol");
}

#[test]
fn test_methylcycloalkane() {
    assert_eq!(name(&mol("CC1CCCCC1")).unwrap(), "methylcyclohexane");
    assert_eq!(name(&mol("CC1CCCC1")).unwrap(), "methylcyclopentane");
    assert_eq!(name(&mol("CC1CCC1")).unwrap(), "methylcyclobutane");
}

// ---- New Round 3 tests (v0.1.103) ----------------------------------------

#[test]
fn test_ethers() {
    assert_eq!(name(&mol("COC")).unwrap(), "methoxymethane");
    assert_eq!(name(&mol("COCC")).unwrap(), "methoxyethane");
    assert_eq!(name(&mol("CCOCC")).unwrap(), "ethoxyethane");
    assert_eq!(name(&mol("COCCC")).unwrap(), "1-methoxypropane");
}

#[test]
fn test_trimethylbenzene() {
    assert_eq!(
        name(&mol("Cc1cccc(C)c1C")).unwrap(),
        "1,2,3-trimethylbenzene"
    );
    assert_eq!(
        name(&mol("Cc1ccc(C)cc1C")).unwrap(),
        "1,2,4-trimethylbenzene"
    );
    assert_eq!(
        name(&mol("Cc1cc(C)cc(C)c1")).unwrap(),
        "1,3,5-trimethylbenzene"
    );
}

#[test]
fn test_secondary_amine() {
    assert_eq!(name(&mol("CCNCC")).unwrap(), "N-ethylethanamine");
    assert_eq!(name(&mol("CNCC")).unwrap(), "N-methylethanamine");
    assert_eq!(name(&mol("CN(C)C")).unwrap(), "N,N-dimethylmethanamine");
}

// ---- New Round 9 tests (v0.1.109) ----------------------------------------

#[test]
fn test_branched_aldehyde() {
    assert_eq!(name(&mol("CC(C)C=O")).unwrap(), "2-methylpropanal");
    assert_eq!(name(&mol("CCC(C)C=O")).unwrap(), "2-methylbutanal");
}

#[test]
fn test_branched_amide() {
    assert_eq!(name(&mol("CC(C)C(=O)N")).unwrap(), "2-methylpropanamide");
    assert_eq!(name(&mol("CCC(C)C(=O)N")).unwrap(), "2-methylbutanamide");
}

// ---- New Round 8 tests (v0.1.108) ----------------------------------------

#[test]
fn test_branched_ester() {
    assert_eq!(
        name(&mol("CC(C)C(=O)OC")).unwrap(),
        "methyl 2-methylpropanoate"
    );
    assert_eq!(
        name(&mol("CC(C)C(=O)OCC")).unwrap(),
        "ethyl 2-methylpropanoate"
    );
}

#[test]
fn test_branched_ketone() {
    assert_eq!(name(&mol("CC(=O)C(C)C")).unwrap(), "3-methylbutan-2-one");
    assert_eq!(
        name(&mol("CC(=O)C(C)(C)C")).unwrap(),
        "3,3-dimethylbutan-2-one"
    );
}

// ---- New Round 7 tests (v0.1.107) ----------------------------------------

#[test]
fn test_secondary_thiol() {
    assert_eq!(name(&mol("CCC(S)C")).unwrap(), "butane-2-thiol");
    assert_eq!(name(&mol("CCCC(S)C")).unwrap(), "pentane-2-thiol");
}

#[test]
fn test_branched_carboxylic_acid() {
    assert_eq!(name(&mol("CC(C)C(=O)O")).unwrap(), "2-methylpropanoic acid");
    assert_eq!(name(&mol("CCC(C)C(=O)O")).unwrap(), "2-methylbutanoic acid");
    assert_eq!(
        name(&mol("CC(C)(C)C(=O)O")).unwrap(),
        "2,2-dimethylpropanoic acid"
    );
}

// ---- New Round 6 tests (v0.1.106) ----------------------------------------

#[test]
fn test_alkene_locants() {
    assert_eq!(name(&mol("CC=CC")).unwrap(), "but-2-ene");
    assert_eq!(name(&mol("C=CCC")).unwrap(), "but-1-ene");
    assert_eq!(name(&mol("CC=CCC")).unwrap(), "pent-2-ene");
    assert_eq!(name(&mol("C=CCCC")).unwrap(), "pent-1-ene");
}

#[test]
fn test_alkyne_locants() {
    assert_eq!(name(&mol("CC#CC")).unwrap(), "but-2-yne");
    assert_eq!(name(&mol("C#CCC")).unwrap(), "but-1-yne");
}

#[test]
fn test_amine_locants() {
    assert_eq!(name(&mol("CCCN")).unwrap(), "propan-1-amine");
    assert_eq!(name(&mol("CCC(N)C")).unwrap(), "butan-2-amine");
    assert_eq!(name(&mol("CC(N)CCC")).unwrap(), "pentan-2-amine");
}

// ---- New Round 5 tests (v0.1.105) ----------------------------------------

#[test]
fn test_haloalkane_locants() {
    // n=3: terminal → "1-chloropropane"
    assert_eq!(name(&mol("CCCCl")).unwrap(), "1-chloropropane");
    // n=4: terminal → "1-chlorobutane"
    assert_eq!(name(&mol("CCCCCl")).unwrap(), "1-chlorobutane");
    // n=4: internal → "2-chlorobutane"
    assert_eq!(name(&mol("CCC(Cl)C")).unwrap(), "2-chlorobutane");
    // n=5: internal → "2-chloropentane"
    assert_eq!(name(&mol("CCCC(Cl)C")).unwrap(), "2-chloropentane");
    // di-halo: ClCCCl = 2C → "1,2-dichloroethane"; ClCCCCl = 3C → "1,3-dichloropropane"
    assert_eq!(name(&mol("ClCCCl")).unwrap(), "1,2-dichloroethane");
    assert_eq!(name(&mol("ClCCCCl")).unwrap(), "1,3-dichloropropane");
}

#[test]
fn test_halomethane_has_no_locants() {
    // Every position of methane is C1, so no locants are written.
    assert_eq!(name(&mol("CCl")).unwrap(), "chloromethane");
    assert_eq!(name(&mol("ClCCl")).unwrap(), "dichloromethane");
    assert_eq!(name(&mol("ClC(Cl)Cl")).unwrap(), "trichloromethane");
    assert_eq!(name(&mol("BrCBr")).unwrap(), "dibromomethane");
    // Ethane keeps locants once there is more than one halogen.
    assert_eq!(name(&mol("CC(Cl)Cl")).unwrap(), "1,1-dichloroethane");
}

#[test]
fn test_cycloalkanol() {
    assert_eq!(name(&mol("OC1CCC1")).unwrap(), "cyclobutanol");
    assert_eq!(name(&mol("OC1CCCC1")).unwrap(), "cyclopentanol");
    assert_eq!(name(&mol("OC1CCCCC1")).unwrap(), "cyclohexanol");
}

// ---- New Round 4 tests (v0.1.104) ----------------------------------------

#[test]
fn test_disubstituted_benzene_non_principal() {
    // Two halogens (para)
    assert_eq!(
        name(&mol("Clc1ccc(Br)cc1")).unwrap(),
        "1-bromo-4-chlorobenzene"
    );
    assert_eq!(
        name(&mol("Clc1ccc(F)cc1")).unwrap(),
        "1-chloro-4-fluorobenzene"
    );
    // Two methyls: ortho (Cc1ccccc1C) and para (Cc1ccc(C)cc1)
    assert_eq!(name(&mol("Cc1ccccc1C")).unwrap(), "1,2-dimethylbenzene");
    assert_eq!(name(&mol("Cc1ccc(C)cc1")).unwrap(), "1,4-dimethylbenzene");
    // Methyl + halogen (para)
    assert_eq!(
        name(&mol("Cc1ccc(Cl)cc1")).unwrap(),
        "1-chloro-4-methylbenzene"
    );
}

#[test]
fn test_propyl_substituent() {
    // 11C: longest chain = octane (8C), propyl substituent at C4
    assert_eq!(name(&mol("CCCC(CCC)CCCC")).unwrap(), "4-propyloctane");
}

#[test]
fn test_dimethylcycloalkane() {
    assert_eq!(
        name(&mol("CC1CCC(C)CC1")).unwrap(),
        "1,4-dimethylcyclohexane"
    );
    assert_eq!(name(&mol("CC1CCCC1C")).unwrap(), "1,2-dimethylcyclopentane");
    assert_eq!(
        name(&mol("CC1CCC(C)C1")).unwrap(),
        "1,3-dimethylcyclopentane"
    );
}

// ---- Sprint 4 tests: N-heterocycles, sulfides, naphthalene ------------------

#[test]
fn test_saturated_n_rings() {
    assert_eq!(name(&mol("C1CCNCC1")).unwrap(), "piperidine");
    assert_eq!(name(&mol("C1CCNC1")).unwrap(), "pyrrolidine");
    assert_eq!(name(&mol("C1CCN1")).unwrap(), "azetidine");
}

#[test]
fn test_morpholine() {
    // Morpholine: 6-membered ring with O and N
    assert_eq!(name(&mol("C1COCCN1")).unwrap(), "morpholine");
    assert_eq!(name(&mol("C1CNCCO1")).unwrap(), "morpholine");
}

#[test]
fn test_piperazine() {
    // Piperazine: 4C + 2N in 6-membered ring
    assert_eq!(name(&mol("C1CNCCN1")).unwrap(), "piperazine");
}

#[test]
fn test_naphthalene() {
    assert_eq!(name(&mol("c1ccc2ccccc2c1")).unwrap(), "naphthalene");
}

#[test]
fn test_sulfide_naming() {
    assert_eq!(name(&mol("CSC")).unwrap(), "dimethyl sulfide");
    assert_eq!(name(&mol("CSCC")).unwrap(), "ethyl methyl sulfide");
    assert_eq!(name(&mol("CCSCC")).unwrap(), "diethyl sulfide");
}

// ---- C2: spiro / bicyclo naming (v0.4.x) --------------------------------

#[test]
fn test_spiro_naming() {
    // spiro[4.4]nonane — two cyclopentane rings sharing one atom (9 C total)
    // SMILES: C1CCC2(C1)CCCC2 = 9 atoms
    let m = mol("C1CCC2(C1)CCCC2");
    assert_eq!(name(&m).unwrap(), "spiro[4.4]nonane");
    // spiro[4.5]decane — cyclopentane + cyclohexane (10 C total)
    let m3 = mol("C1CCC2(C1)CCCCC2");
    assert_eq!(name(&m3).unwrap(), "spiro[4.5]decane");
    // spiro[2.3]hexane — cyclopropane + cyclobutane (6 C total)
    // Ring1 = 4-membered (bridge=3) via C1..C1, Ring2 = 3-membered (bridge=2) via C2..C2
    let m4 = mol("C1CC2(C1)CC2");
    assert_eq!(name(&m4).unwrap(), "spiro[2.3]hexane");
}

#[test]
fn test_bicyclo_naming() {
    // bicyclo[2.2.2]octane (8 C: 2 bridgeheads + bridges 2,2,2)
    // SMILES: C1CC2CCC1CC2 = 8 atoms, bridges 2,2,2
    let m = mol("C1CC2CCC1CC2");
    assert_eq!(name(&m).unwrap(), "bicyclo[2.2.2]octane");
    // bicyclo[2.2.1]heptane = norbornane (7 C: bridges 2,2,1)
    // SMILES: C1CC2CCC1C2 = 7 atoms
    let m2 = mol("C1CC2CCC1C2");
    assert_eq!(name(&m2).unwrap(), "bicyclo[2.2.1]heptane");
}

// ---- Issue #92: benzene substituent classifiers must not misread a
// multi-atom substituent as a single-atom one (aspirin as "2-methylphenol",
// etc.) -- classify_sub/classify_benzene_sub_simple used to look only at the
// first atom bonded to the ring, ignoring whatever hung off it. -------------

#[test]
fn test_issue92_extended_substituents_rejected_not_misnamed() {
    // 4-methylanisole: an ETHER (-O-CH3), not an alcohol -- the cleanest
    // single-mechanism repro (before the fix: Ok("4-methylphenol"), wrongly
    // identical to the name for true p-cresol below).
    // The general namer (#1907) now spells the whole substituent.
    assert_eq!(
        name(&mol("COc1ccc(C)cc1")).unwrap(),
        "1-methoxy-4-methylbenzene"
    );
    // aspirin: ester O and carboxyl C were each misread as a single atom.
    // (before the fix: Ok("2-methylphenol"))
    assert_eq!(
        name(&mol("CC(=O)Oc1ccccc1C(=O)O")).unwrap(),
        "2-(acetyloxy)benzoic acid"
    );
    // ibuprofen: isobutyl and 1-carboxyethyl arms were each misread as -CH3.
    // (before the fix: Ok("1,4-dimethylbenzene"))
    assert_eq!(
        name(&mol("CC(C)Cc1ccc(cc1)C(C)C(=O)O")).unwrap(),
        "2-[4-(2-methylpropyl)phenyl]propanoic acid"
    );
    // caffeine must remain a safe failure (regression pin, not a new case).
    assert_eq!(
        name(&mol("Cn1cnc2c1c(=O)n(C)c(=O)n2C")),
        Err(IupacError::NotSupported)
    );
    // True p-cresol (a real -OH, not an ether) must still name correctly --
    // the fix must not reject legitimate hydroxy substituents.
    assert_eq!(name(&mol("Cc1ccc(O)cc1")).unwrap(), "4-methylphenol");
}

#[test]
fn test_issue92_trisubstituted_extended_substituents_rejected() {
    // Same bug shape in the trisubstituted path (classify_benzene_sub_simple
    // shared the same "peek at the first atom only" flaw, minus even the
    // disubstituted path's double-bond check on oxygen).
    assert_eq!(
        name(&mol("Cc1cc(C)cc(OC)c1")).unwrap(), // ether O substituent
        "1-methoxy-3,5-dimethylbenzene"
    );
    assert_eq!(
        name(&mol("Cc1cc(C)cc(CC)c1")).unwrap(), // ethyl substituent
        "1-ethyl-3,5-dimethylbenzene"
    );
    // A genuinely all-simple trisubstituted case must still work.
    // It used to name "1-hydroxy-2,4-dimethylbenzene"; the IUPAC name is
    // 2,4-dimethylphenol, which the trisubstituted path does not spell, so it
    // is now refused. An all-non-principal case still names.
    assert_eq!(name(&mol("Cc1cc(C)c(O)cc1")).unwrap(), "2,4-dimethylphenol");
    assert_eq!(
        name(&mol("Cc1cc(C)c(Cl)cc1")).unwrap(),
        "1-chloro-2,4-dimethylbenzene"
    );
}

#[test]
fn test_issue92_local_shape_negative_controls() {
    // Each of these has a "leaf" first atom (nothing chemically obviously
    // wrong at a glance) but fails the strict local-shape check the fix
    // requires -- a bare "is it a leaf" check (without charge/isotope/H-count
    // validation) would wrongly accept several of these.
    // Extended substituents are now spelled in full (#1907).
    assert_eq!(
        name(&mol("CCc1ccc(C)cc1")).unwrap(),
        "1-ethyl-4-methylbenzene"
    );
    assert_eq!(
        name(&mol("COc1ccc(C)cc1")).unwrap(),
        "1-methoxy-4-methylbenzene"
    );
    let rejected = [
        "[O-]c1ccc(C)cc1",    // charged oxygen (not neutral hydroxy)
        "[NH3+]c1ccc(C)cc1",  // charged nitrogen (not neutral amino)
        "O=Cc1ccc(C)cc1",     // double-bonded O substituent (aldehyde, not hydroxy)
        "[13CH3]c1ccc(C)cc1", // explicit isotope (not a plain methyl)
    ];
    for smi in rejected {
        assert_eq!(
            name(&mol(smi)),
            Err(IupacError::NotSupported),
            "smiles: {smi}"
        );
    }
}

#[test]
fn test_simple_disubstituted_benzene_table_driven_regression() {
    // Table-driven regression pin: methyl paired with each of the 7 shapes
    // classify_simple_benzene_substituent accepts, at the para position,
    // must keep producing exactly its pre-fix name.
    let cases: &[(&str, &str)] = &[
        ("Cc1ccc(C)cc1", "1,4-dimethylbenzene"),
        ("Cc1ccc(O)cc1", "4-methylphenol"),
        ("Cc1ccc(N)cc1", "4-methylaniline"),
        ("Cc1ccc(F)cc1", "1-fluoro-4-methylbenzene"),
        ("Cc1ccc(Cl)cc1", "1-chloro-4-methylbenzene"),
        ("Cc1ccc(Br)cc1", "1-bromo-4-methylbenzene"),
        ("Cc1ccc(I)cc1", "1-iodo-4-methylbenzene"),
    ];
    for (smi, expected) in cases {
        assert_eq!(name(&mol(smi)).unwrap(), *expected, "smiles: {smi}");
    }
}

#[test]
fn test_issue92_explicit_h_substituent_matches_implicit_h_name() {
    // The heavy-atom coverage check (rings.rs) originally compared against
    // mol.atom_count(), which counts explicit bracket-[H] atoms as real
    // entries -- a substituent spelled with an explicit H (e.g. "O[H]"
    // instead of "O") has a heavy-atom count identical to its implicit
    // spelling but a DIFFERENT atom_count(), so the coverage check wrongly
    // rejected an otherwise-correctly-classified substituent. Both spellings
    // of the same molecule must produce the identical name.
    assert_eq!(
        name(&mol("Cc1ccc(cc1)O")).unwrap(),
        name(&mol("Cc1ccc(cc1)O[H]")).unwrap()
    );
    assert_eq!(name(&mol("Cc1ccc(cc1)O[H]")).unwrap(), "4-methylphenol");

    assert_eq!(
        name(&mol("Cc1ccc(cc1)N")).unwrap(),
        name(&mol("Cc1ccc(cc1)N([H])[H]")).unwrap()
    );
    assert_eq!(
        name(&mol("Cc1ccc(cc1)N([H])[H]")).unwrap(),
        "4-methylaniline"
    );
}

#[test]
fn disubstituted_benzene_names_cover_halogen_and_principal_group_positions() {
    for (source, expected) in [
        ("Fc1ccccc1F", "1,2-difluorobenzene"),
        ("Fc1cccc(F)c1", "1,3-difluorobenzene"),
        ("Fc1ccc(F)cc1", "1,4-difluorobenzene"),
        ("Clc1ccccc1Cl", "1,2-dichlorobenzene"),
        ("Brc1cccc(Br)c1", "1,3-dibromobenzene"),
        ("Ic1ccc(I)cc1", "1,4-diiodobenzene"),
        ("Fc1ccccc1O", "2-fluorophenol"),
        ("Clc1cccc(O)c1", "3-chlorophenol"),
        ("Brc1ccc(O)cc1", "4-bromophenol"),
        ("Ic1ccc(N)cc1", "4-iodoaniline"),
        ("Nc1ccccc1O", "2-aminophenol"),
        ("Nc1cccc(O)c1", "3-aminophenol"),
        ("Nc1ccc(O)cc1", "4-aminophenol"),
    ] {
        assert_eq!(name(&mol(source)).unwrap(), expected, "{source}");
    }
}

#[test]
fn benzene_substituents_outside_the_local_naming_scope_are_not_partially_named() {
    assert_eq!(
        name(&mol("CCOc1ccccc1F")).unwrap(),
        "1-ethoxy-2-fluorobenzene"
    );
    assert_eq!(
        name(&mol("CC(=O)Oc1ccccc1F")).unwrap(),
        "2-fluorophenyl acetate"
    );
    for source in [
        "[13CH3]c1ccccc1F",
        "[NH3+]c1ccccc1F",
        "C=Cc1ccccc1F",
        "N#Cc1ccccc1F",
        "O=Cc1ccccc1F",
        "SCc1ccccc1F",
        "[O-]c1ccccc1F",
    ] {
        assert_eq!(
            name(&mol(source)),
            Err(IupacError::NotSupported),
            "{source}"
        );
    }
}
#[test]
fn boundary_branched_alcohol_names_keep_the_hydroxyl_locant() {
    for (smiles, expected) in [
        ("CC(C)O", "propan-2-ol"),
        ("CC(C)(C)O", "2-methylpropan-2-ol"),
        ("CCC(C)CO", "2-methylbutan-1-ol"),
    ] {
        let mol = chematic_smiles::parse(smiles).unwrap();
        assert_eq!(crate::name(&mol).unwrap(), expected, "{smiles}");
    }
}

#[test]
fn polycyclic_and_unsaturated_rings_are_not_named_as_monocycles() {
    // Fused, cage and unsaturated rings used to fall through to the
    // monocyclic namer, which dropped the extra ring or the double bond.
    for smi in [
        "C1CCC2CCCCC2C1",  // decalin, was "cyclodecane"
        "OC1CCC2CCCCC2C1", // decalinol, was "cyclodecanol"
        "C12C3C1C23",      // tetrahedrane, was "cyclobutane"
        "C1CCC2(CC1)C=C2", // spiro with C=C, was "cyclooctane"
        "C1CC=CC1",        // cyclopentene, was "cyclopentane"
        "CC1CC=CC1",       // was "methylcyclopentane"
        "C1=CCNC1",        // 3-pyrroline, not pyrrolidine
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
    assert_eq!(name(&mol("C1CCC2(CC1)CC2")).unwrap(), "spiro[2.5]octane");
    assert_eq!(name(&mol("C1CC2CCC1CC2")).unwrap(), "bicyclo[2.2.2]octane");
}

#[test]
fn heteroatom_namers_refuse_unsaturated_carbon_skeletons() {
    // An enol is not ethanol, and an allyl alcohol is not propanol.
    for smi in ["OC=C", "C=CCO", "C=CCN", "C=CCCl"] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn branched_alcohols_number_substituents_from_the_hydroxyl_end() {
    for (smi, expected) in [
        ("CC(C)C(C)O", "3-methylbutan-2-ol"),
        ("CC(C)CC(C)O", "4-methylpentan-2-ol"),
        ("OC(C)CC(C)CC", "4-methylhexan-2-ol"),
        ("CC(C)(C)CC(C)O", "4,4-dimethylpentan-2-ol"),
        ("CC(O)CC(C)C(C)C", "4,5-dimethylhexan-2-ol"),
        ("CCC(C(C)C)C(C)O", "3-ethyl-4-methylpentan-2-ol"),
        ("CCC(O)C(C)CC", "4-methylhexan-3-ol"),
        // OH in the middle: substituent locants decide the direction.
        ("CCC(C)(O)CC", "3-methylpentan-3-ol"),
        ("CCC(O)C(C)C", "2-methylpentan-3-ol"),
        ("CC(C)C(O)CC", "2-methylpentan-3-ol"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
}

#[test]
fn branched_alkyl_groups_on_heteroatoms_are_refused() {
    // The specific namers spell every carbon chain as an unbranched n-alkyl
    // group; the general namer (#1907) names the branched ones it covers.
    for (smi, expected) in [
        ("CC(C)CN", "2-methylpropan-1-amine"),   // was "propan-1-amine"
        ("CC(C)(C)N", "2-methylpropan-2-amine"), // was "propan-2-amine"
        ("CC(C)CCl", "1-chloro-2-methylpropane"), // was "1-chloropropane"
        ("CC(C)(C)Cl", "2-chloro-2-methylpropane"),
        ("CCOC(C)C", "2-ethoxypropane"), // was "1-ethoxypropane"
        ("CC(C)OC(C)C", "2-[(propan-2-yl)oxy]propane"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
    for smi in [
        "CNC(C)C", // was "N-methylpropanamine"
        "CN(C)C(C)C",
        "CC(C)CS",  // was "propanethiol"
        "CCSC(C)C", // was "ethyl propyl sulfide"
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn n_substituted_amides_are_refused() {
    // The N-methyl group used to be dropped: `CC(=O)NC` came out "acetamide".
    // The general namer (#1907) now cites it.
    assert_eq!(name(&mol("CC(=O)NC")).unwrap(), "N-methylacetamide");
    assert_eq!(name(&mol("CNC(C)=O")).unwrap(), "N-methylacetamide");
    assert_eq!(name(&mol("CC(N)=O")).unwrap(), "acetamide");
}

#[test]
fn tertiary_amine_n_substituents_are_alphabetical() {
    assert_eq!(
        name(&mol("CCN(C)CCC")).unwrap(),
        "N-ethyl-N-methylpropan-1-amine"
    );
    assert_eq!(
        name(&mol("CCCN(CC)CCCC")).unwrap(),
        "N-ethyl-N-propylbutan-1-amine"
    );
    assert_eq!(
        name(&mol("CCN(CC)CCC")).unwrap(),
        "N,N-diethylpropan-1-amine"
    );
}

#[test]
fn symmetric_sulfides_use_the_di_prefix() {
    assert_eq!(name(&mol("CSC")).unwrap(), "dimethyl sulfide");
    assert_eq!(name(&mol("CCSCC")).unwrap(), "diethyl sulfide");
    assert_eq!(name(&mol("CSCC")).unwrap(), "ethyl methyl sulfide");
}

#[test]
fn haloalkane_locants_use_the_first_point_of_difference() {
    // {1,4,5} reversed is {1,2,5}: same lowest locant, lower second locant.
    assert_eq!(
        name(&mol("ClCCCC(Cl)CCl")).unwrap(),
        "1,2,5-trichloropentane"
    );
    assert_eq!(name(&mol("ClCCCC(Cl)Cl")).unwrap(), "1,1,4-trichlorobutane");
}

#[test]
fn branched_substituents_are_not_spelled_as_n_alkyl() {
    // An isopropyl or tert-butyl branch used to be named "propyl"/"butyl".
    for (smi, expected) in [
        ("CCCC(C(C)C)CCC", "4-(propan-2-yl)heptane"), // was "4-propylheptane"
        ("CCCCC(C(C)(C)C)CCCC", "5-tert-butylnonane"), // was "5-butylnonane"
        ("CCCC(C(C)C)C(C)O", "3-(propan-2-yl)hexan-2-ol"), // was "3-propylhexan-2-ol"
        ("CCCC(C(C)C)CC(=O)O", "3-(propan-2-yl)hexanoic acid"), // was "3-propylhexanoic acid"
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
    for smi in ["CCCC(C(C)C)CCC=O", "CCCC(C(C)C)CC(C)=O"] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
    assert_eq!(name(&mol("CCCCC(CCCC)CCCC")).unwrap(), "5-butylnonane");
}

#[test]
fn four_or_more_identical_substituents_use_greek_multipliers() {
    // Four methyls used to come out as "2,2,3,3-?methyl...".
    assert_eq!(
        name(&mol("CC(C)(C)C(C)(C)C")).unwrap(),
        "2,2,3,3-tetramethylbutane"
    );
    assert_eq!(
        name(&mol("CC(C)(C)C(C)(C)CO")).unwrap(),
        "2,2,3,3-tetramethylbutan-1-ol"
    );
    assert_eq!(
        name(&mol("CCCC(C)(C)C(C)(C)C(C)C")).unwrap(),
        "2,3,3,4,4-pentamethylheptane"
    );
}

#[test]
fn chains_longer_than_ten_carbons_have_real_stems() {
    // Stems past "dec" used to be the placeholder "long".
    assert_eq!(name(&mol("CCCCCCCCCCC(=O)O")).unwrap(), "undecanoic acid");
    assert_eq!(name(&mol("CCCCCCCCCCC=O")).unwrap(), "undecanal");
    assert_eq!(name(&mol("CCCCCCCCCCCO")).unwrap(), "undecan-1-ol");
    assert_eq!(name(&mol("CCCCCCCCCCCCCCCCCCCC")).unwrap(), "icosane");
    // Past icosane there is no stem table; refuse rather than guess.
    assert_eq!(
        name(&mol("CCCCCCCCCCCCCCCCCCCCC")),
        Err(IupacError::NotSupported)
    );
}

#[test]
fn identical_principal_groups_on_benzene_take_a_multiplied_suffix() {
    for (smi, expected) in [
        ("Oc1ccc(O)cc1", "benzene-1,4-diol"),    // was "4-hydroxyphenol"
        ("Oc1ccccc1O", "benzene-1,2-diol"),      // was "2-hydroxyphenol"
        ("Nc1cccc(N)c1", "benzene-1,3-diamine"), // was "3-aminoaniline"
        ("Oc1cc(O)cc(O)c1", "benzene-1,3,5-triol"),
        ("Nc1cc(N)cc(N)c1", "benzene-1,3,5-triamine"),
        ("Oc1ccccc1N", "2-aminophenol"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
    // A phenol or aniline parent with two other groups needs its own
    // numbering; it used to come out as a "hydroxy...benzene".
    // The general namer (#1907) gives them that numbering.
    assert_eq!(name(&mol("Cc1cc(C)cc(O)c1")).unwrap(), "3,5-dimethylphenol");
    assert_eq!(
        name(&mol("Oc1ccc(N)cc1O")).unwrap(),
        "4-aminobenzene-1,2-diol"
    );
}

#[test]
fn trisubstituted_benzene_locant_ties_follow_alphabetical_order() {
    // 1,3,5 patterns tie on the locant set in every numbering; the tie used
    // to be broken by hash iteration order, so the same molecule could be
    // "5-chloro-1,3-dimethylbenzene" in one process and
    // "1-chloro-3,5-dimethylbenzene" in another. The substituent cited first
    // (alphabetically) now gets locant 1.
    for (smi, expected) in [
        ("Cc1cc(C)cc(Cl)c1", "1-chloro-3,5-dimethylbenzene"),
        ("Cc1cc(Cl)cc(Br)c1", "1-bromo-3-chloro-5-methylbenzene"),
        ("Clc1cc(Cl)cc(Br)c1", "1-bromo-3,5-dichlorobenzene"),
        ("Cc1ccc(Cl)c(Br)c1", "2-bromo-1-chloro-4-methylbenzene"),
    ] {
        for _ in 0..8 {
            assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
        }
    }
}

// ---------------------------------------------------------------------------
// Boundary coverage: each case below exercises one refusal or naming branch
// that no other test reaches. Names are checked against IUPAC 2013 rules.
// ---------------------------------------------------------------------------

#[test]
fn boundary_long_straight_chains_use_the_full_stem_table() {
    for (smi, expected) in [
        ("CCCCCCCCCCCCC", "tridecane"),
        ("CCCCCCCCCCCCCC", "tetradecane"),
        ("CCCCCCCCCCCCCCC", "pentadecane"),
        ("CCCCCCCCCCCCCCCC", "hexadecane"),
        ("CCCCCCCCCCCCCCCCC", "heptadecane"),
        ("CCCCCCCCCCCCCCCCCC", "octadecane"),
        ("CCCCCCCCCCCCCCCCCCC", "nonadecane"),
        ("CCCCCCC#N", "heptanenitrile"),
        ("CCCCCCCC(N)=O", "octanamide"),
        ("CCCCCCCCC=O", "nonanal"),
        ("CCCCCCCCCC(=O)O", "decanoic acid"),
        ("CCCCCCCCCCCC(=O)O", "dodecanoic acid"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
}

#[test]
fn boundary_substituent_multipliers_stop_at_hexa() {
    assert_eq!(
        name(&mol("CC(C)(C)C(C)(C)C(C)(C)C")).unwrap(),
        "2,2,3,3,4,4-hexamethylpentane"
    );
    // Seven identical groups would need "hepta"; refuse instead.
    assert_eq!(
        name(&mol("CC(C)(C)C(C)(C)C(C)(C)C(C)C")),
        Err(IupacError::NotSupported)
    );
}

#[test]
fn boundary_acyclic_refusals() {
    // Named by the general namer (#1907).
    assert_eq!(name(&mol("CC(C)COC")).unwrap(), "1-methoxy-2-methylpropane");
    assert_eq!(name(&mol("CCCC(CO)CCC")).unwrap(), "2-propylpentan-1-ol");
    for smi in [
        "CC(C)C=C",  // branched alkene
        "CC(C)C#C",  // branched alkyne
        "O=CCN",     // aldehyde + amine, carbonyl C not bonded to N
        "CC(C)CC#N", // branched nitrile
        "O=CCO",     // hydroxy aldehyde, not an acid or ester
        "OCC=O",
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn boundary_ether_names_do_not_depend_on_atom_order() {
    assert_eq!(name(&mol("CCCOC")).unwrap(), "1-methoxypropane");
    assert_eq!(name(&mol("COCCC")).unwrap(), "1-methoxypropane");
}

#[test]
fn boundary_ring_refusals_and_names() {
    assert_eq!(name(&mol("C1CCCNCC1")).unwrap(), "azepane");
    for smi in [
        "C1CC1C1CC1",       // two separate ring systems
        "C1CC11CC2(C1)CC2", // dispiro
        "CC1CCC(O)CC1",     // cycloalkanol with a ring substituent
        "C1CONC1",          // N+O ring other than morpholine
        "C1CCOC1N",         // N outside an O ring
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn retained_c1_c2_acid_names() {
    // IUPAC 2013 preferred names (issue #1907).
    assert_eq!(name(&mol("CC(=O)O")).unwrap(), "acetic acid");
    assert_eq!(name(&mol("CC#N")).unwrap(), "acetonitrile");
    assert_eq!(name(&mol("C#N")).unwrap(), "formonitrile");
    assert_eq!(name(&mol("CCOC=O")).unwrap(), "ethyl formate");
    // Longer or substituted chains keep systematic names.
    assert_eq!(name(&mol("CCC(=O)O")).unwrap(), "propanoic acid");
    assert_eq!(name(&mol("CCC#N")).unwrap(), "propanenitrile");
}

// ---- #1907: general namer. Every expected name was parsed back with OPSIN
// 2.8 to the input structure (same standard InChI). --------------------------

#[test]
fn general_namer_principal_groups_and_compound_prefixes() {
    for (smi, expected) in [
        ("NCC(=O)O", "aminoacetic acid"),
        ("CC(N)C(=O)O", "2-aminopropanoic acid"),
        ("OCC(N)C(=O)O", "2-amino-3-hydroxypropanoic acid"),
        ("NCCCCC(N)C(=O)O", "2,6-diaminohexanoic acid"),
        ("OC(=O)CCl", "chloroacetic acid"),
        ("OC(=O)Cc1ccccc1", "phenylacetic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)O", "benzene-1,4-dicarboxylic acid"),
        ("NC(=O)c1ccccc1", "benzamide"),
        ("CN(C)C(C)=O", "N,N-dimethylacetamide"),
        ("CC(=O)Nc1ccc(O)cc1", "N-(4-hydroxyphenyl)acetamide"),
        ("OCCN", "2-aminoethan-1-ol"),
        ("NCCc1ccccc1", "2-phenylethan-1-amine"),
        ("CC(O)c1ccccc1", "1-phenylethan-1-ol"),
        ("OCC(O)CO", "propane-1,2,3-triol"),
        ("OC(O)C(Cl)(Cl)Cl", "2,2,2-trichloroethane-1,1-diol"),
        ("NCCc1ccc(O)c(O)c1", "4-(2-aminoethyl)benzene-1,2-diol"),
        ("CC(C)(C)c1ccc(O)cc1", "4-tert-butylphenol"),
        ("CC(C)(C)c1cccc(C(C)(C)C)c1O", "2,6-di-tert-butylphenol"),
        ("CC(C)c1ccc(C)cc1", "1-methyl-4-(propan-2-yl)benzene"),
        ("CC(=O)Oc1ccccc1C(=O)O", "2-(acetyloxy)benzoic acid"),
        ("NC(N)=O", "urea"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
}

#[test]
fn general_namer_esters_and_salts() {
    for (smi, expected) in [
        ("COC(=O)c1ccccc1", "methyl benzoate"),
        ("CC(=O)Oc1ccccc1", "phenyl acetate"),
        ("CC(C)OC(C)=O", "propan-2-yl acetate"),
        ("CC(C)CCOC(C)=O", "3-methylbutyl acetate"),
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        ("[O-]C(=O)c1ccccc1.[K+]", "potassium benzoate"),
        ("[Na+].[Cl-]", "sodium chloride"),
        ("[NH4+].[Br-]", "ammonium bromide"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
    // Not 1:1, or two organic parts.
    for smi in [
        "[Ca+2].[Cl-].[Cl-]",
        "CC(=O)[O-].C[NH3+]",
        "CC(=O)OCC(=O)OC",
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn isotopes_radicals_dummies_and_charges_are_refused() {
    for smi in [
        "[13CH4]",
        "C[13C](=O)O",
        "[2H]C([2H])([2H])[2H]",
        "[CH3]",
        "CC(C)(C)[O]",
        "[c]1ccccc1",
        "CC[N]C(C)=O",
        "[O-]c1ccccc1",
        "c1cc[nH+]cc1",
        "c1cc(*)ccc1*",
        "CS(C)(C)(C)C",
        "[H][H]",
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn aromatic_parents_are_checked_against_their_ring_shape() {
    assert_eq!(name(&mol("c1cnccn1")).unwrap(), "pyrazine");
    assert_eq!(name(&mol("c1ccnnc1")).unwrap(), "pyridazine");
    assert_eq!(name(&mol("c1cncnc1")).unwrap(), "pyrimidine");
    // A 10-membered ring or a benzene-cyclobutadiene pair is not naphthalene.
    assert_eq!(name(&mol("c1ccccccccc1")), Err(IupacError::NotSupported));
    assert_eq!(name(&mol("c1ccccc1c1ccc1")), Err(IupacError::NotSupported));
}

#[test]
fn general_namer_prefix_kinds_and_parents() {
    for (smi, expected) in [
        ("C(=O)Nc1ccccc1", "N-phenylformamide"),
        ("C(=O)OC", "methyl formate"),
        (
            "CC(C)(C)CC(C)(C)c1ccc(O)cc1",
            "4-(2,4,4-trimethylpentan-2-yl)phenol",
        ),
        ("CC(C)Cc1ccc(CC(C)C)cc1", "1,4-bis(2-methylpropyl)benzene"),
        ("CC(O)CC(C)(C)N", "4-amino-4-methylpentan-2-ol"),
        ("CCC(=O)c1ccc(cc1)C(=O)O", "4-propanoylbenzoic acid"),
        ("CCCC(=O)N", "butanamide"),
        ("ClCC(Cl)(C)CC", "1,2-dichloro-2-methylbutane"),
        ("FC(F)(F)c1ccc(O)cc1", "4-(trifluoromethyl)phenol"),
        ("NC(=O)c1ccc(cc1)C(=O)O", "4-carbamoylbenzoic acid"),
        ("NCC(N)CC(=O)O", "3,4-diaminobutanoic acid"),
        ("NCC(N)CN", "propane-1,2,3-triamine"),
        ("NCCN", "ethane-1,2-diamine"),
        ("NCc1ccccc1", "phenylmethanamine"),
        ("O=Cc1ccc(cc1)C(=O)O", "4-formylbenzoic acid"),
        (
            "OC(=O)C(C)(C)Oc1ccc(Cl)cc1",
            "2-(4-chlorophenoxy)-2-methylpropanoic acid",
        ),
        ("OC(=O)CC(C)(C)C", "3,3-dimethylbutanoic acid"),
        ("OC(=O)CC(C)O", "3-hydroxybutanoic acid"),
        ("OC(=O)CCc1ccc(cc1)C(=O)O", "4-(2-carboxyethyl)benzoic acid"),
        ("OC(=O)c1ccc(Cl)c(Br)c1", "3-bromo-4-chlorobenzoic acid"),
        ("OC(=O)c1ccc(OC(C)C)cc1", "4-[(propan-2-yl)oxy]benzoic acid"),
        ("OC(=O)c1ccc(OCC)cc1", "4-ethoxybenzoic acid"),
        ("OC(=O)c1ccc(cc1)C(N)=O", "4-carbamoylbenzoic acid"),
        ("OCc1ccc(cc1)C(=O)O", "4-(hydroxymethyl)benzoic acid"),
        ("OCc1ccccc1", "phenylmethanol"),
        ("OC(c1ccccc1)C(=O)O", "2-hydroxy-2-phenylacetic acid"),
        ("OC(Cl)(Cl)C(=O)O", "2,2-dichloro-2-hydroxyacetic acid"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), expected, "{smi}");
    }
    // Out of scope: second ring, ketone parent, malonic acid, two chain
    // parents, two kinds of locant-less prefix on one carbon.
    for smi in [
        "OC(=O)c1ccccc1C(=O)c1ccccc1",
        "CC(=O)c1ccccc1",
        "OC(=O)CC(=O)O",
        "NCc1ccc(CN)cc1",
        "ClC(F)O",
        "OC(=O)c1ccc(cc1)C(O)Cl",
    ] {
        assert_eq!(name(&mol(smi)), Err(IupacError::NotSupported), "{smi}");
    }
}

#[test]
fn general_namer_salts_aromatics_and_chains() {
    for (smiles, expected) in [
        ("[Li+].CC(=O)[O-]", "lithium acetate"),
        ("[Rb+].CC(=O)[O-]", "rubidium acetate"),
        ("[Na+].[Cl-]", "sodium chloride"),
        ("[K+].[Br-]", "potassium bromide"),
        ("[Cs+].[F-]", "caesium fluoride"),
        ("CC(=O)[O-].[NH4+]", "ammonium acetate"),
        ("Nc1ccccc1", "aniline"),
        ("CNC", "N-methylmethanamine"),
        ("CN(C)C", "N,N-dimethylmethanamine"),
        ("NCCN", "ethane-1,2-diamine"),
        ("NCC(N)CN", "propane-1,2,3-triamine"),
        ("OC=O", "formic acid"),
        ("[O-]C=O.[Na+]", "sodium formate"),
        ("CC(=O)OC", "methyl acetate"),
        ("CCC(=O)N", "propanamide"),
        ("NC=O", "formamide"),
        ("CCCC(=O)OCC", "ethyl butanoate"),
        ("C(C)(C)(C)C(C)(C)C", "2,2,3,3-tetramethylbutane"),
        ("CC(C)(C)C(C)(C)C(C)(C)C", "2,2,3,3,4,4-hexamethylpentane"),
        ("ClC(Cl)(Cl)C(Cl)(Cl)Cl", "1,1,1,2,2,2-hexachloroethane"),
        ("Cc1ccc(C)cc1", "1,4-dimethylbenzene"),
        ("Oc1ccc(O)cc1", "benzene-1,4-diol"),
        ("c1ccc2ccccc2c1", "naphthalene"),
        ("CC(O)C(O)C(O)C", "pentane-2,3,4-triol"),
        ("CC#N", "acetonitrile"),
        ("CCOCC", "ethoxyethane"),
        ("CSC", "dimethyl sulfide"),
        ("CNC(=O)C", "N-methylacetamide"),
        ("CN(C)C=O", "N,N-dimethylformamide"),
        ("c1ccncc1", "pyridine"),
        ("c1ccoc1", "furan"),
        ("C1CCNCC1", "piperidine"),
        ("OC(=O)c1ccccc1", "benzoic acid"),
        ("CC(C)CC(C)(C)C", "2,2,4-trimethylpentane"),
        ("CCC(CC)(CC)CC", "3,3-diethylpentane"),
        ("OCCN", "2-aminoethan-1-ol"),
        ("NCCO", "2-aminoethan-1-ol"),
        ("OC(=O)CN", "aminoacetic acid"),
        ("CC(N)C(=O)O", "2-aminopropanoic acid"),
        ("SCC", "ethanethiol"),
        ("CCS", "ethanethiol"),
        ("C=O", "methanal"),
        ("CC=O", "ethanal"),
        ("FC(F)(F)c1ccccc1", "(trifluoromethyl)benzene"),
        ("IC", "iodomethane"),
        ("BrCCBr", "1,2-dibromoethane"),
        ("OC1CCCCC1", "cyclohexanol"),
        ("CC(C)c1ccccc1", "(propan-2-yl)benzene"),
        ("CCc1ccccc1CC", "1,2-diethylbenzene"),
        ("Nc1ccc(N)cc1", "benzene-1,4-diamine"),
        ("OC(=O)c1ccc(C(=O)O)cc1", "benzene-1,4-dicarboxylic acid"),
        ("CCCC(=O)[O-].[Na+]", "sodium butanoate"),
        ("CCCC(N)=O", "butanamide"),
        (
            "OCCC(C(C)C)(C(C)C)C(C)C",
            "4-methyl-3,3-bis(propan-2-yl)pentan-1-ol",
        ),
        (
            "CCCCC(C(C)(C)C)(C(C)(C)C)C(C)(C)C",
            "3,3-di-tert-butyl-2,2-dimethylheptane",
        ),
        (
            "CCCCCC(CC(C)C)(CC(C)C)CC(C)C",
            "2-methyl-4,4-bis(2-methylpropyl)nonane",
        ),
        ("NCc1ccccc1", "phenylmethanamine"),
        ("OCc1ccccc1", "phenylmethanol"),
        ("Nc1cc(N)cc(N)c1", "benzene-1,3,5-triamine"),
        ("Oc1cc(O)cc(O)c1", "benzene-1,3,5-triol"),
        ("CC(C)(C)c1ccccc1", "tert-butylbenzene"),
        ("OC(=O)Cc1ccccc1", "phenylacetic acid"),
        ("[O-]C(=O)c1ccccc1.[K+]", "potassium benzoate"),
        ("[O-]C(=O)C.[Li+]", "lithium acetate"),
        ("CC(C)C(=O)O", "2-methylpropanoic acid"),
        ("CC(C)(C)C(=O)N", "2,2-dimethylpropanamide"),
        ("CCOC(=O)c1ccccc1", "ethyl benzoate"),
        ("[Na+].[I-]", "sodium iodide"),
        ("[K+].[I-]", "potassium iodide"),
        ("[Li+].[Cl-]", "lithium chloride"),
        ("[Rb+].[Cl-]", "rubidium chloride"),
        ("OCCCCO", "butane-1,4-diol"),
        (
            "ClCC(Cl)(CCl)CCl",
            "1,2,3-trichloro-2-(chloromethyl)propane",
        ),
    ] {
        assert_eq!(name(&mol(smiles)).unwrap(), expected, "{smiles}");
    }
    // Structures outside the namer's scope (or whose name is not checked
    // here) must be named or refused without panicking.
    for smiles in [
        "C[N+](C)(C)C.[I-]",
        "[Mg+2].[Cl-].[Cl-]",
        "[Na+].[Na+].[O-]C(=O)C(=O)[O-]",
        "c1ccccc1C(c1ccccc1)c1ccccc1",
        "C(c1ccccc1)(c1ccccc1)(c1ccccc1)O",
        "OCC(O)CO",
        "C1CCC(CC1)C1CCCCC1",
        "N#CCC#N",
        "CC(=O)C(C)=O",
        "O=C1CCCC1",
        "CC=CC=CC",
        "C=CC#C",
        "CS(=O)C",
        "CS(=O)(=O)C",
        "CC(=O)Cl",
        "CC(=O)Br",
        "CC(=O)OC(=O)C",
        "OC(=O)CC(=O)O",
        "OC(=O)C=CC(=O)O",
        "[O-][N+](=O)c1ccccc1",
        "C1CC1C1CC1",
        "c1ccc(cc1)-c1ccccc1",
        "CC(C)(O)C#C",
        "O=CC=O",
        "CC(=O)CC(=O)C",
        "[2H]C",
        "C[Si](C)(C)C",
        "CP(C)C",
        "B(O)(O)c1ccccc1",
        "C1=CCCCC1",
        "C1=CC=CCC1",
        "CC1=CCCCC1",
        "NC1CCCCC1",
        "OC(=O)CCC(=O)c1ccccc1",
        "OC(=O)CC(=O)c1ccc(C)cc1",
        "OC(=O)C(C=O)C",
        "OCC(C=O)C",
        "O=CCCC(=O)O",
        "[NH3+]C.[Cl-]",
        "C[NH3+].[Br-]",
        "OC(CO)(CO)CO",
        "NC(CN)(CN)CN",
        "CCCCCCC(C(C)CC)(C(C)CC)C(C)CC",
        "[Na+].[37Cl-]",
        "[Na+].[At-]",
        "[Na+].[O-]C",
        "[Na+].[O-]c1ccccc1",
        "[Na+].[O-]CC",
        "[Na+].[NH3+]CC(=O)[O-]",
        "[Na+].[O-]C(=O)c1ccncc1",
        "CC(=O)[NH2+]C",
        "CC(=O)NC(C)=O",
        "CC(=O)NO",
        "NC(=O)C(=O)N",
        "NC(=O)OC",
        "NCCC(=O)OC",
        "CC(=O)CCO",
        "CC(=O)CCN",
        "OCCC=O",
        "NCCC=O",
        "CCC#N",
        "OCCC#N",
        "CC(=O)NC=C",
        "CC(=O)N(C)c1ccccc1",
        "CC(=O)Nc1ccccc1",
        "OC(=O)CCOC(C)=O",
        "CCOC(=O)CC(=O)OCC",
        "COC(=O)c1ccccc1C(=O)O",
        "CC(O)=O.CC",
        "CC(=O)OC1CCCCC1",
        "CC(=O)Oc1ccccc1",
        "C=CC(=O)O",
        "C#CC(=O)O",
        "OC(=O)C(=O)O",
        "NC(N)=O",
        "CC(=O)NN",
        "NCC(=O)N(C)C",
        "OC(=O)C[N+](C)(C)C",
        "CC(C)(C)OC(=O)N",
        "Oc1ccccc1O.O",
        "[Na+].[O-]C(=O)C.C",
        "[Na+].[O-]C(=O)C[O-]",
        "[NH4+].[Cl-]",
        "[Na+].[Na+]",
        "[Cl-].[Cl-]",
        "[K+].[O-]C(=O)c1ccccc1O",
        "NC(=O)NC",
        "NC(N)=O.C",
        "CC(=C)CCO",
        "C=C(C)CCO",
        "OCC[N+](C)(C)C",
        "OC(=O)CCC(=O)C(C)C",
        "OC(=O)CC(=O)CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
        "OCCc1ccc(C=C)cc1",
        "OCCc1ccc(C(C)=O)cc1",
        "OCCC(C)C=C",
        "OCCC(C)(C)C#C",
        "OCC(=O)O",
        "OC(=O)CCc1ccc(O)cc1",
        "NCCc1ccccc1",
        "OC(=O)CC(C(=O)O)C(=O)O",
        "OC(=O)CCC(=O)N",
        "OCC(N)C(=O)O",
        "NC(=O)CCC(=O)O",
        "CC(C)(C)CC(O)CC(C)(C)C",
        "OC(C)(C)C",
        "OC(=O)C(O)(O)C",
    ] {
        let _ = name(&mol(smiles));
    }
}

#[test]
fn ring_parents_and_out_of_scope_rings() {
    for (smiles, expected) in [
        ("N#Cc1ccccc1", "benzonitrile"),
        ("Clc1ccccc1", "chlorobenzene"),
        ("Brc1ccc(Br)cc1", "1,4-dibromobenzene"),
        ("O=Cc1ccccc1", "benzaldehyde"),
        ("Oc1ccccc1C(=O)O", "2-hydroxybenzoic acid"),
        ("Nc1ccccc1C(=O)O", "2-aminobenzoic acid"),
        ("OC(=O)c1cccc(N)c1", "3-aminobenzoic acid"),
        ("Cc1ccccc1O", "2-methylphenol"),
        ("Cc1cccc(C)c1O", "2,6-dimethylphenol"),
        ("CCc1ccc(O)cc1", "4-ethylphenol"),
        ("CC1CCCCC1C", "1,2-dimethylcyclohexane"),
        ("c1cc[nH]c1", "pyrrole"),
        ("c1ccsc1", "thiophene"),
        ("c1cncnc1", "pyrimidine"),
        ("c1cnccn1", "pyrazine"),
        ("Fc1c(F)c(F)c(F)c(F)c1F", "1,2,3,4,5,6-hexafluorobenzene"),
        ("Cc1c(C)c(C)c(C)c(C)c1C", "1,2,3,4,5,6-hexamethylbenzene"),
        ("OC(=O)c1ccccc1C(=O)O", "benzene-1,2-dicarboxylic acid"),
        ("NC(=O)c1ccccc1", "benzamide"),
        ("Oc1ccccc1N", "2-aminophenol"),
        ("COc1ccccc1", "methoxybenzene"),
        ("C1CC1", "cyclopropane"),
        ("C1CCC1", "cyclobutane"),
        ("C1CCCCCCC1", "cyclooctane"),
        ("CC1(C)CCCCC1", "1,1-dimethylcyclohexane"),
    ] {
        assert_eq!(name(&mol(smiles)).unwrap(), expected, "{smiles}");
    }
    for smiles in [
        "N#Cc1ccc(C#N)cc1",
        "Cc1ccccc1C#N",
        "CC(=O)c1ccccc1",
        "C1CCCCC1C(=O)O",
        "OC1CCC(O)CC1",
        "C1CCC2CCCCC2C1",
        "c1ccc2c(c1)ccc1ccccc12",
        "c1ccc2cc3ccccc3cc2c1",
        "c1ccc2[nH]ccc2c1",
        "c1ccc2ncccc2c1",
        "C1CCOC1",
        "C1COCCO1",
        "C1CCSC1",
        "c1ccc(cc1)N(=O)=O",
        "NC(=O)c1ccc(C(N)=O)cc1",
        "CSc1ccccc1",
        "OC1(O)CCCCC1",
        "NC1=CC=CC=C1",
        "C1=CC=C(C=C1)C=O",
    ] {
        let _ = name(&mol(smiles));
    }
}

#[test]
fn multiplied_complex_substituents() {
    for (smiles, expected) in [
        (
            "CC(C)c1cc(C(C)C)cc(C(C)C)c1",
            "1,3,5-tris(propan-2-yl)benzene",
        ),
        (
            "c1cc(C(C)C)c(C(C)C)c(C(C)C)c1",
            "1,2,3-tris(propan-2-yl)benzene",
        ),
        (
            "CC(C)(C)c1cc(C(C)(C)C)cc(C(C)(C)C)c1",
            "1,3,5-tri-tert-butylbenzene",
        ),
        (
            "OC(=O)c1cc(C(C)C)cc(C(C)C)c1",
            "3,5-bis(propan-2-yl)benzoic acid",
        ),
        (
            "OCC(C(C)C)(C(C)C)C(C)C",
            "3-methyl-2,2-bis(propan-2-yl)butan-1-ol",
        ),
        (
            "NC(=O)C(CC(C)C)(CC(C)C)CC(C)C",
            "4-methyl-2,2-bis(2-methylpropyl)pentanamide",
        ),
        (
            "c1ccccc1C(C(C)C)(C(C)C)C(C)C",
            "[2,4-dimethyl-3-(propan-2-yl)pentan-3-yl]benzene",
        ),
    ] {
        assert_eq!(name(&mol(smiles)).unwrap(), expected, "{smiles}");
    }
    for smiles in [
        "CC(C)c1cc(C(C)C)c(C(C)C)cc1C(C)C",
        "CC(C)c1c(C(C)C)c(C(C)C)c(C(C)C)c(C(C)C)c1C(C)C",
        "c1ccccc1C(C(C(C)C)C(C)C)(C(C(C)C)C(C)C)C",
    ] {
        let _ = name(&mol(smiles));
    }
}

#[test]
fn acids_esters_and_aryl_substituents_do_not_panic() {
    for s in [
        "CC(=O)[N-]C",
        "CC(=O)N1CCCC1",
        "OC(=O)CCOC(=O)C",
        "CCOC(=O)CCO",
        "CCOC(=O)CCN",
        "COC(=O)C(C)O",
        "c1ccccc1C(=O)OCCO",
        "OC(=O)c1ccccc1OC(C)=O",
        "OC(=O)CCC(=O)OC",
        "CC(C)(O)C(=O)O",
        "OCC(O)C(=O)O",
        "NCC(O)C(=O)O",
        "OC(=O)C(O)C(O)C(=O)O",
        "OC(=O)CC(O)(CC(=O)O)C(=O)O",
        "C(=O)(O)CCCCC(=O)O",
        "OC(=O)C1=CC=CC=C1",
        "c1ccccc1=O",
        "Cc1ccccc1=C",
        "OCCC(=O)c1ccccc1",
        "CCC(=O)CC",
        "OCC(=O)CO",
        "OC(=O)CC#N",
        "NC(=O)CC#N",
        "OCc1ccccc1CO",
        "OCc1ccc(CO)cc1",
        "NCc1ccc(CN)cc1",
        "OC(=O)Cc1ccc(CC(=O)O)cc1",
        "Oc1ccccc1CC(=O)O",
        "Nc1ccccc1CCO",
        "OC(=O)c1ccccc1N",
        "NC(=O)c1ccccc1O",
        "CC(C)(C)OC(=O)CC",
        "OCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCO",
        "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
        "OC(=O)C(=O)CC",
        "OC(=O)C(F)(F)F",
        "OC(=O)C(Cl)Cl",
        "OCC(F)(F)F",
        "NCC(F)(F)F",
        "FC(F)(F)C(=O)N",
        "CC(I)C(=O)O",
        "BrCC(=O)O",
        "ClC(=O)CC",
        "OCCOCCO",
        "COCCOC",
        "CCOc1ccccc1",
        "OC(=O)c1ccccc1OC",
        "COc1ccc(C(=O)O)cc1OC",
        "CC(C)Oc1ccccc1",
        "OC(C)(C)c1ccccc1",
        "CN(C)c1ccccc1",
        "CNc1ccccc1",
        "CC(=O)Nc1ccccc1",
        "OC(=O)c1ccccc1C",
        "Cc1cc(C)c(C(=O)O)c(C)c1",
    ] {
        let _ = name(&mol(s));
    }
}

#[test]
fn generated_substituted_chains_and_rings_do_not_panic() {
    let subs = [
        "C",
        "CC",
        "C(C)C",
        "C(C)(C)C",
        "O",
        "N",
        "Cl",
        "Br",
        "F",
        "I",
        "C(=O)O",
        "C(N)=O",
        "C#N",
        "C=O",
        "OC",
        "N(C)C",
        "NC",
        "C(=O)OC",
        "C(=O)C",
        "CO",
        "CN",
        "CCl",
        "C(F)(F)F",
        "c1ccccc1",
        "[N+](=O)[O-]",
        "S",
        "C(=O)[O-]",
        "OC(C)=O",
        "NC(C)=O",
        "C=C",
        "C#C",
    ];
    let mut n = 0;
    for a in subs {
        for b in subs {
            for parent in [
                "c1ccc({a})cc1{b}",
                "c1cc({a})ccc1{b}",
                "{a}CCC{b}",
                "{a}CC({b})CC",
                "CC({a})({b})C",
                "{a}C{b}",
                "C1CC({a})CC1{b}",
            ] {
                let s = parent.replace("{a}", a).replace("{b}", b);
                if let Ok(m) = chematic_smiles::parse(&s) {
                    let _ = name(&m);
                    n += 1;
                }
            }
        }
    }
    assert!(n > 6000, "{n}");
}

#[test]
fn ketone_and_aldehyde_carbons_stay_in_the_acid_chain_as_oxo() {
    // The principal chain is the longest one; a ketone/aldehyde carbon on
    // it is cited as `oxo`, not split off as an acyl prefix
    // ("3-benzoylpropanoic acid", "acetylacetic acid").
    for (smi, want) in [
        ("OC(=O)CCC(=O)c1ccccc1", "4-oxo-4-phenylbutanoic acid"),
        ("CC(=O)CC(=O)O", "3-oxobutanoic acid"),
        ("O=CCCC(=O)O", "4-oxobutanoic acid"),
        ("CC(=O)CCC(=O)N", "4-oxopentanamide"),
        ("CC(=O)CC(C)C(=O)O", "2-methyl-4-oxopentanoic acid"),
        ("CCC(=O)C(C)C(=O)O", "2-methyl-3-oxopentanoic acid"),
        ("OC(=O)C(=O)c1ccccc1", "2-oxo-2-phenylacetic acid"),
        ("CCOC(=O)CC(C)=O", "ethyl 3-oxobutanoate"),
        // On a ring parent the carbonyl is still an acyl prefix.
        ("CCC(=O)c1ccc(cc1)C(=O)O", "4-propanoylbenzoic acid"),
    ] {
        assert_eq!(name(&mol(smi)).unwrap(), want, "{smi}");
    }
}

#[test]
fn prefixes_differing_only_in_italics_number_deterministically() {
    // butyl and tert-butyl alphabetize alike; butyl is cited first and
    // takes locant 1 whatever the atom order (P-31.1.4.3.4).
    for smi in [
        "CCCCc1ccc(cc1)C(C)(C)C",
        "CC(C)(C)c1ccc(CCCC)cc1",
        "c1(CCCC)ccc(C(C)(C)C)cc1",
        "C(C)(C)(C)c1ccc(cc1)CCCC",
    ] {
        assert_eq!(
            name(&mol(smi)).unwrap(),
            "1-butyl-4-tert-butylbenzene",
            "{smi}"
        );
    }
}

#[test]
fn symmetric_chain_ties_use_first_cited_prefix() {
    for smi in ["CC(Br)CC(Cl)C", "CC(Cl)CC(Br)C", "ClC(C)CC(C)Br"] {
        assert_eq!(name(&mol(smi)).unwrap(), "2-bromo-4-chloropentane", "{smi}");
    }
}

#[test]
fn symmetric_chain_reports_both_numberings() {
    // Stereodescriptors pick their numbering by the CIP rules, so every
    // numbering that gives the same name must be reported, in both
    // SMILES spellings.
    for smi in ["CC(O)C(C)O", "OC(C)C(O)C"] {
        let n = name_with_numbering(&mol(smi)).unwrap();
        assert_eq!(n.name, "butane-2,3-diol");
        assert_eq!(n.numberings.len(), 2, "{smi}: {:?}", n.numberings);
        let rev: Vec<AtomIdx> = n.numberings[1].iter().rev().copied().collect();
        assert_eq!(n.numberings[0], rev);
    }
}
