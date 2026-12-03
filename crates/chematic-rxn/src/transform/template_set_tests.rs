//! `ReactionTemplateSet` against the per-template reference: for every
//! template, variant and molecule, the set's pool answer must equal whether
//! `find_matches` (per variant, the molecule in every slot) accepts a match.
use super::*;

const TEMPLATES: &[&str] = &[
    "[C:1](=[O:2])[OH].[N;H2:3]>>[C:1](=[O:2])[N:3]",
    "[c:1][Br].[c:2]B(O)O>>[c:1][c:2]",
    "[#7:1][#6:2]=[#8:3]>>[#7:1].[#6:2]=[#8:3]",
    "[#6:1][#7;H1:2]>>[#6:1].[#7:2]",
    "[C@H:1]([OH:2])([CH3:3])[CH2:4]>>[C:1]([O:2])([C:3])[C:4]",
    "[C@@H:1]([OH:2])([CH3:3])[CH2:4]>>[C:1]([O:2])([C:3])[C:4]",
    "[C:1]/[C:2]=[C:3]/[C:4]>>[C:1][C:2][C:3][C:4]",
    "[C:1]/[C:2]=[C:3]\\[C:4]>>[C:1][C:2][C:3][C:4]",
    "[C;R2:1]>>[C:1]",
    "[C;r6:1][N:2]>>[C:1].[N:2]",
    "[O:1][c:2].[Cl][C:3]>>[c:2][O:1][C:3]",
    "[N+:1](=[O:2])[O-:3]>>[N:1]",
    "[13C:1]>>[C:1]",
    "[C:1]=[C:2].[C:3]=[C:4][C:5]=[C:6]>>[C:1]1[C:2][C:3][C:4]=[C:5][C:6]1",
];

const MOLECULES: &[&str] = &[
    "CC(=O)O",
    "CCN",
    "CC(=O)NC",
    "Brc1ccccc1",
    "OB(O)c1ccncc1",
    "C[C@H](O)CC",
    "C[C@@H](O)CC",
    "CC(O)CC",
    "C/C=C/C",
    "C/C=C\\C",
    "CC=CC",
    "C1CC2CCC1CC2",
    "C1CN2CCC1CC2",
    "C1C2CC3CC1CC(C2)C3",
    "c1ccc2ccccc2c1",
    "C1CCCCC1N",
    "Oc1ccccc1",
    "ClCC",
    "C[N+](=O)[O-]",
    "[13CH4]",
    "C",
    "C=C",
    "C=CC=C",
    "c1cc[nH]c1",
    "O=C1NCCC1",
];

fn templates() -> Vec<String> {
    let mut out: Vec<String> = TEMPLATES.iter().map(|s| s.to_string()).collect();
    out.extend(
        crate::retro::DEFAULT_TEMPLATES
            .iter()
            .map(|t| t.smirks.to_string()),
    );
    out.extend(
        include_str!("../../fixtures/witness_templates.smirks")
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
            .map(|l| l.split('\t').next().unwrap().to_string()),
    );
    out
}

fn reference_runnable(prepared: &PreparedReaction, mol: &Molecule, profile: Profile) -> bool {
    let limits = ReactionTransformLimits {
        max_matches: usize::MAX,
    };
    variants_of(prepared).into_iter().any(|variant| {
        let n = variant.rxn.reactants.len();
        let reactants = vec![mol; n];
        find_matches_profile(variant, &reactants, &limits, None, profile)
            .map(|(matches, _)| !matches.is_empty())
            .unwrap_or(false)
    })
}

fn check(profile: TemplateProfile) {
    let smirks = templates();
    let set = ReactionTemplateSet::from_smirks(&smirks, profile).expect("templates compile");
    let mut compared = 0;
    let mut runnable = 0;
    for smiles in MOLECULES {
        let mol = chematic_smiles::parse(smiles).unwrap();
        let got: Vec<usize> = set
            .applicable_to_pool(&[&mol])
            .into_iter()
            .map(|a| a.template)
            .collect();
        let want: Vec<usize> = (0..set.len())
            .filter(|&t| reference_runnable(set.template(t).unwrap(), &mol, profile.profile()))
            .collect();
        assert_eq!(got, want, "{smiles} under {profile:?}");
        // A single-slot template is runnable on one molecule exactly when
        // the molecule matches its slot.
        for slot in set.reactant_slots(&mol) {
            if set.reactant_count(slot.template) == Some(1) {
                assert!(want.contains(&slot.template), "{smiles} slot {slot:?}");
            }
        }
        for &t in &want {
            if set.reactant_count(t) == Some(1) {
                assert!(set.reactant_of(&mol).contains(&t), "{smiles} template {t}");
            }
        }
        compared += set.len();
        runnable += want.len();
    }
    assert!(compared > 1000 && runnable > 20, "{compared} {runnable}");
}

#[test]
fn native_profile_matches_find_matches() {
    check(TemplateProfile::Native);
}

#[test]
fn rdkit_profile_matches_find_matches() {
    check(TemplateProfile::Rdkit);
}

#[test]
fn stereo_slots_follow_the_profile() {
    let native =
        ReactionTemplateSet::from_smirks([TEMPLATES[4], TEMPLATES[5]], TemplateProfile::Native)
            .unwrap();
    let rdkit =
        ReactionTemplateSet::from_smirks([TEMPLATES[4], TEMPLATES[5]], TemplateProfile::Rdkit)
            .unwrap();
    let r = chematic_smiles::parse("C[C@H](O)CC").unwrap();
    assert_eq!(native.reactant_of(&r).len(), 1);
    assert_eq!(rdkit.reactant_of(&r), vec![0, 1]);
}

#[test]
fn pool_lists_candidates_per_slot() {
    let set =
        ReactionTemplateSet::from_smirks([TEMPLATES[0], TEMPLATES[1]], TemplateProfile::Native)
            .unwrap();
    let mols: Vec<Molecule> = ["CC(=O)O", "CCN", "Brc1ccccc1", "OC(=O)CCN"]
        .iter()
        .map(|s| chematic_smiles::parse(s).unwrap())
        .collect();
    let refs: Vec<&Molecule> = mols.iter().collect();
    let pool = set.applicable_to_pool(&refs);
    assert_eq!(
        pool,
        vec![TemplateApplicability {
            template: 0,
            candidates: vec![vec![0, 3], vec![1, 3]],
        }]
    );
    // The Suzuki template needs a boronic acid as well.
    assert!(set.applicable_to_pool(&refs[2..3]).is_empty());
    assert_eq!(set.reactant_count(1), Some(2));
    assert!(!set.hits(&mols[2]).is_empty());
}

#[test]
fn compile_error_names_the_template() {
    let err = ReactionTemplateSet::from_smirks(["[C:1]>>[C:1]", "[C:1"], TemplateProfile::Native)
        .unwrap_err();
    assert_eq!(err.index, 1);
}
