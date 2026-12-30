//! RDKit's `fr_*` fragment counts (`FragmentDescriptors.cpp`,
//! RDKit 2026.09.3): unique substructure matches of each pattern.

use std::sync::OnceLock;

use chematic_core::Molecule;
use chematic_smarts::{QueryMolecule, SmartsSet};

/// `(name, SMARTS)` in RDKit's definition order.
pub(super) const FRAGMENTS: [(&str, &str); 85] = [
    ("fr_C_O", r#"[CX3]=[OX1]"#),
    ("fr_C_O_noCOO", r#"[C!$(C-[OH])]=O"#),
    ("fr_Al_OH", r#"[C!$(C=O)]-[OH]"#),
    ("fr_Ar_OH", r#"c[OH1]"#),
    ("fr_methoxy", r#"[OX2](-[#6])-[CH3]"#),
    ("fr_oxime", r#"[CX3]=[NX2]-[OX2]"#),
    ("fr_ester", r#"[#6][CX3](=O)[OX2H0][#6]"#),
    ("fr_Al_COO", r#"C-C(=O)[O;H1,-]"#),
    ("fr_Ar_COO", r#"c-C(=O)[O;H1,-]"#),
    ("fr_COO", r#"[#6]C(=O)[O;H,-1]"#),
    ("fr_COO2", r#"[CX3](=O)[OX1H0-,OX2H1]"#),
    ("fr_ketone", r#"[#6][CX3](=O)[#6]"#),
    ("fr_ether", r#"[OD2]([#6])[#6]"#),
    ("fr_phenol", r#"[OX2H]-c1ccccc1"#),
    ("fr_aldehyde", r#"[CX3H1](=O)[#6]"#),
    ("fr_quatN", r#"[$([NX4+]),$([NX4]=*)]"#),
    ("fr_NH2", r#"[NH2,nH2]"#),
    ("fr_NH1", r#"[NH1,nH1]"#),
    ("fr_NH0", r#"[NH0,nH0]"#),
    ("fr_Ar_N", r#"n"#),
    ("fr_Ar_NH", r#"[nH]"#),
    ("fr_aniline", r#"c-[NX3;!$(N=*)]"#),
    ("fr_Imine", r#"[Nv3](=C)-[#6]"#),
    ("fr_nitrile", r#"[NX1]#[CX2]"#),
    ("fr_hdrzine", r#"[NX3]-[NX3]"#),
    ("fr_hdrzone", r#"C=N-[NX3]"#),
    ("fr_nitroso", r#"[N!$(N-O)]=O"#),
    ("fr_N_O", r#"[N!$(N=O)](-O)-C"#),
    ("fr_nitro", r#"[$([NX3](=O)=O),$([NX3+](=O)[O-])][!#8]"#),
    ("fr_azo", r#"[#6]-N=N-[#6]"#),
    ("fr_diazo", r#"[N+]#N"#),
    (
        "fr_azide",
        r#"[$(*-[NX2-]-[NX2+]#[NX1]),$(*-[NX2]=[NX2+]=[NX1-])]"#,
    ),
    ("fr_amide", r#"C(=O)-N"#),
    ("fr_priamide", r#"C(=O)-[NH2]"#),
    ("fr_amidine", r#"C(=N)(-N)-[!#7]"#),
    ("fr_guanido", r#"C(=N)(N)N"#),
    ("fr_Nhpyrrole", r#"[nH]"#),
    ("fr_imide", r#"N(-C(=O))-C=O"#),
    ("fr_isocyan", r#"N=C=O"#),
    ("fr_isothiocyan", r#"N=C=S"#),
    ("fr_thiocyan", r#"S-C#N"#),
    ("fr_halogen", r#"[#9,#17,#35,#53]"#),
    ("fr_alkyl_halide", r#"[CX4]-[Cl,Br,I,F]"#),
    ("fr_sulfide", r#"[SX2](-[#6])-C"#),
    ("fr_SH", r#"[SH]"#),
    ("fr_C_S", r#"C=[SX1]"#),
    (
        "fr_sulfone",
        r#"S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])(-[#6])-[#6]"#,
    ),
    (
        "fr_sulfonamd",
        r#"N-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]"#,
    ),
    (
        "fr_prisulfonamd",
        r#"[NH2]-S(=,-[OX1;+0,-1])(=,-[OX1;+0,-1])-[#6]"#,
    ),
    ("fr_barbitur", r#"C1C(=O)NC(=O)NC1=O"#),
    ("fr_urea", r#"C(=O)(-N)-N"#),
    ("fr_term_acetylene", r#"C#[CH]"#),
    ("fr_imidazole", r#"n1cncc1"#),
    ("fr_furan", r#"o1cccc1"#),
    ("fr_thiophene", r#"s1cccc1"#),
    ("fr_thiazole", r#"c1scnc1"#),
    ("fr_oxazole", r#"c1ocnc1"#),
    ("fr_pyridine", r#"n1ccccc1"#),
    ("fr_piperdine", r#"N1CCCCC1"#),
    ("fr_piperzine", r#"N1CCNCC1"#),
    ("fr_morpholine", r#"O1CCNCC1"#),
    ("fr_lactam", r#"N1C(=O)CC1"#),
    ("fr_lactone", r#"[C&R1](=O)[O&R1][C&R1]"#),
    ("fr_tetrazole", r#"c1nnnn1"#),
    ("fr_epoxide", r#"O1CC1"#),
    (
        "fr_unbrch_alkane",
        r#"[CR0;D2,D1][CR0;D2][CR0;D2][CR0;D2,D1]"#,
    ),
    ("fr_bicyclic", r#"[R2][R2]"#),
    ("fr_benzene", r#"c1ccccc1"#),
    (
        "fr_phos_acid",
        r#"[$(P(=[OX1])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)]),$([P+]([OX1-])([$([OX2H]),$([OX1-]),$([OX2]P)])([$([OX2H]),$([OX1-]),$([OX2]P)])[$([OX2H]),$([OX1-]),$([OX2]P)])]"#,
    ),
    (
        "fr_phos_ester",
        r#"[$(P(=[OX1])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)]),$([P+]([OX1-])([OX2][#6])([$([OX2H]),$([OX1-]),$([OX2][#6])])[$([OX2H]),$([OX1-]),$([OX2][#6]),$([OX2]P)])]"#,
    ),
    (
        "fr_nitro_arom",
        r#"[$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1)]"#,
    ),
    (
        "fr_nitro_arom_nonortho",
        r#"[$(c1(-[$([NX3](=O)=O),$([NX3+](=O)[O-])])ccccc1);!$(cc-!:*)]"#,
    ),
    (
        "fr_dihydropyridine",
        r#"[$([NX3H1]1-C=C-C-C=C1),$([Nv3]1=C-C-C=C-C1),$([Nv3]1=C-C=C-C-C1),$([NX3H1]1-C-C=C-C=C1)]"#,
    ),
    (
        "fr_phenol_noOrthoHbond",
        r#"[$(c1(-[OX2H])ccccc1);!$(cc-!:[CH2]-[OX2H]);!$(cc-!:C(=O)[O;H1,-]);!$(cc-!:C(=O)-[NH2])]"#,
    ),
    (
        "fr_Al_OH_noTert",
        r#"[$(C-[OX2H]);!$([CX3](-[OX2H])=[OX1]);!$([CD4]-[OX2H])]"#,
    ),
    (
        "fr_benzodiazepine",
        r#"[c&R2]12[c&R1][c&R1][c&R1][c&R1][c&R2]1[N&R1][C&R1][C&R1][N&R1]=[C&R1]2"#,
    ),
    (
        "fr_para_hydroxylation",
        r#"[$([cH]1[cH]cc(c[cH]1)~[$([#8,$([#8]~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)~[$([#7X3,$([#7](~[H,c,C])~[H,c,C])])]),$([cH]1[cH]cc(c[cH]1)-!:[$([NX3H,$(NC(=O)[H,c,C])])])]"#,
    ),
    (
        "fr_allylic_oxid",
        r#"[$(C=C-C);!$(C=C-C-[N,O,S]);!$(C=C-C-C-[N,O]);!$(C12=CC(=O)CCC1C3C(C4C(CCC4)CC3)CC2)]"#,
    ),
    (
        "fr_aryl_methyl",
        r#"[$(a-[CH3]),$(a-[CH2]-[CH3]),$(a-[CH2]-[CH2]~[!N;!O]);!$(a(:a!:*):a!:*)]"#,
    ),
    (
        "fr_Ndealkylation1",
        r#"[$(N(-[CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)]),$(N(-[CH2][CH3])-C-[$(C~O),$(C-a),$(C-N),$(C=C)])]"#,
    ),
    (
        "fr_Ndealkylation2",
        r#"[$([N&R1]1(-C)CCC1),$([N&R1]1(-C)CCCC1),$([N&R1]1(-C)CCCCC1),$([N&R1]1(-C)CCCCCC1),$([N&R1]1(-C)CCCCCCC1)]"#,
    ),
    ("fr_alkyl_carbamate", r#"C[NH1]C(=O)OC"#),
    (
        "fr_ketone_Topliss",
        r#"[$([CX3](=[OX1])(C)([c,C]));!$([CX3](=[OX1])([CH1]=C)[c,C])]"#,
    ),
    (
        "fr_ArN",
        r#"[$(a-[NX3H2]),$(a-[NH1][NH2]),$(a-C(=[OX1])[NH1][NH2]),$(a-C(=[NH])[NH2])]"#,
    ),
    (
        "fr_HOCCN",
        r#"[$([OX2H1][CX4][CX4H2][NX3&R1]),$([OH1][CX4][CX4H2][NX3][CX4](C)(C)C)]"#,
    ),
];

fn queries() -> &'static [QueryMolecule] {
    static QUERIES: OnceLock<Vec<QueryMolecule>> = OnceLock::new();
    QUERIES.get_or_init(|| {
        FRAGMENTS
            .iter()
            .map(|(_, smarts)| {
                chematic_smarts::parse_smarts(smarts).expect("RDKit fragment SMARTS is valid")
            })
            .collect()
    })
}

/// Whether each pattern of [`FRAGMENTS`] can match `mol` at all.
fn screen(mol: &Molecule) -> [bool; FRAGMENTS.len()] {
    static SET: OnceLock<SmartsSet> = OnceLock::new();
    let set = SET.get_or_init(|| {
        // Ring counts depend on the ring model (see `fragment_count`): screen
        // without them. No pattern negates one, so this only loosens it.
        SmartsSet::from_smarts(FRAGMENTS.iter().map(|(_, smarts)| {
            let loose = smarts.replace("&R1", "").replace("&R2", "");
            loose.replace("[R2]", "[R]")
        }))
        .expect("RDKit fragment SMARTS is valid")
    });
    let mut possible = [false; FRAGMENTS.len()];
    chematic_smarts::with_perceived_target(mol, |target| {
        for i in set.candidates(target) {
            possible[i] = true;
        }
    });
    possible
}

/// Unique-match count of every fragment pattern of [`FRAGMENTS`].
pub(super) fn fragment_counts(mol: &Molecule) -> [usize; FRAGMENTS.len()] {
    let possible = screen(mol);
    std::array::from_fn(|i| {
        if possible[i] {
            fragment_count(mol, i)
        } else {
            0
        }
    })
}

/// Unique-match count of fragment pattern `i` of [`FRAGMENTS`]. Patterns
/// with ring-count primitives (`R1`, `R2`) count rings as RDKit 2026.09
/// does, over the relevant cycles.
fn fragment_count(mol: &Molecule, i: usize) -> usize {
    if FRAGMENTS[i].1.contains("R1") || FRAGMENTS[i].1.contains("R2") {
        let config = chematic_smarts::RdkitParityConfig {
            ring_count_model: chematic_smarts::RdkitRingCountModel::RelevantCycles,
            ..Default::default()
        };
        if let Ok((sets, _)) =
            chematic_smarts::find_match_atom_sets_rdkit_parity(&queries()[i], mol, &config)
        {
            return sets.len();
        }
    }
    chematic_smarts::find_match_atom_sets_perceived(
        &queries()[i],
        mol,
        &chematic_smarts::MatchConfig::ignoring_stereo(),
    )
    .len()
}

#[cfg(test)]
mod screen_tests {
    use super::*;

    /// Screening loses no fragment: same counts as searching every pattern.
    #[test]
    fn screened_counts_equal_unscreened_counts() {
        for smiles in [
            "c1ccccc1",
            "O=C1CCCO1",
            "C1CC2CCC1CC2",
            "CN1CCCC1c1cccnc1",
            "NC(=O)c1ccc([N+](=O)[O-])cc1O",
            "CCOP(=O)(O)OCC",
            "O=C1CN=C(c2ccccc2)c2cc(Cl)ccc2N1",
            "OCCN(C)CCS(=O)(=O)N",
            "C1=CC=C(N=[N+]=[N-])C=C1",
            "[2H]C(F)(F)F",
        ] {
            let mol = chematic_smiles::parse(smiles).unwrap();
            let counts = fragment_counts(&mol);
            for (i, &n) in counts.iter().enumerate() {
                assert_eq!(n, fragment_count(&mol, i), "{smiles} {}", FRAGMENTS[i].0);
            }
        }
    }
}
