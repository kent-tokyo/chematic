//! RDKit's full 2D descriptor list (`Descriptors.CalcMolDescriptors`,
//! `Descriptors._descList`, RDKit 2026.09.3) in one call.
//!
//! [`RDKIT_DESCRIPTOR_NAMES`] lists the 217 names in RDKit's order and
//! [`rdkit_descriptors`] returns one value per name. Each value is computed
//! on RDKit's own model of the molecule (`Chem.MolFromSmiles`: hydrogens
//! suppressed, RDKit aromaticity), with RDKit's definitions. Where RDKit
//! raises for a descriptor, the value is NaN, as `CalcMolDescriptors`
//! reports it. Eigenvalue descriptors (`BCUT2D_*`, `Ipc`, `AvgIpc`) agree to
//! rounding rather than bit for bit, since RDKit uses Eigen's solver.

pub(crate) mod estate;
mod fragments;
pub(crate) mod spectral;
pub(crate) use spectral::ipc_and_avg;

use chematic_core::{AtomIdx, Molecule};
use rustc_hash::FxHashMap;

use estate::{n_outer_elecs, rdkit_atomic_number, total_hs};

/// RDKit 2026.09.3's `Descriptors._descList` names, in order.
pub const RDKIT_DESCRIPTOR_NAMES: [&str; 217] = [
    "MaxAbsEStateIndex",
    "MaxEStateIndex",
    "MinAbsEStateIndex",
    "MinEStateIndex",
    "qed",
    "SPS",
    "MolWt",
    "HeavyAtomMolWt",
    "ExactMolWt",
    "NumValenceElectrons",
    "NumRadicalElectrons",
    "MaxPartialCharge",
    "MinPartialCharge",
    "MaxAbsPartialCharge",
    "MinAbsPartialCharge",
    "FpDensityMorgan1",
    "FpDensityMorgan2",
    "FpDensityMorgan3",
    "BCUT2D_MWHI",
    "BCUT2D_MWLOW",
    "BCUT2D_CHGHI",
    "BCUT2D_CHGLO",
    "BCUT2D_LOGPHI",
    "BCUT2D_LOGPLOW",
    "BCUT2D_MRHI",
    "BCUT2D_MRLOW",
    "AvgIpc",
    "BalabanJ",
    "BertzCT",
    "Chi0",
    "Chi0n",
    "Chi0v",
    "Chi1",
    "Chi1n",
    "Chi1v",
    "Chi2n",
    "Chi2v",
    "Chi3n",
    "Chi3v",
    "Chi4n",
    "Chi4v",
    "HallKierAlpha",
    "Ipc",
    "Kappa1",
    "Kappa2",
    "Kappa3",
    "LabuteASA",
    "PEOE_VSA1",
    "PEOE_VSA10",
    "PEOE_VSA11",
    "PEOE_VSA12",
    "PEOE_VSA13",
    "PEOE_VSA14",
    "PEOE_VSA2",
    "PEOE_VSA3",
    "PEOE_VSA4",
    "PEOE_VSA5",
    "PEOE_VSA6",
    "PEOE_VSA7",
    "PEOE_VSA8",
    "PEOE_VSA9",
    "SMR_VSA1",
    "SMR_VSA10",
    "SMR_VSA2",
    "SMR_VSA3",
    "SMR_VSA4",
    "SMR_VSA5",
    "SMR_VSA6",
    "SMR_VSA7",
    "SMR_VSA8",
    "SMR_VSA9",
    "SlogP_VSA1",
    "SlogP_VSA10",
    "SlogP_VSA11",
    "SlogP_VSA12",
    "SlogP_VSA2",
    "SlogP_VSA3",
    "SlogP_VSA4",
    "SlogP_VSA5",
    "SlogP_VSA6",
    "SlogP_VSA7",
    "SlogP_VSA8",
    "SlogP_VSA9",
    "TPSA",
    "EState_VSA1",
    "EState_VSA10",
    "EState_VSA11",
    "EState_VSA2",
    "EState_VSA3",
    "EState_VSA4",
    "EState_VSA5",
    "EState_VSA6",
    "EState_VSA7",
    "EState_VSA8",
    "EState_VSA9",
    "VSA_EState1",
    "VSA_EState10",
    "VSA_EState2",
    "VSA_EState3",
    "VSA_EState4",
    "VSA_EState5",
    "VSA_EState6",
    "VSA_EState7",
    "VSA_EState8",
    "VSA_EState9",
    "FractionCSP3",
    "HeavyAtomCount",
    "NHOHCount",
    "NOCount",
    "NumAliphaticCarbocycles",
    "NumAliphaticHeterocycles",
    "NumAliphaticRings",
    "NumAmideBonds",
    "NumAromaticCarbocycles",
    "NumAromaticHeterocycles",
    "NumAromaticRings",
    "NumAtomStereoCenters",
    "NumBridgeheadAtoms",
    "NumHAcceptors",
    "NumHDonors",
    "NumHeteroatoms",
    "NumHeterocycles",
    "NumRotatableBonds",
    "NumSaturatedCarbocycles",
    "NumSaturatedHeterocycles",
    "NumSaturatedRings",
    "NumSpiroAtoms",
    "NumUnspecifiedAtomStereoCenters",
    "Phi",
    "RingCount",
    "MolLogP",
    "MolMR",
    "fr_Al_COO",
    "fr_Al_OH",
    "fr_Al_OH_noTert",
    "fr_ArN",
    "fr_Ar_COO",
    "fr_Ar_N",
    "fr_Ar_NH",
    "fr_Ar_OH",
    "fr_COO",
    "fr_COO2",
    "fr_C_O",
    "fr_C_O_noCOO",
    "fr_C_S",
    "fr_HOCCN",
    "fr_Imine",
    "fr_NH0",
    "fr_NH1",
    "fr_NH2",
    "fr_N_O",
    "fr_Ndealkylation1",
    "fr_Ndealkylation2",
    "fr_Nhpyrrole",
    "fr_SH",
    "fr_aldehyde",
    "fr_alkyl_carbamate",
    "fr_alkyl_halide",
    "fr_allylic_oxid",
    "fr_amide",
    "fr_amidine",
    "fr_aniline",
    "fr_aryl_methyl",
    "fr_azide",
    "fr_azo",
    "fr_barbitur",
    "fr_benzene",
    "fr_benzodiazepine",
    "fr_bicyclic",
    "fr_diazo",
    "fr_dihydropyridine",
    "fr_epoxide",
    "fr_ester",
    "fr_ether",
    "fr_furan",
    "fr_guanido",
    "fr_halogen",
    "fr_hdrzine",
    "fr_hdrzone",
    "fr_imidazole",
    "fr_imide",
    "fr_isocyan",
    "fr_isothiocyan",
    "fr_ketone",
    "fr_ketone_Topliss",
    "fr_lactam",
    "fr_lactone",
    "fr_methoxy",
    "fr_morpholine",
    "fr_nitrile",
    "fr_nitro",
    "fr_nitro_arom",
    "fr_nitro_arom_nonortho",
    "fr_nitroso",
    "fr_oxazole",
    "fr_oxime",
    "fr_para_hydroxylation",
    "fr_phenol",
    "fr_phenol_noOrthoHbond",
    "fr_phos_acid",
    "fr_phos_ester",
    "fr_piperdine",
    "fr_piperzine",
    "fr_priamide",
    "fr_prisulfonamd",
    "fr_pyridine",
    "fr_quatN",
    "fr_sulfide",
    "fr_sulfonamd",
    "fr_sulfone",
    "fr_term_acetylene",
    "fr_tetrazole",
    "fr_thiazole",
    "fr_thiocyan",
    "fr_thiophene",
    "fr_unbrch_alkane",
    "fr_urea",
];

/// RDKit's `Descriptors.CalcMolDescriptors(mol)`: one value per name of
/// [`RDKIT_DESCRIPTOR_NAMES`], in the same order.
pub fn rdkit_descriptors(mol: &Molecule) -> Vec<f64> {
    chematic_smiles::with_rdkit_model_molecule(mol, |model| {
        // RDKit's aromaticity, also for a Kekulé input that needs no other
        // rewrite.
        let view = crate::descriptors::descriptor_aromaticity(model);
        let values = compute(mol, model, &view);
        RDKIT_DESCRIPTOR_NAMES
            .iter()
            .map(|name| values.get(name).copied().unwrap_or(f64::NAN))
            .collect()
    })
}

/// [`rdkit_descriptors`] as `(name, value)` pairs.
pub fn rdkit_descriptor_map(mol: &Molecule) -> Vec<(&'static str, f64)> {
    RDKIT_DESCRIPTOR_NAMES
        .iter()
        .copied()
        .zip(rdkit_descriptors(mol))
        .collect()
}

fn atom_mass(mol: &Molecule, idx: AtomIdx) -> f64 {
    use chematic_core::atomic_weight::{rdkit_average_atomic_weight, rdkit_isotope_mass};
    let atom = mol.atom(idx);
    if atom.wildcard {
        return 0.0;
    }
    match atom.isotope {
        None | Some(0) => rdkit_average_atomic_weight(atom.element),
        Some(isotope) => rdkit_isotope_mass(atom.element, isotope),
    }
}

/// `CalcFpDensityMorgan(mol, radius)` for radii 1, 2 and 3: distinct
/// unfolded Morgan identifiers per heavy atom.
fn fp_density_morgan(mol: &Molecule, heavy: usize) -> [f64; 3] {
    let config = chematic_fp::RdkitMorganConfig {
        radius: chematic_fp::RdkitMorganRadius::R3,
        ..Default::default()
    };
    match chematic_fp::rdkit_morgan_fingerprint(mol, &config) {
        Ok(_) if heavy == 0 => [0.0; 3],
        // A run at a smaller radius gives the environments up to it.
        Ok(fp) => [1, 2, 3].map(|radius| {
            let within = |found: &&Vec<(u32, u32)>| found.iter().any(|&(_, r)| r <= radius);
            fp.raw_bit_info.values().filter(within).count() as f64 / heavy as f64
        }),
        Err(_) => [f64::NAN; 3],
    }
}

type Values = FxHashMap<&'static str, f64>;

fn count(n: usize) -> f64 {
    n as f64
}

fn compute(input: &Molecule, model: &Molecule, mol: &Molecule) -> Values {
    let mut v = Values::default();
    // Some descriptor matchers need an aromatic bond, but hybridization
    // needs the triple order that RDKit retains on that same ring bond.
    let aromatic_triples: Vec<_> = model
        .bonds()
        .filter(|(b, bond)| {
            bond.order == chematic_core::BondOrder::Triple
                && mol.bond(*b).order == chematic_core::BondOrder::Aromatic
        })
        .map(|(b, _)| b)
        .collect();
    let hybrid_source = if !aromatic_triples.is_empty() {
        model
    } else {
        mol
    };
    let anum: Vec<u32> = mol
        .atoms()
        .map(|(i, _)| rdkit_atomic_number(mol, i))
        .collect();
    let heavy = anum.iter().filter(|&&z| z > 1).count();
    estate_values(&mut v, mol);
    // QED constructs its own RDKit parity view. Use the preserved bond order
    // only when needed; keep the existing fast path for other molecules.
    v.insert("qed", crate::qed::qed(hybrid_source));
    let (spacial_score, radicals) = chematic_smiles::rdkit::rdkit_spacial_score_and_radicals(input)
        .map_or((f64::NAN, f64::NAN), |(score, r)| (score, f64::from(r)));
    v.insert("SPS", spacial_score);
    v.insert("NumRadicalElectrons", radicals);
    let masses = mass_values(&mut v, mol, &anum);
    charge_values(&mut v, hybrid_source);
    // Morgan prepares its own RDKit view. Starting from the input avoids
    // reapplying the coordination guard to an already-normalized model.
    v.extend(
        ["FpDensityMorgan1", "FpDensityMorgan2", "FpDensityMorgan3"]
            .into_iter()
            .zip(fp_density_morgan(input, heavy)),
    );
    if let Some(bcut) = spectral::bcut2d(mol, hybrid_source, &masses) {
        v.extend(BCUT_NAMES.into_iter().zip(bcut));
    }
    let (ipc, avg_ipc) = spectral::ipc_and_avg(mol);
    v.insert("Ipc", ipc);
    v.insert("AvgIpc", avg_ipc);
    topology_values(&mut v, mol, hybrid_source, heavy);
    surface_values(&mut v, mol, hybrid_source);
    count_values(&mut v, mol, &anum, heavy);
    let fragment_view = (!aromatic_triples.is_empty()).then(|| {
        let mut view = mol.clone();
        for bond in aromatic_triples {
            view.set_bond_order(bond, chematic_core::BondOrder::Triple);
        }
        view
    });
    let fragment_source = fragment_view.as_ref().unwrap_or(mol);
    let counts = fragments::fragment_counts(fragment_source);
    for ((name, _), n) in fragments::FRAGMENTS.iter().zip(counts) {
        v.insert(name, count(n));
    }
    v
}

fn estate_values(v: &mut Values, mol: &Molecule) {
    let estates = estate::estate_indices(mol);
    let [max_abs, max, min_abs, min] = estate::estate_extremes(&estates);
    v.insert("MaxAbsEStateIndex", max_abs);
    v.insert("MaxEStateIndex", max);
    v.insert("MinAbsEStateIndex", min_abs);
    v.insert("MinEStateIndex", min);
    let labute = crate::topo_descriptors::labute_asa_per_atom(mol);
    let (estate_vsa, vsa_estate) = estate::estate_vsa(&estates, &labute);
    v.extend(ESTATE_VSA_NAMES.into_iter().zip(estate_vsa));
    v.extend(VSA_ESTATE_NAMES.into_iter().zip(vsa_estate));
}

/// Mass and electron counts; returns each atom's RDKit mass.
fn mass_values(v: &mut Values, mol: &Molecule, anum: &[u32]) -> Vec<f64> {
    v.insert("MolWt", crate::descriptors::rdkit_molecular_weight(mol));
    let masses: Vec<f64> = mol.atoms().map(|(i, _)| atom_mass(mol, i)).collect();
    let heavy_mass = masses
        .iter()
        .zip(anum)
        .filter(|(_, z)| **z > 1)
        .fold(0.0, |acc, (m, _)| acc + m);
    v.insert("HeavyAtomMolWt", heavy_mass);
    v.insert("ExactMolWt", crate::descriptors::exact_mass(mol));
    // `CalcNumValenceElectrons`: outer-shell electrons plus hydrogens
    // minus formal charge.
    let valence: i64 = mol
        .atoms()
        .map(|(i, a)| {
            i64::from(total_hs(mol, i)) + i64::from(n_outer_elecs(anum[i.0 as usize]))
                - i64::from(a.charge)
        })
        .sum();
    v.insert("NumValenceElectrons", valence as f64);
    masses
}

/// Gasteiger charge extremes (`CalcPartialCharges`).
fn charge_values(v: &mut Values, mol: &Molecule) {
    let charges = crate::gasteiger::gasteiger_charges(mol);
    let Some(&first) = charges.first() else {
        return;
    };
    let (mut lo, mut hi) = (first, first);
    for &q in &charges {
        if q.is_nan() || lo.is_nan() {
            lo = f64::NAN;
            hi = f64::NAN;
            break;
        }
        lo = lo.min(q);
        hi = hi.max(q);
    }
    v.insert("MaxPartialCharge", hi);
    v.insert("MinPartialCharge", lo);
    v.insert("MaxAbsPartialCharge", lo.abs().max(hi.abs()));
    v.insert("MinAbsPartialCharge", lo.abs().min(hi.abs()));
}

fn topology_values(v: &mut Values, mol: &Molecule, hybrid_source: &Molecule, heavy: usize) {
    use crate::topo_descriptors as t;
    v.insert("BalabanJ", crate::descriptors::balaban_j(mol));
    v.insert("BertzCT", t::bertz_ct(mol));
    let chi = t::chi_all(mol);
    v.insert("Chi0", t::chi0(mol));
    v.insert("Chi1", t::chi1(mol));
    v.extend(
        ["Chi0v", "Chi1v", "Chi2v", "Chi3v", "Chi4v"]
            .into_iter()
            .zip([chi.5, chi.6, chi.7, chi.8, chi.9]),
    );
    v.extend(
        ["Chi0n", "Chi1n", "Chi2n", "Chi3n", "Chi4n"]
            .into_iter()
            .zip(estate::chi_n(mol)),
    );
    v.insert(
        "HallKierAlpha",
        crate::descriptors::hall_kier_alpha(hybrid_source),
    );
    let kappa1 = t::kappa1(hybrid_source);
    let kappa2 = t::kappa2(hybrid_source);
    v.insert("Kappa1", kappa1);
    v.insert("Kappa2", kappa2);
    v.insert("Kappa3", t::kappa3(hybrid_source));
    let phi = if heavy == 0 {
        0.0
    } else {
        kappa1 * kappa2 / heavy as f64
    };
    v.insert("Phi", phi);
    v.insert("LabuteASA", t::labute_asa(mol));
}

fn surface_values(v: &mut Values, mol: &Molecule, hybrid_source: &Molecule) {
    for (prefix, values) in [
        ("PEOE_VSA", crate::vsa::peoe_vsa(hybrid_source)),
        ("SMR_VSA", crate::vsa::smr_vsa(mol)),
        ("SlogP_VSA", crate::vsa::slogp_vsa(mol)),
    ] {
        // Bins are numbered from 1.
        for name in RDKIT_DESCRIPTOR_NAMES {
            let bin = name.strip_prefix(prefix).and_then(|n| n.parse().ok());
            if let Some(&x) = bin.and_then(|n: usize| values.get(n - 1)) {
                v.insert(name, x);
            }
        }
    }
    v.insert("TPSA", crate::descriptors::rdkit_tpsa(mol));
}

fn count_values(v: &mut Values, mol: &Molecule, anum: &[u32], heavy: usize) {
    use crate::descriptors as d;
    v.insert("FractionCSP3", d::fsp3(mol));
    v.insert("HeavyAtomCount", count(heavy));
    let (mut nhoh, mut no) = (0i32, 0usize);
    for (i, &z) in anum.iter().enumerate() {
        if z == 7 || z == 8 {
            no += 1;
            let idx = AtomIdx(i as u32);
            // RDKit counts hydrogens kept as atoms (`[H]/N=C`) as well.
            let h_atoms = mol
                .neighbors(idx)
                .filter(|&(nb, _)| mol.atom(nb).element.atomic_number() == 1)
                .count() as i32;
            nhoh += total_hs(mol, idx) + h_atoms;
        }
    }
    v.insert("NHOHCount", f64::from(nhoh));
    v.insert("NOCount", count(no));
    // (all bonds aromatic, all bonds single, has a non-carbon atom)
    let rings = d::rdkit_ring_classes(mol);
    let rings_where =
        |f: &dyn Fn(&(bool, bool, bool)) -> bool| rings.iter().filter(|c| f(c)).count() as f64;
    v.insert("NumAliphaticCarbocycles", rings_where(&|c| !c.0 && !c.2));
    v.insert("NumAliphaticHeterocycles", rings_where(&|c| !c.0 && c.2));
    v.insert("NumAliphaticRings", rings_where(&|c| !c.0));
    v.insert("NumAromaticCarbocycles", rings_where(&|c| c.0 && !c.2));
    v.insert("NumAromaticHeterocycles", rings_where(&|c| c.0 && c.2));
    v.insert("NumSaturatedCarbocycles", rings_where(&|c| c.1 && !c.2));
    v.insert("NumSaturatedHeterocycles", rings_where(&|c| c.1 && c.2));
    v.insert("NumSaturatedRings", rings_where(&|c| c.1));
    v.insert("NumHeterocycles", rings_where(&|c| c.2));
    for (name, n) in [
        ("NumAromaticRings", d::rdkit_aromatic_ring_count(mol)),
        ("RingCount", d::rdkit_num_rings(mol)),
        ("NumAmideBonds", d::num_amide_bonds(mol)),
        ("NumAtomStereoCenters", d::num_stereocenters(mol)),
        (
            "NumUnspecifiedAtomStereoCenters",
            d::num_unspecified_stereocenters(mol),
        ),
        ("NumBridgeheadAtoms", d::num_bridgehead_atoms(mol)),
        ("NumSpiroAtoms", d::num_spiro_atoms(mol)),
        ("NumHAcceptors", d::hba_count(mol)),
        ("NumHDonors", d::hbd_count(mol)),
        ("NumHeteroatoms", d::num_heteroatoms(mol)),
        ("NumRotatableBonds", d::rotatable_bond_count(mol)),
    ] {
        v.insert(name, count(n));
    }
    v.insert("MolLogP", d::logp_crippen(mol));
    v.insert("MolMR", d::molar_refractivity(mol));
}

const ESTATE_VSA_NAMES: [&str; 11] = [
    "EState_VSA1",
    "EState_VSA2",
    "EState_VSA3",
    "EState_VSA4",
    "EState_VSA5",
    "EState_VSA6",
    "EState_VSA7",
    "EState_VSA8",
    "EState_VSA9",
    "EState_VSA10",
    "EState_VSA11",
];

const VSA_ESTATE_NAMES: [&str; 10] = [
    "VSA_EState1",
    "VSA_EState2",
    "VSA_EState3",
    "VSA_EState4",
    "VSA_EState5",
    "VSA_EState6",
    "VSA_EState7",
    "VSA_EState8",
    "VSA_EState9",
    "VSA_EState10",
];

const BCUT_NAMES: [&str; 8] = [
    "BCUT2D_MWHI",
    "BCUT2D_MWLOW",
    "BCUT2D_CHGHI",
    "BCUT2D_CHGLO",
    "BCUT2D_LOGPHI",
    "BCUT2D_LOGPLOW",
    "BCUT2D_MRHI",
    "BCUT2D_MRLOW",
];

#[cfg(test)]
mod tests;
