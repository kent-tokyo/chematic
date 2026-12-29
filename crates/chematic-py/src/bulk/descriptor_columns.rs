//! Column plan and per-molecule descriptor computation for the bulk API.

use super::*;

/// Internal row representation used while computing `bulk.descriptors_array`.
/// Keeping this at module scope lets the expensive row computation and the
/// NumPy materialization live in separate, testable units.
#[derive(Default)]
pub(super) struct DescriptorRow {
    // floats (int fields cast to f64 for uniform storage)
    pub(super) mw: f64,
    pub(super) exact_mass: f64,
    pub(super) tpsa: f64,
    pub(super) logp: f64,
    pub(super) mr: f64,
    pub(super) hbd: f64,
    pub(super) hba: f64,
    pub(super) rb: f64,
    pub(super) hac: f64,
    pub(super) rc: f64,
    pub(super) arc: f64,
    pub(super) nh: f64,
    pub(super) nsc: f64,
    pub(super) nsp: f64,
    pub(super) nbh: f64,
    pub(super) fsp3: f64,
    pub(super) qed: f64,
    pub(super) sa: f64,
    pub(super) fc: f64,
    pub(super) asa: f64,
    pub(super) bertz: f64,
    pub(super) wi: f64,
    pub(super) k1: f64,
    pub(super) k2: f64,
    pub(super) k3: f64,
    pub(super) c0: f64,
    pub(super) c1: f64,
    pub(super) c2: f64,
    pub(super) c3: f64,
    pub(super) c4: f64,
    pub(super) c0v: f64,
    pub(super) c1v: f64,
    pub(super) c2v: f64,
    pub(super) c3v: f64,
    pub(super) c4v: f64,
    pub(super) n_ah: f64,
    pub(super) n_alh: f64,
    pub(super) n_sr: f64,
    pub(super) n_ar: f64,
    pub(super) n_usc: f64,
    pub(super) sum_e: f64,
    pub(super) max_e: f64,
    pub(super) min_e: f64,
    pub(super) bbb: f64,
    pub(super) caco: f64,
    pub(super) herg: f64,
    pub(super) cyp: f64,
    pub(super) schultz: f64,
    pub(super) gutman: f64,
    pub(super) vabc: f64,
    pub(super) grav: f64,
    // booleans
    pub(super) lip: bool,
    pub(super) veb: bool,
    pub(super) egan: bool,
    pub(super) ghose: bool,
    pub(super) reos: bool,
    pub(super) pains: bool,
    pub(super) bbp: bool,
    // optional floats
    pub(super) pka_acid: Option<f64>,
    pub(super) pka_base: Option<f64>,
}

pub(super) const VALID_DESCRIPTOR_COLUMNS: &[&str] = &[
    "mw",
    "exact_mass",
    "tpsa",
    "logp",
    "molar_refractivity",
    "hbd",
    "hba",
    "rotatable_bonds",
    "heavy_atoms",
    "ring_count",
    "aromatic_ring_count",
    "num_heteroatoms",
    "num_stereocenters",
    "num_spiro_atoms",
    "num_bridgehead_atoms",
    "fsp3",
    "qed",
    "sa_score",
    "formal_charge",
    "labute_asa",
    "bertz_ct",
    "wiener_index",
    "kappa1",
    "kappa2",
    "kappa3",
    "chi0",
    "chi1",
    "chi2",
    "chi3",
    "chi4",
    "chi0v",
    "chi1v",
    "chi2v",
    "chi3v",
    "chi4v",
    "num_aromatic_heterocycles",
    "num_aliphatic_heterocycles",
    "num_saturated_rings",
    "num_aliphatic_rings",
    "num_unspecified_stereocenters",
    "sum_estate",
    "max_estate",
    "min_estate",
    "lipinski_passes",
    "veber_passes",
    "egan_passes",
    "ghose_passes",
    "reos_passes",
    "pains_passes",
    "bbb_passes",
    "bbb_score",
    "caco2",
    "herg_risk",
    "cyp3a4_risk",
    "pka_acid",
    "pka_base",
    "schultz_mti",
    "gutman_mti",
    "vabc",
    "gravitational_index",
];

pub(super) struct DescriptorColumnPlan<'a> {
    pub(super) columns: &'a [String],
    pub(super) need_qed: bool,
    pub(super) need_sa: bool,
    pub(super) need_pka: bool,
    pub(super) need_logp: bool,
    pub(super) need_mr: bool,
    pub(super) need_tpsa: bool,
    pub(super) need_hbd: bool,
    pub(super) need_ring_bundle: bool,
    pub(super) need_kappa: bool,
    pub(super) need_chi: bool,
    pub(super) need_estate: bool,
    pub(super) need_mw: bool,
    pub(super) need_hac: bool,
    pub(super) need_fc: bool,
}

impl<'a> DescriptorColumnPlan<'a> {
    pub(super) fn new(columns: &'a [String]) -> PyResult<Self> {
        for column in columns {
            if !VALID_DESCRIPTOR_COLUMNS.contains(&column.as_str()) {
                return Err(pyo3::exceptions::PyValueError::new_err(format!(
                    "unknown column: {column:?}"
                )));
            }
        }
        let wants_any = |names: &[&str]| names.iter().any(|name| wants(columns, name));
        Ok(Self {
            columns,
            need_qed: wants(columns, "qed"),
            need_sa: wants(columns, "sa_score"),
            need_pka: wants_any(&["pka_acid", "pka_base"]),
            need_logp: wants_any(&[
                "logp",
                "molar_refractivity",
                "qed",
                "bbb_score",
                "caco2",
                "herg_risk",
                "cyp3a4_risk",
                "lipinski_passes",
                "egan_passes",
                "ghose_passes",
                "reos_passes",
            ]),
            need_mr: wants_any(&["molar_refractivity", "ghose_passes"]),
            need_tpsa: wants_any(&[
                "tpsa",
                "qed",
                "bbb_score",
                "bbb_passes",
                "caco2",
                "veber_passes",
                "egan_passes",
            ]),
            need_hbd: wants_any(&["hbd", "qed", "bbb_passes", "lipinski_passes", "reos_passes"]),
            need_ring_bundle: wants_any(&[
                "hba",
                "rotatable_bonds",
                "ring_count",
                "aromatic_ring_count",
                "num_spiro_atoms",
                "num_bridgehead_atoms",
                "num_aromatic_heterocycles",
                "num_aliphatic_heterocycles",
                "num_saturated_rings",
                "num_aliphatic_rings",
                "qed",
                "sa_score",
                "cyp3a4_risk",
                "lipinski_passes",
                "reos_passes",
            ]),
            need_kappa: wants_any(&["kappa1", "kappa2", "kappa3"]),
            need_chi: wants_any(&[
                "chi0", "chi1", "chi2", "chi3", "chi4", "chi0v", "chi1v", "chi2v", "chi3v", "chi4v",
            ]),
            need_estate: wants_any(&["sum_estate", "max_estate", "min_estate"]),
            need_mw: wants_any(&[
                "mw",
                "bbb_passes",
                "bbb_score",
                "herg_risk",
                "cyp3a4_risk",
                "lipinski_passes",
                "ghose_passes",
                "reos_passes",
            ]),
            need_hac: wants_any(&["heavy_atoms", "ghose_passes", "reos_passes"]),
            need_fc: wants_any(&["formal_charge", "reos_passes"]),
        })
    }

    pub(super) fn wants(&self, name: &str) -> bool {
        wants(self.columns, name)
    }
}

pub(super) fn wants(columns: &[String], name: &str) -> bool {
    columns.iter().any(|column| column == name)
}

pub(super) struct SelectedDescriptorContext<'a, 'p> {
    pub(super) molecule: &'a chematic_core::Molecule,
    pub(super) plan: &'p DescriptorColumnPlan<'p>,
    pub(super) rings: Option<chematic_chem::RingBundle>,
    pub(super) topology: Option<chematic_chem::TopologyBundle>,
    pub(super) pka: (Option<f64>, Option<f64>),
    pub(super) logp_mr: (f64, f64),
    pub(super) kappa: (f64, f64, f64),
    pub(super) chi: (f64, f64, f64, f64, f64, f64, f64, f64, f64, f64),
    pub(super) estate: (f64, f64, f64),
    pub(super) mw: f64,
    pub(super) tpsa: f64,
    pub(super) hbd: usize,
    pub(super) hba: usize,
    pub(super) rotatable_bonds: usize,
    pub(super) heavy_atoms: usize,
    pub(super) formal_charge: i32,
}

impl<'a, 'p> SelectedDescriptorContext<'a, 'p> {
    pub(super) fn new(
        molecule: &'a chematic_core::Molecule,
        plan: &'p DescriptorColumnPlan<'p>,
    ) -> Self {
        let rings = plan
            .need_ring_bundle
            .then(|| chematic_chem::ring_bundle(molecule));
        let topology_requests = [plan.need_kappa, plan.need_chi, plan.wants("wiener_index")]
            .into_iter()
            .filter(|requested| *requested)
            .count();
        let topology = (topology_requests >= 2).then(|| chematic_chem::topology_bundle(molecule));
        let pka = if plan.need_pka || plan.wants("herg_risk") {
            chematic_chem::pka_both(molecule)
        } else {
            (None, None)
        };
        let logp_mr = if plan.need_logp || plan.need_mr {
            chematic_chem::logp_and_mr(molecule)
        } else {
            (0.0, 0.0)
        };
        let kappa = if plan.need_kappa {
            topology
                .as_ref()
                .map(|value| value.kappa)
                .unwrap_or_else(|| chematic_chem::kappa_all(molecule))
        } else {
            (0.0, 0.0, 0.0)
        };
        let chi = if plan.need_chi {
            topology
                .as_ref()
                .map(|value| value.chi)
                .unwrap_or_else(|| chematic_chem::chi_all(molecule))
        } else {
            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        };
        let estate = if plan.need_estate {
            chematic_chem::estate_all(molecule)
        } else {
            (0.0, 0.0, 0.0)
        };
        let mw = if plan.need_mw {
            chematic_chem::molecular_weight(molecule)
        } else {
            0.0
        };
        let tpsa = if plan.need_tpsa {
            chematic_chem::tpsa(molecule)
        } else {
            0.0
        };
        let hbd = if plan.need_hbd {
            chematic_chem::hbd_count(molecule)
        } else {
            0
        };
        let hba = rings.as_ref().map_or(0, |value| value.hba_count);
        let rotatable_bonds = rings.as_ref().map_or(0, |value| value.rotatable_bond_count);
        let heavy_atoms = if plan.need_hac {
            chematic_chem::heavy_atom_count(molecule)
        } else {
            0
        };
        let formal_charge = if plan.need_fc {
            chematic_chem::formal_charge_sum(molecule)
        } else {
            0
        };
        Self {
            molecule,
            plan,
            rings,
            topology,
            pka,
            logp_mr,
            kappa,
            chi,
            estate,
            mw,
            tpsa,
            hbd,
            hba,
            rotatable_bonds,
            heavy_atoms,
            formal_charge,
        }
    }

    pub(super) fn into_row(self) -> DescriptorRow {
        let mut row = DescriptorRow::default();
        self.fill_basic(&mut row);
        self.fill_topology(&mut row);
        self.fill_admet(&mut row);
        self.fill_filters(&mut row);
        row
    }

    pub(super) fn fill_basic(&self, row: &mut DescriptorRow) {
        row.mw = self.mw;
        row.exact_mass = if self.plan.wants("exact_mass") {
            chematic_chem::exact_mass(self.molecule)
        } else {
            0.0
        };
        row.tpsa = self.tpsa;
        row.logp = self.logp_mr.0;
        row.mr = self.logp_mr.1;
        row.hbd = self.hbd as f64;
        row.hba = self.hba as f64;
        row.rb = self.rotatable_bonds as f64;
        row.hac = self.heavy_atoms as f64;
        row.fsp3 = if self.plan.wants("fsp3") {
            chematic_chem::fsp3(self.molecule)
        } else {
            0.0
        };
        row.qed = if self.plan.need_qed {
            chematic_chem::qed_with_bundle(
                self.molecule,
                self.rings.as_ref().expect("QED requires ring bundle"),
            )
        } else {
            0.0
        };
        row.sa = if self.plan.need_sa {
            chematic_chem::approximate_sa_score_with_bundle(
                self.molecule,
                self.rings.as_ref().expect("SA requires ring bundle"),
            )
        } else {
            0.0
        };
        row.fc = self.formal_charge as f64;
        row.asa = if self.plan.wants("labute_asa") {
            chematic_chem::labute_asa(self.molecule)
        } else {
            0.0
        };
        row.bertz = if self.plan.wants("bertz_ct") {
            chematic_chem::bertz_ct(self.molecule)
        } else {
            0.0
        };
        row.pka_acid = self.pka.0;
        row.pka_base = self.pka.1;
    }

    pub(super) fn fill_topology(&self, row: &mut DescriptorRow) {
        let rings = self.rings.as_ref();
        row.rc = rings.map_or(0, |value| value.ring_count) as f64;
        row.arc = rings.map_or(0, |value| value.aromatic_ring_count) as f64;
        row.nh = if self.plan.wants("num_heteroatoms") {
            chematic_chem::num_heteroatoms(self.molecule)
        } else {
            0
        } as f64;
        row.nsc = if self.plan.wants("num_stereocenters") {
            chematic_chem::num_stereocenters(self.molecule)
        } else {
            0
        } as f64;
        row.nsp = rings.map_or(0, |value| value.num_spiro_atoms) as f64;
        row.nbh = rings.map_or(0, |value| value.num_bridgehead_atoms) as f64;
        (row.k1, row.k2, row.k3) = self.kappa;
        (
            row.c0, row.c1, row.c2, row.c3, row.c4, row.c0v, row.c1v, row.c2v, row.c3v, row.c4v,
        ) = self.chi;
        row.wi = if self.plan.wants("wiener_index") {
            self.topology
                .as_ref()
                .map(|value| value.wiener)
                .unwrap_or_else(|| chematic_chem::wiener_index(self.molecule))
        } else {
            0.0
        };
        row.n_ah = rings.map_or(0, |value| value.num_aromatic_heterocycles) as f64;
        row.n_alh = rings.map_or(0, |value| value.num_aliphatic_heterocycles) as f64;
        row.n_sr = rings.map_or(0, |value| value.num_saturated_rings) as f64;
        row.n_ar = rings.map_or(0, |value| value.num_aliphatic_rings) as f64;
        row.n_usc = if self.plan.wants("num_unspecified_stereocenters") {
            chematic_chem::num_unspecified_stereocenters(self.molecule)
        } else {
            0
        } as f64;
        (row.sum_e, row.max_e, row.min_e) = self.estate;
    }

    pub(super) fn fill_admet(&self, row: &mut DescriptorRow) {
        row.bbb = if self.plan.wants("bbb_score") {
            chematic_chem::bbb_score_from_parts(self.tpsa, self.logp_mr.0)
        } else {
            0.0
        };
        row.caco = if self.plan.wants("caco2") {
            chematic_chem::caco2_precomputed(self.tpsa, self.logp_mr.0)
        } else {
            0.0
        };
        row.herg = if self.plan.wants("herg_risk") {
            chematic_chem::herg_risk_precomputed(self.molecule, self.logp_mr.0, self.mw)
        } else {
            0.0
        };
        row.cyp = if self.plan.wants("cyp3a4_risk") {
            {
                chematic_chem::cyp3a4_precomputed(
                    self.mw,
                    self.logp_mr.0,
                    chematic_chem::num_aromatic_heterocycles(self.molecule),
                    self.hba,
                )
            }
        } else {
            0.0
        };
        row.schultz = if self.plan.wants("schultz_mti") {
            chematic_chem::schultz_mti(self.molecule) as f64
        } else {
            0.0
        };
        row.gutman = if self.plan.wants("gutman_mti") {
            chematic_chem::gutman_mti(self.molecule) as f64
        } else {
            0.0
        };
        row.vabc = if self.plan.wants("vabc") {
            chematic_chem::vabc(self.molecule)
        } else {
            0.0
        };
        row.grav = if self.plan.wants("gravitational_index") {
            chematic_chem::gravitational_index(self.molecule)
        } else {
            0.0
        };
    }

    pub(super) fn fill_filters(&self, row: &mut DescriptorRow) {
        row.lip = self.plan.wants("lipinski_passes")
            && self.mw <= 500.0
            && self.hbd <= 5
            && self.hba <= 10
            && self.logp_mr.0 <= 5.0;
        row.veb =
            self.plan.wants("veber_passes") && self.tpsa <= 140.0 && self.rotatable_bonds <= 10;
        row.egan = self.plan.wants("egan_passes") && self.tpsa <= 131.6 && self.logp_mr.0 <= 5.88;
        row.ghose = self.plan.wants("ghose_passes")
            && (160.0..=480.0).contains(&self.mw)
            && (-0.4..=5.6).contains(&self.logp_mr.0)
            && (20.0..=70.0).contains(&(self.heavy_atoms as f64))
            && (40.0..=130.0).contains(&self.logp_mr.1);
        row.reos = self.plan.wants("reos_passes")
            && (200.0..=500.0).contains(&self.mw)
            && (-5.0..=5.0).contains(&self.logp_mr.0)
            && (0..=5).contains(&self.hbd)
            && (0..=10).contains(&self.hba)
            && (-2..=2).contains(&self.formal_charge)
            && (0..=8).contains(&self.rotatable_bonds)
            && (15..=50).contains(&self.heavy_atoms);
        row.pains = self.plan.wants("pains_passes") && chematic_chem::pains_passes(self.molecule);
        row.bbp =
            self.plan.wants("bbb_passes") && self.tpsa < 90.0 && self.mw < 400.0 && self.hbd <= 3;
    }
}

pub(super) struct DescriptorRecord {
    pub(super) row: DescriptorRow,
    pub(super) hbd: usize,
    pub(super) hba: usize,
    pub(super) rotatable_bonds: usize,
    pub(super) heavy_atoms: usize,
    pub(super) ring_count: usize,
    pub(super) aromatic_ring_count: usize,
    pub(super) num_heteroatoms: usize,
    pub(super) num_stereocenters: usize,
    pub(super) num_spiro_atoms: usize,
    pub(super) num_bridgehead_atoms: usize,
    pub(super) num_aromatic_heterocycles: usize,
    pub(super) num_aliphatic_heterocycles: usize,
    pub(super) num_saturated_rings: usize,
    pub(super) num_aliphatic_rings: usize,
    pub(super) num_unspecified_stereocenters: usize,
    pub(super) formal_charge: i32,
    pub(super) schultz_mti: u64,
    pub(super) gutman_mti: u64,
}

pub(super) fn compute_descriptor_record(molecule: &chematic_core::Molecule) -> DescriptorRecord {
    let rings = chematic_chem::ring_bundle(molecule);
    let topology = chematic_chem::topology_bundle(molecule);
    let (pka_acid, pka_base) = chematic_chem::pka_both(molecule);
    let (logp, mr) = chematic_chem::logp_and_mr(molecule);
    let (k1, k2, k3) = topology.kappa;
    let (c0, c1, c2, c3, c4, c0v, c1v, c2v, c3v, c4v) = topology.chi;
    let (sum_e, max_e, min_e) = chematic_chem::estate_all(molecule);
    let hbd = chematic_chem::hbd_count(molecule);
    let heavy_atoms = chematic_chem::heavy_atom_count(molecule);
    let formal_charge = chematic_chem::formal_charge_sum(molecule);
    DescriptorRecord {
        row: DescriptorRow {
            mw: chematic_chem::molecular_weight(molecule),
            exact_mass: chematic_chem::exact_mass(molecule),
            tpsa: chematic_chem::tpsa(molecule),
            logp,
            mr,
            hbd: hbd as f64,
            hba: rings.hba_count as f64,
            rb: rings.rotatable_bond_count as f64,
            hac: heavy_atoms as f64,
            rc: rings.ring_count as f64,
            arc: rings.aromatic_ring_count as f64,
            nh: chematic_chem::num_heteroatoms(molecule) as f64,
            nsc: chematic_chem::num_stereocenters(molecule) as f64,
            nsp: rings.num_spiro_atoms as f64,
            nbh: rings.num_bridgehead_atoms as f64,
            fsp3: chematic_chem::fsp3(molecule),
            qed: chematic_chem::qed(molecule),
            sa: chematic_chem::approximate_sa_score(molecule),
            fc: formal_charge as f64,
            asa: chematic_chem::labute_asa(molecule),
            bertz: chematic_chem::bertz_ct(molecule),
            wi: chematic_chem::wiener_index(molecule),
            k1,
            k2,
            k3,
            c0,
            c1,
            c2,
            c3,
            c4,
            c0v,
            c1v,
            c2v,
            c3v,
            c4v,
            n_ah: rings.num_aromatic_heterocycles as f64,
            n_alh: rings.num_aliphatic_heterocycles as f64,
            n_sr: rings.num_saturated_rings as f64,
            n_ar: rings.num_aliphatic_rings as f64,
            n_usc: chematic_chem::num_unspecified_stereocenters(molecule) as f64,
            sum_e,
            max_e,
            min_e,
            bbb: chematic_chem::bbb_score(molecule),
            caco: chematic_chem::caco2_permeability(molecule),
            herg: chematic_chem::herg_risk_score(molecule),
            cyp: chematic_chem::cyp3a4_inhibition_risk(molecule),
            schultz: chematic_chem::schultz_mti(molecule) as f64,
            gutman: chematic_chem::gutman_mti(molecule) as f64,
            vabc: chematic_chem::vabc(molecule),
            grav: chematic_chem::gravitational_index(molecule),
            lip: chematic_chem::lipinski_passes(molecule),
            veb: chematic_chem::veber_passes(molecule),
            egan: chematic_chem::egan_passes(molecule),
            ghose: chematic_chem::ghose_passes(molecule),
            reos: chematic_chem::reos_passes(molecule),
            pains: chematic_chem::pains_passes(molecule),
            bbp: chematic_chem::bbb_passes(molecule),
            pka_acid,
            pka_base,
        },
        hbd,
        hba: rings.hba_count,
        rotatable_bonds: rings.rotatable_bond_count,
        heavy_atoms,
        ring_count: rings.ring_count,
        aromatic_ring_count: rings.aromatic_ring_count,
        num_heteroatoms: chematic_chem::num_heteroatoms(molecule),
        num_stereocenters: chematic_chem::num_stereocenters(molecule),
        num_spiro_atoms: rings.num_spiro_atoms,
        num_bridgehead_atoms: rings.num_bridgehead_atoms,
        num_aromatic_heterocycles: rings.num_aromatic_heterocycles,
        num_aliphatic_heterocycles: rings.num_aliphatic_heterocycles,
        num_saturated_rings: rings.num_saturated_rings,
        num_aliphatic_rings: rings.num_aliphatic_rings,
        num_unspecified_stereocenters: chematic_chem::num_unspecified_stereocenters(molecule),
        formal_charge,
        schultz_mti: chematic_chem::schultz_mti(molecule),
        gutman_mti: chematic_chem::gutman_mti(molecule),
    }
}

pub(super) fn descriptor_record_to_pydict<'py>(
    py: Python<'py>,
    record: DescriptorRecord,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    set_descriptor_scalar_fields(&d, &record)?;
    set_descriptor_topology_fields(&d, &record)?;
    set_descriptor_screening_fields(py, &d, &record)?;
    Ok(d)
}

pub(super) fn set_descriptor_scalar_fields(
    d: &Bound<'_, PyDict>,
    record: &DescriptorRecord,
) -> PyResult<()> {
    let r = &record.row;
    for (name, value) in [
        ("mw", r.mw),
        ("exact_mass", r.exact_mass),
        ("tpsa", r.tpsa),
        ("logp", r.logp),
        ("molar_refractivity", r.mr),
        ("fsp3", r.fsp3),
        ("qed", r.qed),
        ("sa_score", r.sa),
        ("labute_asa", r.asa),
        ("bertz_ct", r.bertz),
        ("wiener_index", r.wi),
    ] {
        d.set_item(name, value)?;
    }
    d.set_item("hbd", record.hbd)?;
    d.set_item("hba", record.hba)?;
    d.set_item("rotatable_bonds", record.rotatable_bonds)?;
    d.set_item("heavy_atoms", record.heavy_atoms)?;
    d.set_item("formal_charge", record.formal_charge)?;
    Ok(())
}

pub(super) fn set_descriptor_topology_fields(
    d: &Bound<'_, PyDict>,
    record: &DescriptorRecord,
) -> PyResult<()> {
    let r = &record.row;
    d.set_item("ring_count", record.ring_count)?;
    d.set_item("aromatic_ring_count", record.aromatic_ring_count)?;
    d.set_item("num_heteroatoms", record.num_heteroatoms)?;
    d.set_item("num_stereocenters", record.num_stereocenters)?;
    d.set_item("num_spiro_atoms", record.num_spiro_atoms)?;
    d.set_item("num_bridgehead_atoms", record.num_bridgehead_atoms)?;
    d.set_item(
        "num_aromatic_heterocycles",
        record.num_aromatic_heterocycles,
    )?;
    d.set_item(
        "num_aliphatic_heterocycles",
        record.num_aliphatic_heterocycles,
    )?;
    d.set_item("num_saturated_rings", record.num_saturated_rings)?;
    d.set_item("num_aliphatic_rings", record.num_aliphatic_rings)?;
    d.set_item(
        "num_unspecified_stereocenters",
        record.num_unspecified_stereocenters,
    )?;
    for (name, value) in [
        ("kappa1", r.k1),
        ("kappa2", r.k2),
        ("kappa3", r.k3),
        ("chi0", r.c0),
        ("chi1", r.c1),
        ("chi2", r.c2),
        ("chi3", r.c3),
        ("chi4", r.c4),
        ("chi0v", r.c0v),
        ("chi1v", r.c1v),
        ("chi2v", r.c2v),
        ("chi3v", r.c3v),
        ("chi4v", r.c4v),
        ("sum_estate", r.sum_e),
        ("max_estate", r.max_e),
        ("min_estate", r.min_e),
    ] {
        d.set_item(name, value)?;
    }
    Ok(())
}

pub(super) fn set_descriptor_screening_fields(
    py: Python<'_>,
    d: &Bound<'_, PyDict>,
    record: &DescriptorRecord,
) -> PyResult<()> {
    let r = &record.row;
    for (name, value) in [
        ("lipinski_passes", r.lip),
        ("veber_passes", r.veb),
        ("egan_passes", r.egan),
        ("ghose_passes", r.ghose),
        ("reos_passes", r.reos),
        ("pains_passes", r.pains),
        ("bbb_passes", r.bbp),
    ] {
        d.set_item(name, value)?;
    }
    for (name, value) in [
        ("bbb_score", r.bbb),
        ("caco2", r.caco),
        ("herg_risk", r.herg),
        ("cyp3a4_risk", r.cyp),
        ("vabc", r.vabc),
        ("gravitational_index", r.grav),
    ] {
        d.set_item(name, value)?;
    }
    match r.pka_acid {
        Some(value) => d.set_item("pka_acid", value)?,
        None => d.set_item("pka_acid", py.None())?,
    }
    match r.pka_base {
        Some(value) => d.set_item("pka_base", value)?,
        None => d.set_item("pka_base", py.None())?,
    }
    d.set_item("schultz_mti", record.schultz_mti)?;
    d.set_item("gutman_mti", record.gutman_mti)?;
    Ok(())
}

pub(super) fn materialize_descriptor_columns<'py>(
    py: Python<'py>,
    rows: &[DescriptorRow],
    columns: &[String],
) -> PyResult<Bound<'py, PyDict>> {
    let out = PyDict::new(py);

    macro_rules! fcol {
        ($name:literal, $field:ident) => {
            if columns.iter().any(|column| column == $name) {
                let arr = Array1::from(rows.iter().map(|r| r.$field).collect::<Vec<f64>>());
                out.set_item($name, arr.into_pyarray(py))?;
            }
        };
    }
    macro_rules! bcol {
        ($name:literal, $field:ident) => {
            if columns.iter().any(|column| column == $name) {
                let arr = Array1::from(rows.iter().map(|r| r.$field).collect::<Vec<bool>>());
                out.set_item($name, arr.into_pyarray(py))?;
            }
        };
    }
    macro_rules! ocol {
        ($name:literal, $field:ident) => {
            if columns.iter().any(|column| column == $name) {
                let arr = Array1::from(
                    rows.iter()
                        .map(|r| r.$field.unwrap_or(f64::NAN))
                        .collect::<Vec<f64>>(),
                );
                out.set_item($name, arr.into_pyarray(py))?;
            }
        };
    }

    fcol!("mw", mw);
    fcol!("exact_mass", exact_mass);
    fcol!("tpsa", tpsa);
    fcol!("logp", logp);
    fcol!("molar_refractivity", mr);
    fcol!("hbd", hbd);
    fcol!("hba", hba);
    fcol!("rotatable_bonds", rb);
    fcol!("heavy_atoms", hac);
    fcol!("ring_count", rc);
    fcol!("aromatic_ring_count", arc);
    fcol!("num_heteroatoms", nh);
    fcol!("num_stereocenters", nsc);
    fcol!("num_spiro_atoms", nsp);
    fcol!("num_bridgehead_atoms", nbh);
    fcol!("fsp3", fsp3);
    fcol!("qed", qed);
    fcol!("sa_score", sa);
    fcol!("formal_charge", fc);
    fcol!("labute_asa", asa);
    fcol!("bertz_ct", bertz);
    fcol!("wiener_index", wi);
    fcol!("kappa1", k1);
    fcol!("kappa2", k2);
    fcol!("kappa3", k3);
    fcol!("chi0", c0);
    fcol!("chi1", c1);
    fcol!("chi2", c2);
    fcol!("chi3", c3);
    fcol!("chi4", c4);
    fcol!("chi0v", c0v);
    fcol!("chi1v", c1v);
    fcol!("chi2v", c2v);
    fcol!("chi3v", c3v);
    fcol!("chi4v", c4v);
    fcol!("num_aromatic_heterocycles", n_ah);
    fcol!("num_aliphatic_heterocycles", n_alh);
    fcol!("num_saturated_rings", n_sr);
    fcol!("num_aliphatic_rings", n_ar);
    fcol!("num_unspecified_stereocenters", n_usc);
    fcol!("sum_estate", sum_e);
    fcol!("max_estate", max_e);
    fcol!("min_estate", min_e);
    fcol!("bbb_score", bbb);
    fcol!("caco2", caco);
    fcol!("herg_risk", herg);
    fcol!("cyp3a4_risk", cyp);
    fcol!("schultz_mti", schultz);
    fcol!("gutman_mti", gutman);
    fcol!("vabc", vabc);
    fcol!("gravitational_index", grav);
    bcol!("lipinski_passes", lip);
    bcol!("veber_passes", veb);
    bcol!("egan_passes", egan);
    bcol!("ghose_passes", ghose);
    bcol!("reos_passes", reos);
    bcol!("pains_passes", pains);
    bcol!("bbb_passes", bbp);
    ocol!("pka_acid", pka_acid);
    ocol!("pka_base", pka_base);

    Ok(out)
}

// ---------------------------------------------------------------------------
// bulk.parse — parallel SMILES parsing
// ---------------------------------------------------------------------------
