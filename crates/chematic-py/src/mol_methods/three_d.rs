use super::*;

/// Embedded coordinates (RDKit-compatible ETKDG, seed 42) in `mol`'s atom
/// order; DREIDING-minimised coordinates when embedding fails.
pub(crate) fn embedded_coords(mol: &chematic_core::Molecule) -> chematic_3d::Coords3D {
    let explicit = chematic_chem::add_hydrogens(mol);
    match chematic_3d::rdkit_embed::rdkit_embed_molecule(&explicit, &Default::default()) {
        // `add_hydrogens` appends the new hydrogens after `mol`'s atoms.
        Ok(points) => {
            let mut coords = chematic_3d::Coords3D::new_zeroed(mol.atom_count());
            for (point, &[x, y, z]) in coords.points.iter_mut().zip(&points) {
                *point = chematic_3d::Point3::new(x, y, z);
            }
            coords
        }
        Err(_) => chematic_3d::generate_and_minimize_dreiding(mol),
    }
}

fn append_extended_cip_entries<'py>(
    py: Python<'py>,
    mol: &chematic_core::Molecule,
    relative_bonds: Vec<(chematic_core::BondIdx, chematic_chem::DoubleBondCip)>,
    entries: &mut Vec<Bound<'py, PyDict>>,
) -> PyResult<()> {
    for (idx, code) in relative_bonds {
        let entry = PyDict::new(py);
        let bond = mol.bond(idx);
        entry.set_item("atom_idx", bond.atom1.0)?;
        entry.set_item("bond_idx", idx.0)?;
        entry.set_item("bond_atoms", (bond.atom1.0, bond.atom2.0))?;
        entry.set_item("descriptor", code.as_str())?;
        entries.push(entry);
    }
    for (idx, code) in chematic_chem::assign_atropisomer_cip(mol) {
        let entry = PyDict::new(py);
        let bond = mol.bond(idx);
        entry.set_item("atom_idx", bond.atom1.0)?;
        entry.set_item("bond_idx", idx.0)?;
        entry.set_item("bond_atoms", (bond.atom1.0, bond.atom2.0))?;
        entry.set_item("descriptor", code.as_str())?;
        entries.push(entry);
    }
    for axis in chematic_chem::assign_cumulene_ez(mol) {
        let entry = PyDict::new(py);
        let atoms: Vec<_> = axis.atoms.iter().map(|atom| atom.0).collect();
        entry.set_item("atom_idx", atoms[0])?;
        entry.set_item("cumulene_atoms", atoms)?;
        entry.set_item(
            "descriptor",
            if axis.descriptor == chematic_core::CipCode::E {
                "E"
            } else {
                "Z"
            },
        )?;
        entries.push(entry);
    }
    Ok(())
}

fn checked_transform_coords(
    mol: &chematic_core::Molecule,
    coords: &[[f64; 3]],
    atoms: &[usize],
) -> PyResult<chematic_3d::Coords3D> {
    if coords.len() != mol.atom_count() {
        return Err(PyValueError::new_err(format!(
            "expected {} coordinates, got {}",
            mol.atom_count(),
            coords.len()
        )));
    }
    if let Some(&atom) = atoms.iter().find(|&&atom| atom >= mol.atom_count()) {
        return Err(PyValueError::new_err(format!(
            "atom index {atom} is out of range for {} atoms",
            mol.atom_count()
        )));
    }
    if coords.iter().flatten().any(|value| !value.is_finite()) {
        return Err(PyValueError::new_err("coordinates must all be finite"));
    }
    Ok(flat_to_coords3d(coords))
}

fn transform_coords_to_python(coords: &chematic_3d::Coords3D) -> Vec<Vec<f64>> {
    coords.points.iter().map(|p| vec![p.x, p.y, p.z]).collect()
}

#[pymethods]
impl Mol {
    // -----------------------------------------------------------------------
    // Sprint 2: additional descriptors & fingerprints
    // -----------------------------------------------------------------------

    /// XLogP3 — alternative logP (Wang et al. 2000).
    #[getter]
    fn xlogp3(&self) -> f64 {
        chematic_chem::xlogp3(&self.inner)
    }

    /// Per-atom XLogP3 contributions — one float per heavy atom.
    fn xlogp3_per_atom(&self) -> Vec<f64> {
        chematic_chem::xlogp3_per_atom(&self.inner)
    }

    /// 2D autocorrelation descriptors — flat list of floats (mordred/Dragon compatible).
    fn autocorr_2d(&self) -> Vec<f64> {
        chematic_chem::autocorr_2d(&self.inner)
    }

    /// Hall-Kier alpha — correction term for kappa shape indices.
    #[getter]
    fn hall_kier_alpha(&self) -> f64 {
        chematic_chem::hall_kier_alpha(&self.inner)
    }

    /// PEOE VSA — bins of van der Waals surface area by partial charge.
    fn peoe_vsa(&self) -> Vec<f64> {
        chematic_chem::peoe_vsa(&self.inner)
    }

    /// SLogP VSA — bins of van der Waals surface area by SLogP contribution.
    fn slogp_vsa(&self) -> Vec<f64> {
        chematic_chem::slogp_vsa(&self.inner)
    }

    /// SMR VSA — bins of van der Waals surface area by molar refractivity.
    fn smr_vsa(&self) -> Vec<f64> {
        chematic_chem::smr_vsa(&self.inner)
    }

    /// EState VSA — bins of van der Waals surface area by E-state index.
    fn estate_vsa(&self) -> Vec<f64> {
        chematic_chem::estate_vsa(&self.inner)
    }

    /// USRCAT — 42-element topological shape/pharmacophore descriptor.
    fn usrcat(&self) -> Vec<f64> {
        chematic_chem::usrcat(&self.inner).to_vec()
    }

    /// Write this molecule as a 3D SDF record with partial charges.
    ///
    /// ``coords``: ``[[x,y,z], ...]`` (Å), one per heavy atom.
    /// ``charges``: partial charges, one per heavy atom.
    ///
    /// The charges are written as a ``> <PARTIAL_CHARGES>`` SD data field.
    fn to_sdf_with_charges(&self, coords: Vec<[f64; 3]>, charges: Vec<f64>) -> String {
        let conformer = chematic_core::Coords3D {
            points: coords
                .into_iter()
                .map(|[x, y, z]| chematic_core::Point3::new(x, y, z))
                .collect(),
        };
        let mut out = chematic_mol::write_mol_with_conformer(
            &self.inner,
            &chematic_mol::MolMetadata::default(),
            &conformer,
        );
        if !charges.is_empty() {
            out.push_str("> <PARTIAL_CHARGES>\n");
            let vals: Vec<String> = charges.iter().map(|q| format!("{q:.4}")).collect();
            out.push_str(&vals.join(" "));
            out.push_str("\n\n");
        }
        out.push_str("$$$$\n");
        out
    }

    /// Pharmacophore 2D fingerprint as bytes (256 bytes = 2048 bits).
    ///
    /// Compatible with :func:`tanimoto`. Encodes HBD, HBA, hydrophobic,
    /// aromatic, and positive/negative pharmacophore features plus binned
    /// topological distances for every feature-type pair.
    ///
    /// ``version`` selects the bit layout (default
    /// :data:`PHARMACOPHORE_FP_VERSION`, currently 2: all 21 feature pairs).
    /// ``version=1`` reproduces fingerprints from chematic 1.2.12 and older,
    /// which only encode the 6 donor pairs. Store the version with saved
    /// fingerprints and only compare fingerprints of the same version.
    #[pyo3(signature = (version = 2))]
    fn pharmacophore_fp(&self, version: u32) -> PyResult<Vec<u8>> {
        let version = pharmacophore_version(version)?;
        Ok(bitvec2048_to_bytes(
            &chematic_fp::pharmacophore_fp_2d_with_version(&self.inner, version),
        ))
    }

    /// Two-dimensional pharmacophore fingerprint as a dense NumPy bit vector.
    #[pyo3(signature = (version = 2))]
    fn pharmacophore_fp_numpy<'py>(
        &self,
        py: Python<'py>,
        version: u32,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        let packed = self.pharmacophore_fp(version)?;
        Ok(packed_fingerprint_to_numpy(py, &packed, 2048))
    }

    /// MHFP (MinHash Fingerprint) — 128 u64 hash values.
    ///
    /// Use :func:`tanimoto_mhfp` for similarity (position-wise, not bitwise).
    fn mhfp(&self) -> Vec<u64> {
        chematic_fp::mhfp_128(&self.inner).hashes
    }

    /// MinHash fingerprint with custom parameters.
    ///
    /// Returns a list of ``num_hashes`` unsigned 64-bit integers.
    /// Use :func:`tanimoto_mhfp` for similarity comparison.
    ///
    /// Args:
    ///     radius: circular subgraph radius (default 2, equivalent to ECFP4 radius)
    ///     num_hashes: fingerprint length in hash slots (default 128)
    ///     seed: hash seed for reproducibility (default 0)
    ///
    ///     fp = mol.mhfp_config(radius=3, num_hashes=256)
    ///     sim = chematic.tanimoto_mhfp(fp, other.mhfp_config(radius=3, num_hashes=256))
    #[pyo3(signature = (radius = 2, num_hashes = 128, seed = 0))]
    fn mhfp_config(&self, radius: u32, num_hashes: usize, seed: u64) -> Vec<u64> {
        let config = chematic_fp::MhfpConfig {
            radius,
            num_hashes,
            seed,
        };
        chematic_fp::mhfp_with_config(&self.inner, &config).hashes
    }

    // -----------------------------------------------------------------------
    // Sprint 3: charges, structure analysis, 3D shape, conformer tools
    // -----------------------------------------------------------------------

    /// RDKit's MHFP: ``rdMHFPFingerprint.MHFPEncoder(n_permutations,
    /// seed).EncodeMol(mol, radius, rings, isomeric, kekulize, min_radius)``
    /// (RDKit 2026.09), ``n_permutations`` unsigned 32-bit minimum hashes.
    ///
    /// RDKit writes hydrogens the input spelled out (``[CH3]``, molfile H
    /// counts) into its shingles, so the same molecule can give different
    /// values; ``normalize_hydrogens=True`` (chematic option) first rewrites
    /// the molecule as RDKit's canonical SMILES, which removes that.
    /// Compare two with :func:`tanimoto_mhfp`. :meth:`mhfp` is
    /// chematic's own MinHash fingerprint.
    #[pyo3(signature = (n_permutations = 2048, seed = 42, radius = 3, rings = true, isomeric = false, kekulize = false, min_radius = 1, normalize_hydrogens = false))]
    #[allow(clippy::too_many_arguments)]
    fn rdkit_mhfp(
        &self,
        n_permutations: usize,
        seed: u32,
        radius: u32,
        rings: bool,
        isomeric: bool,
        kekulize: bool,
        min_radius: u32,
        normalize_hydrogens: bool,
    ) -> PyResult<Vec<u32>> {
        if n_permutations == 0 {
            return Err(PyValueError::new_err("n_permutations must be positive"));
        }
        let options = rdkit_mhfp_options(
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
            normalize_hydrogens,
        );
        chematic_fp::rdkit_mhfp(&self.inner, n_permutations, seed, &options)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// RDKit's SECFP: ``MHFPEncoder.EncodeSECFPMol(mol, radius, rings,
    /// isomeric, kekulize, min_radius, length)`` (RDKit 2026.09) as packed
    /// bytes (LSB-first). ``normalize_hydrogens`` as in :meth:`rdkit_mhfp`.
    #[pyo3(signature = (length = 2048, radius = 3, rings = true, isomeric = false, kekulize = false, min_radius = 1, normalize_hydrogens = false))]
    #[allow(clippy::too_many_arguments)]
    fn rdkit_secfp(
        &self,
        length: usize,
        radius: u32,
        rings: bool,
        isomeric: bool,
        kekulize: bool,
        min_radius: u32,
        normalize_hydrogens: bool,
    ) -> PyResult<Vec<u8>> {
        let options = rdkit_mhfp_options(
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
            normalize_hydrogens,
        );
        chematic_fp::rdkit_secfp(&self.inner, length, &options)
            .map(|fp| fp.to_le_bytes())
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// :meth:`rdkit_secfp` as a dense NumPy bit vector.
    #[pyo3(signature = (length = 2048, radius = 3, rings = true, isomeric = false, kekulize = false, min_radius = 1, normalize_hydrogens = false))]
    #[allow(clippy::too_many_arguments)]
    fn rdkit_secfp_numpy<'py>(
        &self,
        py: Python<'py>,
        length: usize,
        radius: u32,
        rings: bool,
        isomeric: bool,
        kekulize: bool,
        min_radius: u32,
        normalize_hydrogens: bool,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        let packed = self.rdkit_secfp(
            length,
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
            normalize_hydrogens,
        )?;
        Ok(packed_fingerprint_to_numpy(py, &packed, length))
    }

    /// The SMILES shingles behind :meth:`rdkit_mhfp` and :meth:`rdkit_secfp`:
    /// ``MHFPEncoder.CreateShinglingFromMol(mol, radius, rings, isomeric,
    /// kekulize, min_radius)`` in RDKit's order.
    #[pyo3(signature = (radius = 3, rings = true, isomeric = false, kekulize = false, min_radius = 1, normalize_hydrogens = false))]
    fn rdkit_mhfp_shingles(
        &self,
        radius: u32,
        rings: bool,
        isomeric: bool,
        kekulize: bool,
        min_radius: u32,
        normalize_hydrogens: bool,
    ) -> PyResult<Vec<String>> {
        let options = rdkit_mhfp_options(
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
            normalize_hydrogens,
        );
        chematic_fp::rdkit_mhfp_shingles(&self.inner, &options)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Gasteiger–Marsili partial charges, one float per atom of this
    /// molecule, bit-identical to RDKit's ``ComputeGasteigerCharges``.
    ///
    /// With implicit hydrogens each heavy atom carries its hydrogens' pooled
    /// charge. Docking programs need polar hydrogens as atoms (AutoDock Vina
    /// types hydrogen-bond donors from them), so for docking compute the
    /// charges on the explicit-hydrogen molecule::
    ///
    ///     mh = chematic.from_smiles(smiles).rdkit_add_hydrogens()
    ///     coords = mh.rdkit_embed(random_seed=42)  # every atom, H included
    ///     charges = mh.gasteiger_charges()         # every atom, H included
    ///     pdbqt = mh.to_pdbqt([tuple(p) for p in coords], charges, "LIG")
    ///
    /// ``to_pdbqt`` writes a rigid body without a torsion tree; a flexible
    /// Vina ligand also needs ``ROOT``/``BRANCH``/``TORSDOF`` records.
    /// ``scripts/validation/ligand_prep_rdkit_diff.py`` diffs these stages
    /// against RDKit on your own inputs.
    fn gasteiger_charges(&self) -> Vec<f64> {
        chematic_chem::gasteiger_charges(&self.inner)
    }

    /// CIP stereochemistry assignments — list of ``{"atom_idx": int, "descriptor": str}`` dicts.
    ///
    /// Double-bond descriptors are ``"E"``, ``"Z"``, ``"seqCis"`` or ``"seqTrans"``.
    /// A double-bond entry uses its first atom as ``atom_idx`` and carries ``"bond_idx"`` and ``"bond_atoms"`` (the
    /// double bond's index and its two atoms).
    /// Configured odd cumulenes in ``"accurate"`` mode carry ``"cumulene_atoms"``
    /// (the full chain in order, starting at ``atom_idx``).
    /// Atropisomer axes in ``"accurate"`` mode get ``"P"``/``"M"`` (``"p"``/``"m"``
    /// when pseudoasymmetric), keyed like a double bond.
    /// Only assigned stereogenic units are returned.
    ///
    /// ``mode`` selects the CIP engine:
    ///
    /// - ``"accurate"`` (default since 1.2.13) — a hierarchical-digraph engine
    ///   for tetrahedral R/S that matches RDKit's ``rdCIPLabeler`` on every
    ///   resolved centre of the pinned stereo differential
    ///   (``validation/results/stereo-rdkit-differential-2026-12-03.json``);
    ///   E/Z from the same engine's substituent
    ///   ranking, allenes from legacy. Atoms it explicitly can't
    ///   resolve (a genuine tie, or exceeding its computation budget) are omitted
    ///   here and reported instead via :meth:`cip_stereo_unresolved` — never a
    ///   silently-guessed label. A phosphorus on an unsaturated ring
    ///   (cyclophosphazene) gets RDKit's CIPLabeler label, which flips between
    ///   the ring's Kekulé spellings in both libraries; its entry carries
    ///   ``"kekule_dependent": True``. Saturated ring lone-pair centres use
    ///   the recorded ligand order. Use :meth:`rdkit_parsed` before calling
    ///   this method to apply RDKit's SMILES reader conventions.
    /// - ``"legacy"`` (deprecated) — the original fast engine (the default
    ///   through 1.2.12). It disagrees with ``rdCIPLabeler`` on about 15% of
    ///   fully specified stereoisomers in that differential and emits a
    ///   ``DeprecationWarning``; kept only for reproducing old output.
    #[pyo3(signature = (mode = "accurate"))]
    fn cip_stereo<'py>(&self, py: Python<'py>, mode: &str) -> PyResult<Vec<Bound<'py, PyDict>>> {
        use chematic_core::CipCode;
        let (assignments, mut ez_bonds, relative_bonds) = match mode {
            "legacy" => {
                PyErr::warn(
                    py,
                    py.get_type::<pyo3::exceptions::PyDeprecationWarning>().as_any(),
                    c"cip_stereo(mode=\"legacy\") is deprecated: it disagrees with RDKit's rdCIPLabeler on ring centres; use the default mode=\"accurate\"",
                    1,
                )?;
                let assignments = chematic_chem::assign_cip(&self.inner).assignments;
                let ez_bonds = if assignments
                    .iter()
                    .any(|(_, code)| matches!(code, CipCode::E | CipCode::Z))
                {
                    chematic_chem::assign_ez_bonds(&self.inner)
                } else {
                    Vec::new()
                };
                (assignments, ez_bonds, Vec::new())
            }
            "accurate" => {
                let (labels, bonds) =
                    chematic_chem::assign_accurate_cip_with_double_bond_labels(&self.inner)
                        .map_err(|e| PyValueError::new_err(e.to_string()))?;
                let absolute = bonds
                    .iter()
                    .filter_map(|&(bond, code)| code.absolute().map(|code| (bond, code)))
                    .collect();
                let relative = bonds
                    .into_iter()
                    .filter(|(_, code)| code.absolute().is_none())
                    .collect::<Vec<_>>();
                (labels.assignments, absolute, relative)
            }
            other => {
                return Err(PyValueError::new_err(format!(
                    "unknown CIP mode '{other}' -- expected 'legacy' or 'accurate'"
                )));
            }
        };
        let mut entries = assignments
            .iter()
            .map(|(idx, code)| {
                let d = PyDict::new(py);
                d.set_item("atom_idx", idx.0 as usize)?;
                if matches!(code, CipCode::E | CipCode::Z)
                    && let Some(pos) = ez_bonds
                        .iter()
                        .position(|&(bidx, c)| c == *code && self.inner.bond(bidx).atom1 == *idx)
                {
                    let (bidx, _) = ez_bonds.remove(pos);
                    let bond = self.inner.bond(bidx);
                    d.set_item("bond_idx", bidx.0 as usize)?;
                    d.set_item("bond_atoms", (bond.atom1.0 as usize, bond.atom2.0 as usize))?;
                }
                let label = match code {
                    CipCode::R => "R",
                    CipCode::S => "S",
                    CipCode::E => "E",
                    CipCode::Z => "Z",
                    CipCode::LowerR => "r",
                    CipCode::LowerS => "s",
                };
                d.set_item("descriptor", label)?;
                if mode == "accurate"
                    && matches!(
                        code,
                        CipCode::R | CipCode::S | CipCode::LowerR | CipCode::LowerS
                    )
                    && chematic_chem::cip_label_depends_on_kekule_spelling(&self.inner, *idx)
                {
                    d.set_item("kekule_dependent", true)?;
                }
                Ok(d)
            })
            .collect::<PyResult<Vec<_>>>()?;
        if mode == "accurate" {
            // An E/Z bond whose first atom is itself an R/S centre
            // (`C/[As@H](C)=N\N`) has no atom entry to carry it.
            for (bidx, code) in ez_bonds {
                let bond = self.inner.bond(bidx);
                let d = PyDict::new(py);
                d.set_item("atom_idx", bond.atom1.0 as usize)?;
                d.set_item("bond_idx", bidx.0 as usize)?;
                d.set_item("bond_atoms", (bond.atom1.0 as usize, bond.atom2.0 as usize))?;
                d.set_item("descriptor", if code == CipCode::E { "E" } else { "Z" })?;
                entries.push(d);
            }
            append_extended_cip_entries(py, &self.inner, relative_bonds, &mut entries)?;
        }
        Ok(entries)
    }

    /// Atoms :meth:`cip_stereo`\ (``mode="accurate"``) could not resolve a tetrahedral
    /// R/S for — list of ``{"atom_idx": int, "reason": str}`` dicts, ``reason`` is
    /// ``"tied"`` (a genuine CIP-rule tie, not a missing rule),
    /// ``"budget_exceeded"``, ``"oracle_unstable"``, or ``"lone_pair_center"`` (a
    /// stereo-tagged three-ligand centre on an aromatic ring, or one with a
    /// hydrogen ligand; saturated ring centres such as bridgehead amines are
    /// labelled, see :meth:`cip_stereo`).
    /// Always empty for ``mode="legacy"`` (that engine never reports "I don't know").
    fn cip_stereo_unresolved<'py>(&self, py: Python<'py>) -> PyResult<Vec<Bound<'py, PyDict>>> {
        let result =
            chematic_chem::assign_cip_with_mode(&self.inner, chematic_chem::CipMode::Accurate)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        result
            .unresolved
            .iter()
            .map(|(idx, reason)| {
                let d = PyDict::new(py);
                d.set_item("atom_idx", idx.0 as usize)?;
                let label = match reason {
                    chematic_chem::CipUnresolvedReason::Tied => "tied",
                    chematic_chem::CipUnresolvedReason::BudgetExceeded => "budget_exceeded",
                    chematic_chem::CipUnresolvedReason::OracleUnstable => "oracle_unstable",
                    chematic_chem::CipUnresolvedReason::LonePairCenter => "lone_pair_center",
                };
                d.set_item("reason", label)?;
                Ok(d)
            })
            .collect()
    }

    /// Names of PAINS structural alerts matched by this molecule.
    ///
    /// Returns an empty list when no alerts match (i.e. same as :attr:`pains_passes` == True).
    fn pains_alerts(&self) -> Vec<String> {
        chematic_chem::pains_matches(&self.inner)
            .iter()
            .map(|s| s.to_string())
            .collect()
    }

    /// Names of Brenk structural alerts (instability / toxicity) matched by this molecule.
    fn brenk_alerts(&self) -> Vec<String> {
        chematic_chem::brenk_matches(&self.inner)
            .iter()
            .map(|s| s.to_string())
            .collect()
    }

    /// PAINS alerts with matched heavy-atom indices for substructure highlighting.
    ///
    /// Returns ``list[tuple[str, list[int]]]``: each entry is
    /// ``(alert_name, [atom_idx, ...])`` where the atom indices refer to
    /// heavy atoms in this molecule.  Use the indices with the ``highlight``
    /// parameter of :meth:`svg` or pass directly to
    /// ``chematic.depict.render_svg_highlighted``.
    ///
    ///     for name, atoms in mol.pains_alerts_detailed():
    ///         print(f"{name}: atoms {atoms}")
    ///
    /// ``families`` restricts the alerts to RDKit FilterCatalog families
    /// (any of ``"A"``, ``"B"``, ``"C"``); the default is all three.
    #[pyo3(signature = (families=None))]
    fn pains_alerts_detailed(
        &self,
        families: Option<Vec<String>>,
    ) -> PyResult<Vec<(String, Vec<usize>)>> {
        let matches = match families {
            None => chematic_chem::pains_matches_detailed(&self.inner),
            Some(names) => {
                let mut fams = Vec::with_capacity(names.len());
                for n in names {
                    fams.push(
                        match n.trim_start_matches("PAINS_").to_ascii_uppercase().as_str() {
                            "A" => chematic_chem::PainsFamily::A,
                            "B" => chematic_chem::PainsFamily::B,
                            "C" => chematic_chem::PainsFamily::C,
                            _ => {
                                return Err(PyValueError::new_err(format!(
                                    "unknown PAINS family {n:?}; use \"A\", \"B\" or \"C\""
                                )));
                            }
                        },
                    );
                }
                chematic_chem::pains_matches_detailed_in(&self.inner, &fams)
            }
        };
        Ok(matches
            .into_iter()
            .map(|(name, idxs)| {
                (
                    name.to_string(),
                    idxs.into_iter().map(|a| a.0 as usize).collect(),
                )
            })
            .collect())
    }

    /// Brenk structural alerts with matched heavy-atom indices for highlighting.
    ///
    /// Returns ``list[tuple[str, list[int]]]`` — same format as
    /// :meth:`pains_alerts_detailed`.
    ///
    ///     for name, atoms in mol.brenk_alerts_detailed():
    ///         print(f"{name}: atoms {atoms}")
    fn brenk_alerts_detailed(&self) -> Vec<(String, Vec<usize>)> {
        chematic_chem::brenk_matches_detailed(&self.inner)
            .into_iter()
            .map(|(name, idxs)| {
                (
                    name.to_string(),
                    idxs.into_iter().map(|a| a.0 as usize).collect(),
                )
            })
            .collect()
    }

    /// SVG depiction with structural alert atoms highlighted in red.
    ///
    /// Combines PAINS and Brenk alerts.  Atoms belonging to flagged
    /// substructures are coloured red; all others use the standard
    /// CPK colour scheme.
    ///
    ///     svg_str = mol.svg_with_alerts()
    ///     svg_str = mol.svg_with_alerts(width=600, height=400)
    #[pyo3(signature = (width = None, height = None))]
    fn svg_with_alerts(&self, width: Option<u32>, height: Option<u32>) -> String {
        use chematic_core::AtomIdx;

        let pains = chematic_chem::pains_matches_detailed(&self.inner);
        let brenk = chematic_chem::brenk_matches_detailed(&self.inner);

        let mut opts = chematic_depict::RenderOptions {
            width,
            height,
            highlight_color: "#FF4444".to_string(),
            ..Default::default()
        };
        for atom in pains.into_iter().chain(brenk).flat_map(|(_, atoms)| atoms) {
            opts.highlight_atoms.insert(AtomIdx(atom.0));
        }
        chematic_mol::stereo_depiction::with_stereo_depiction(&self.inner, |m, layout| {
            chematic_depict::render_svg_opts(m, layout, &opts)
        })
    }

    /// Named functional groups detected in this molecule — list of group names.
    ///
    /// Names include: hydroxyl, carbonyl, carboxyl, aldehyde, ketone, amine,
    /// amide, ester, nitrile, sulfide, sulfonyl, phosphate, and more.
    fn named_functional_groups(&self) -> Vec<String> {
        chematic_chem::detect_named_functional_groups(&self.inner)
            .into_iter()
            .map(|g| g.name.to_string())
            .collect()
    }

    // ---- 3D shape descriptors ----

    /// Principal Moments of Inertia — ``[PMI1, PMI2, PMI3]`` (ascending order).
    ///
    /// ``coords``: ``[[x,y,z], ...]`` (Å), one per heavy atom.
    /// Used to classify shape as rod / disc / sphere in PMI plots.
    fn pmi(&self, coords: Vec<[f64; 3]>) -> PyResult<[f64; 3]> {
        let c3d = checked_coords3d(&self.inner, &coords)?;
        let (p1, p2, p3) = chematic_3d::pmi(&self.inner, &c3d);
        Ok([p1, p2, p3])
    }

    /// Normalised Principal Moments — ``[NPR1, NPR2]``.
    ///
    /// NPR1 = PMI1/PMI3, NPR2 = PMI2/PMI3. Values in [0, 1].
    /// Rod: NPR1≈0, NPR2≈0.5; Sphere: NPR1≈NPR2≈1; Disc: NPR1≈0.5, NPR2≈1.
    fn npr(&self, coords: Vec<[f64; 3]>) -> PyResult<[f64; 2]> {
        let c3d = checked_coords3d(&self.inner, &coords)?;
        Ok([
            chematic_3d::npr1(&self.inner, &c3d),
            chematic_3d::npr2(&self.inner, &c3d),
        ])
    }

    /// Asphericity — deviation from a perfect sphere. Range [0, 1].
    fn asphericity(&self, coords: Vec<[f64; 3]>) -> PyResult<f64> {
        let coords = checked_coords3d(&self.inner, &coords)?;
        Ok(chematic_3d::asphericity(&self.inner, &coords))
    }

    /// Eccentricity — elongation measure. Range [0, 1].
    fn eccentricity(&self, coords: Vec<[f64; 3]>) -> PyResult<f64> {
        let coords = checked_coords3d(&self.inner, &coords)?;
        Ok(chematic_3d::eccentricity(&self.inner, &coords))
    }

    /// Radius of gyration (Å).
    fn radius_of_gyration(&self, coords: Vec<[f64; 3]>) -> PyResult<f64> {
        let coords = checked_coords3d(&self.inner, &coords)?;
        Ok(chematic_3d::radius_of_gyration(&self.inner, &coords))
    }

    /// Plane of Best Fit (PBF) — deviation of atoms from the least-squares plane (Å).
    fn plane_of_best_fit(&self, coords: Vec<[f64; 3]>) -> PyResult<f64> {
        let coords = checked_coords3d(&self.inner, &coords)?;
        Ok(chematic_3d::plane_of_best_fit(&self.inner, &coords))
    }

    // ---- Conformer editing tools ----

    /// Generate 3D coordinates with RDKit-compatible ETKDG (seed 42).
    ///
    /// Returns ``[[x,y,z], ...]`` (Å), one per atom of the molecule. Hydrogens
    /// are added for the embedding and left out of the result. If embedding
    /// fails, DREIDING-minimised coordinates are returned.
    fn generate_3d_etkdg(&self) -> Vec<Vec<f64>> {
        let c3d = embedded_coords(&self.inner);
        c3d.points.iter().map(|p| vec![p.x, p.y, p.z]).collect()
    }

    /// Measure dihedral angle i–j–k–l in degrees.
    ///
    /// Returns ``None`` when three atoms are collinear (undefined dihedral).
    fn get_dihedral(
        &self,
        coords: Vec<[f64; 3]>,
        i: usize,
        j: usize,
        k: usize,
        l: usize,
    ) -> PyResult<Option<f64>> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j, k, l])?;
        match chematic_3d::try_get_dihedral_deg(
            &c3d,
            &self.inner,
            AtomIdx(i as u32),
            AtomIdx(j as u32),
            AtomIdx(k as u32),
            AtomIdx(l as u32),
        ) {
            Ok(value) => Ok(Some(value)),
            Err(chematic_3d::MolTransformError::UndefinedDihedral) => Ok(None),
            Err(error) => Err(PyValueError::new_err(error.to_string())),
        }
    }

    /// Set dihedral angle i–j–k–l to ``angle_deg`` degrees.
    ///
    /// Returns new ``[[x,y,z], ...]`` coordinates with atoms on the l-side
    /// of the j–k bond rotated to the target angle.
    fn set_dihedral(
        &self,
        coords: Vec<[f64; 3]>,
        i: usize,
        j: usize,
        k: usize,
        l: usize,
        angle_deg: f64,
    ) -> PyResult<Vec<Vec<f64>>> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j, k, l])?;
        let new_c3d = chematic_3d::try_set_dihedral(
            &c3d,
            &self.inner,
            AtomIdx(i as u32),
            AtomIdx(j as u32),
            AtomIdx(k as u32),
            AtomIdx(l as u32),
            angle_deg.to_radians(),
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(transform_coords_to_python(&new_c3d))
    }

    /// Measure bond length between atoms i and j (Å).
    fn get_bond_length(&self, coords: Vec<[f64; 3]>, i: usize, j: usize) -> PyResult<f64> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j])?;
        chematic_3d::try_get_bond_length(&c3d, &self.inner, AtomIdx(i as u32), AtomIdx(j as u32))
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Measure bond angle i–j–k in degrees (j is the central atom).
    fn get_bond_angle(&self, coords: Vec<[f64; 3]>, i: usize, j: usize, k: usize) -> PyResult<f64> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j, k])?;
        chematic_3d::try_get_bond_angle_deg(
            &c3d,
            &self.inner,
            AtomIdx(i as u32),
            AtomIdx(j as u32),
            AtomIdx(k as u32),
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    /// Set bond length i-j to ``length`` Å.
    ///
    /// Atom i stays fixed; atom j and its side of the molecular graph move as
    /// one rigid fragment. Ring bonds are rejected, matching RDKit's
    /// ``rdMolTransforms.SetBondLength`` contract.
    fn set_bond_length(
        &self,
        coords: Vec<[f64; 3]>,
        i: usize,
        j: usize,
        length: f64,
    ) -> PyResult<Vec<Vec<f64>>> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j])?;
        let changed = chematic_3d::set_bond_length(
            &c3d,
            &self.inner,
            AtomIdx(i as u32),
            AtomIdx(j as u32),
            length,
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(transform_coords_to_python(&changed))
    }

    /// Set bond angle i-j-k to ``angle_deg`` degrees.
    ///
    /// Atoms i and j stay fixed; atom k and its side of the molecular graph
    /// rotate as one rigid fragment. Two ring bonds are rejected, matching
    /// RDKit's ``rdMolTransforms.SetAngleDeg`` contract.
    fn set_bond_angle(
        &self,
        coords: Vec<[f64; 3]>,
        i: usize,
        j: usize,
        k: usize,
        angle_deg: f64,
    ) -> PyResult<Vec<Vec<f64>>> {
        use chematic_core::AtomIdx;
        let c3d = checked_transform_coords(&self.inner, &coords, &[i, j, k])?;
        let changed = chematic_3d::set_bond_angle(
            &c3d,
            &self.inner,
            AtomIdx(i as u32),
            AtomIdx(j as u32),
            AtomIdx(k as u32),
            angle_deg.to_radians(),
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(transform_coords_to_python(&changed))
    }

    /// Compute the RDKit-style principal-axis transform for a conformer.
    ///
    /// The result is a row-major 4x4 homogeneous matrix. Eigenvector signs
    /// are solver-dependent, so equivalent frames may differ by a
    /// 180-degree proper rotation across platforms.
    #[pyo3(signature = (coords, center = None, normalize_covar = false, ignore_hs = true))]
    fn compute_canonical_transform(
        &self,
        coords: Vec<[f64; 3]>,
        center: Option<[f64; 3]>,
        normalize_covar: bool,
        ignore_hs: bool,
    ) -> PyResult<Vec<Vec<f64>>> {
        let c3d = checked_transform_coords(&self.inner, &coords, &[])?;
        let transform = chematic_3d::compute_canonical_transform(
            &c3d,
            &self.inner,
            center,
            normalize_covar,
            ignore_hs,
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(transform.matrix.into_iter().map(Vec::from).collect())
    }

    /// Return a conformer centered and aligned to its principal axes.
    #[pyo3(signature = (coords, center = None, normalize_covar = false, ignore_hs = true))]
    fn canonicalize_conformer(
        &self,
        coords: Vec<[f64; 3]>,
        center: Option<[f64; 3]>,
        normalize_covar: bool,
        ignore_hs: bool,
    ) -> PyResult<Vec<Vec<f64>>> {
        let c3d = checked_transform_coords(&self.inner, &coords, &[])?;
        let canonical = chematic_3d::canonicalize_conformer(
            &c3d,
            &self.inner,
            center,
            normalize_covar,
            ignore_hs,
        )
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
        Ok(transform_coords_to_python(&canonical))
    }

    // -----------------------------------------------------------------------
    // Sprint 4: additional fingerprints
    // -----------------------------------------------------------------------

    /// RDKit-style Daylight path fingerprint as bytes (256 bytes = 2048 bits).
    ///
    /// Equivalent to RDKit's ``RDKFingerprint()``. Compatible with :func:`tanimoto`.
    fn path_fp(&self) -> Vec<u8> {
        bitvec2048_to_bytes(&chematic_fp::rdkit_path_fp(&self.inner))
    }

    /// RDKit-style path fingerprint as a dense NumPy bit vector.
    fn path_fp_numpy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u8>> {
        let packed = self.path_fp();
        packed_fingerprint_to_numpy(py, &packed, 2048)
    }

    /// Topological path fingerprint as bytes (256 bytes = 2048 bits).
    fn topo_path_fp(&self) -> Vec<u8> {
        bitvec2048_to_bytes(&chematic_fp::topo_path(
            &self.inner,
            &chematic_fp::TopoPathConfig::default(),
        ))
    }

    /// Topological path fingerprint as a dense NumPy bit vector.
    fn topo_path_fp_numpy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u8>> {
        let packed = self.topo_path_fp();
        packed_fingerprint_to_numpy(py, &packed, 2048)
    }

    /// Avalon-style structural fingerprint as bytes (256 bytes = 2048 bits).
    ///
    /// A broad mix of atom, bond, ring, and path features, loosely modelled
    /// on RDKit's Avalon fingerprint (``rdkit.Avalon.pyAvalonTools.GetAvalonFP``).
    /// Bit positions are not RDKit-identical (see :mod:`chematic.rdkit_compat`
    /// notes on Morgan fingerprints for the same caveat); :meth:`rdkit_avalon_fp`
    /// is the RDKit-identical fingerprint.
    fn avalon_fp(&self) -> Vec<u8> {
        bitvec2048_to_bytes(&chematic_fp::avalon_fp(&self.inner))
    }

    /// Avalon-style fingerprint as a dense NumPy bit vector.
    fn avalon_fp_numpy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u8>> {
        let packed = self.avalon_fp();
        packed_fingerprint_to_numpy(py, &packed, 2048)
    }

    /// RDKit's Avalon fingerprint as bytes (``n_bits / 8`` bytes, bit ``i`` at
    /// byte ``i // 8``, mask ``1 << (i % 8)``).
    ///
    /// Bit-identical to ``rdkit.Avalon.pyAvalonTools.GetAvalonFP(mol,
    /// nBits=n_bits)`` (default ``bitFlags``, ``isQuery=False``) for the RDKit
    /// molecule ``Chem.MolFromSmiles`` builds from the SMILES this molecule was
    /// read from: a port of the Avalon toolkit's fingerprint code (version
    /// 2.0.5-pre.3, the one RDKit 2026.03 builds) applied to the connection
    /// table RDKit's ``MolToMolBlock`` writes.
    ///
    /// The toolkit breaks ring-perception ties with the C library's
    /// ``rand()``, so RDKit gives different bits on Linux, macOS and Windows
    /// for a few large fused ring systems (fullerene adducts). ``rand``
    /// selects which RDKit build to match: ``"native"`` (default, an RDKit
    /// wheel for this platform), ``"glibc"`` (Linux), ``"apple"`` (macOS) or
    /// ``"msvc"`` (Windows).
    ///
    /// Raises ``ValueError`` for molecules RDKit would reject or that the RDKit
    /// model does not cover.
    #[pyo3(signature = (n_bits = 2048, rand = "native"))]
    fn rdkit_avalon_fp(&self, n_bits: usize, rand: &str) -> PyResult<Vec<u8>> {
        let kind = match rand {
            "native" => chematic_fp::AvalonRand::native(),
            "glibc" => chematic_fp::AvalonRand::Glibc,
            "apple" => chematic_fp::AvalonRand::Apple,
            "msvc" => chematic_fp::AvalonRand::Msvc,
            other => {
                return Err(PyValueError::new_err(format!(
                    "rand must be 'native', 'glibc', 'apple' or 'msvc', not {other:?}"
                )));
            }
        };
        chematic_fp::rdkit_avalon_fp_with_rand(&self.inner, n_bits, kind)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// RDKit-compatible Avalon fingerprint as a dense NumPy bit vector.
    #[pyo3(signature = (n_bits = 2048, rand = "native"))]
    fn rdkit_avalon_fp_numpy<'py>(
        &self,
        py: Python<'py>,
        n_bits: usize,
        rand: &str,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        if n_bits == 0 || !n_bits.is_multiple_of(8) {
            return Err(PyValueError::new_err(
                "n_bits must be a positive multiple of 8",
            ));
        }
        let packed = self.rdkit_avalon_fp(n_bits, rand)?;
        Ok(packed_fingerprint_to_numpy(py, &packed, n_bits))
    }

    /// 3D pharmacophore fingerprint as bytes (256 bytes = 2048 bits).
    ///
    /// Requires 3D coordinates. Complements the 2D version from :meth:`pharmacophore_fp`.
    ///
    /// ``coords``: ``[[x,y,z], ...]`` (Å), one per heavy atom.
    ///
    /// ``version`` selects the bit layout as in :meth:`pharmacophore_fp`
    /// (2 = all 21 feature pairs in 0.5 Å bins; 1 = chematic 1.2.12 layout).
    #[pyo3(signature = (coords, version = 2))]
    fn pharmacophore_fp_3d(&self, coords: Vec<[f64; 3]>, version: u32) -> PyResult<Vec<u8>> {
        let version = pharmacophore_version(version)?;
        let c3d = checked_coords3d(&self.inner, &coords)?;
        Ok(bitvec2048_to_bytes(
            &chematic_3d::pharmacophore_fp_3d_with_version(&self.inner, &c3d, version),
        ))
    }

    /// Three-dimensional pharmacophore fingerprint as a dense NumPy bit vector.
    #[pyo3(signature = (coords, version = 2))]
    fn pharmacophore_fp_3d_numpy<'py>(
        &self,
        py: Python<'py>,
        coords: Vec<[f64; 3]>,
        version: u32,
    ) -> PyResult<Bound<'py, PyArray1<u8>>> {
        let packed = self.pharmacophore_fp_3d(coords, version)?;
        Ok(packed_fingerprint_to_numpy(py, &packed, 2048))
    }

    /// Reaction fingerprint — ``(reactant_fp, product_fp, formed_fp, broken_fp,
    /// combined_fp)`` as bytes.
    ///
    /// Each component is 256 bytes (2048 bits). The combined FP captures the full
    /// transformation and is suitable for reaction similarity search.
    ///
    /// Args:
    ///     reaction_smiles: Reaction SMILES string ``"R>>P"`` or ``"R>A>P"``.
    ///
    ///     rfp = chematic.from_smiles("CCO").reaction_fp("CC(=O)Cl.[NH3]>>CC(=O)N.HCl")
    fn reaction_fp<'py>(
        &self,
        py: Python<'py>,
        reaction_smiles: &str,
    ) -> PyResult<Bound<'py, PyDict>> {
        let rxn = chematic_rxn::parse_reaction(reaction_smiles)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let rfp = chematic_fp::reaction_fp(&rxn);
        let d = PyDict::new(py);
        d.set_item("reactant_fp", bitvec2048_to_bytes(&rfp.reactant_fp))?;
        d.set_item("product_fp", bitvec2048_to_bytes(&rfp.product_fp))?;
        d.set_item("formed_fp", bitvec2048_to_bytes(&rfp.formed_fp))?;
        d.set_item("broken_fp", bitvec2048_to_bytes(&rfp.broken_fp))?;
        d.set_item("combined_fp", bitvec2048_to_bytes(&rfp.combined_fp))?;
        Ok(d)
    }

    // -----------------------------------------------------------------------
    // Sprint 5: standardization steps, ADMET, SASA, FP, topology
    // -----------------------------------------------------------------------

    /// Normalize functional groups (nitro, azide, diazo, sulfoxide, etc.).
    ///
    /// Converts charge-separated forms like ``[N+](=O)[O-]`` → ``N(=O)=O``.
    /// Returns a new :class:`Mol` with normalized groups.
    fn normalize_groups(&self) -> Mol {
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(chematic_chem::normalize_groups(&self.inner)),
            props: Default::default(),
        }
    }

    /// Keep the largest organic fragment; remove inorganic counterions.
    ///
    /// Useful after salt removal when the largest fragment is the drug molecule.
    fn prefer_organic(&self) -> Mol {
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(chematic_chem::prefer_organic(&self.inner)),
            props: Default::default(),
        }
    }

    /// Re-apply ionization rules based on pKa.
    ///
    /// Transfers protons to maximize negative charge on the strongest acids.
    fn reionize(&self) -> Mol {
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(chematic_chem::reionize(&self.inner)),
            props: Default::default(),
        }
    }

    /// Remove all formal charges (set every atom to neutral).
    fn uncharge(&self) -> Mol {
        Mol {
            num_rings_cache: Default::default(),
            inner: Arc::new(chematic_chem::uncharge(&self.inner)),
            props: Default::default(),
        }
    }

    /// Predicted hepatic clearance class: ``"Low"``, ``"Medium"``, or ``"High"``.
    #[getter]
    fn clearance_class(&self) -> String {
        match chematic_chem::clearance_class(&self.inner) {
            chematic_chem::ClearanceClass::Low => "Low".to_string(),
            chematic_chem::ClearanceClass::Medium => "Medium".to_string(),
            chematic_chem::ClearanceClass::High => "High".to_string(),
        }
    }

    /// SASA (Å²) with a custom probe radius (default 1.4 Å = water probe).
    ///
    /// ``coords``: ``[[x,y,z], ...]`` (Å), one per heavy atom.
    #[pyo3(signature = (coords, probe_radius = 1.4))]
    fn sasa_with_probe(&self, coords: Vec<[f64; 3]>, probe_radius: f64) -> PyResult<f64> {
        let c3d = checked_coords3d(&self.inner, &coords)?;
        Ok(chematic_3d::calc_mol_sasa_with_probe(
            &self.inner,
            &c3d,
            probe_radius,
        ))
    }

    /// Per-atom Solvent-Accessible Surface Area (Å²) from explicit 3D coordinates.
    ///
    /// Uses the Shrake-Rupley algorithm (probe 1.4 Å, 100 sphere points/atom).
    /// Unlike :meth:`sasa_per_atom` (which generates DG coords internally), this method
    /// accepts coordinates from :meth:`generate_3d`, :meth:`minimize_mmff94`, etc.
    ///
    ///     coords = mol.generate_3d()
    ///     per_atom = mol.sasa_per_atom_3d(coords)
    ///     for i, sa in enumerate(per_atom):
    ///         print(f"atom {i}: {sa:.2f} Å²")
    fn sasa_per_atom_3d(
        &self,
        #[pyo3(from_py_with = extract_coordinate_rows)] coords: Vec<[f64; 3]>,
    ) -> PyResult<Vec<f64>> {
        validate_coordinate_rows(&self.inner, &coords)?;
        Ok(chematic_3d::sasa::sasa_per_atom_arrays(
            &self.inner,
            &coords,
            1.4,
            100,
        ))
    }

    /// Per-element SASA breakdown — dict mapping element symbol to SASA (Å²).
    ///
    /// ``coords``: ``[[x,y,z], ...]`` (Å), one per heavy atom.
    fn sasa_per_element<'py>(
        &self,
        py: Python<'py>,
        coords: Vec<[f64; 3]>,
    ) -> PyResult<Bound<'py, PyDict>> {
        use chematic_core::Element;
        let c3d = checked_coords3d(&self.inner, &coords)?;
        let per_elem = chematic_3d::sasa_per_element(&self.inner, &c3d);
        let d = PyDict::new(py);
        for (idx, val) in per_elem.by_element.iter().enumerate() {
            if *val > 0.0 {
                let sym = Element::from_atomic_number(idx as u8)
                    .map(|e| e.symbol().to_string())
                    .unwrap_or_else(|| idx.to_string());
                d.set_item(sym, val)?;
            }
        }
        Ok(d)
    }

    /// FCFP6 (Functional-Class ECFP6) fingerprint as bytes (256 bytes = 2048 bits).
    fn fcfp6(&self) -> Vec<u8> {
        bitvec2048_to_bytes(&chematic_fp::fcfp6(&self.inner))
    }

    /// FCFP6 fingerprint as a dense NumPy bit vector.
    fn fcfp6_numpy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u8>> {
        let packed = self.fcfp6();
        packed_fingerprint_to_numpy(py, &packed, 2048)
    }

    /// Pattern fingerprint as bytes (256 bytes = 2048 bits).
    ///
    /// SMARTS-pattern-based structural fingerprint. Compatible with :func:`tanimoto`.
    fn pattern_fp(&self) -> Vec<u8> {
        bitvec2048_to_bytes(&chematic_fp::pattern_fp(&self.inner))
    }

    /// Native pattern fingerprint as a dense NumPy bit vector.
    fn pattern_fp_numpy<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u8>> {
        let packed = self.pattern_fp();
        packed_fingerprint_to_numpy(py, &packed, 2048)
    }

    /// Randić connectivity index — measures molecular branching.
    #[getter]
    fn randic_index(&self) -> f64 {
        chematic_chem::randic_index(&self.inner)
    }
}

fn pharmacophore_version(version: u32) -> PyResult<chematic_fp::PharmacophoreFpVersion> {
    chematic_fp::PharmacophoreFpVersion::from_number(version).ok_or_else(|| {
        PyValueError::new_err(format!(
            "unsupported pharmacophore fingerprint version {version} (expected 1 or 2)"
        ))
    })
}

fn rdkit_mhfp_options(
    radius: u32,
    rings: bool,
    isomeric: bool,
    kekulize: bool,
    min_radius: u32,
    normalize_hydrogens: bool,
) -> chematic_fp::RdkitMhfpOptions {
    chematic_fp::RdkitMhfpOptions {
        shingling: chematic_fp::RdkitMhfpShinglingParams {
            radius,
            rings,
            isomeric,
            kekulize,
            min_radius,
        },
        normalize_hydrogens,
    }
}
