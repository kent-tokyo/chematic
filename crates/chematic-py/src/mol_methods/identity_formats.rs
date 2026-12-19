use super::*;

#[pymethods]
impl Mol {
    /// Serialize to Tripos MOL2 format string.
    ///
    /// Example::
    ///
    ///     mol = chematic.from_smiles("CCO")
    ///     with open("ethanol.mol2", "w") as f:
    ///         f.write(mol.to_mol2())
    /// Set `atom_bond_adjacent=True` for ATOM → BOND → UNITY output. Some
    /// readers (including Open Babel 3.2.1) ignore UNITY charges in this order.
    #[pyo3(signature = (*, atom_bond_adjacent=false))]
    fn to_mol2(&self, atom_bond_adjacent: bool) -> String {
        let order = if atom_bond_adjacent {
            chematic_mol::Mol2SectionOrder::AtomBondAdjacent
        } else {
            chematic_mol::Mol2SectionOrder::default()
        };
        chematic_mol::write_mol2_with_section_order(&self.inner, &[], order)
    }

    /// Serialize to MDL MOL V2000 format with 2D coordinates (Å).
    ///
    /// Equivalent to RDKit's ``Chem.MolToMolBlock(mol)``: every molecule is
    /// written on a 2D layout, with stereo drawn as wedges and E/Z geometry.
    /// Use :meth:`to_mol2` for Tripos format, :meth:`to_pdb` for PDB with 3D coords.
    ///
    ///     block = mol.to_mol_block()
    ///     with open("molecule.mol", "w") as f:
    ///         f.write(block)
    ///
    /// A block that loses stereo (a centre left unwedged, an E/Z bond written
    /// "either") is still returned, with a :class:`StereoLossWarning` naming
    /// what is lost; ``strict=True`` raises ``ValueError`` instead.
    /// :meth:`to_mol_block_with_report` returns the block with the list and
    /// does not warn.
    #[pyo3(signature = (strict = false))]
    fn to_mol_block(&self, py: Python<'_>, strict: bool) -> PyResult<String> {
        // Laid out like RDKit's MolToMolBlock (and the WASM binding): the
        // stereo depiction, or the plain layout without stereo (this wrote
        // every atom at the origin for a molecule without stereo).
        // Undeclared E/Z double bonds are written "either", so the layout
        // never reads back as a configuration the molecule does not have.
        let (block, loss) =
            chematic_mol::write_laid_out_mol(&self.inner, &chematic_mol::MolMetadata::default());
        strict_mol_block(py, block, &loss, strict)
    }

    /// :meth:`to_mol_block` plus what the block does not carry of the
    /// molecule's stereo: ``(block, report)`` where ``report`` has
    /// ``centres`` (atom indices written without a wedge), ``double_bonds``
    /// (bond indices of declared E/Z written "either"),
    /// ``non_tetrahedral_centres`` (square-planar, trigonal-bipyramidal and
    /// octahedral atoms) and
    /// ``stereo_groups_dropped``. All empty / ``False``: nothing lost.
    ///
    ///     block, report = mol.to_mol_block_with_report()
    ///     if report["centres"]:
    ///         ...
    fn to_mol_block_with_report<'py>(
        &self,
        py: Python<'py>,
    ) -> PyResult<(String, Bound<'py, PyDict>)> {
        // Laid out like RDKit's MolToMolBlock (and the WASM binding): the
        // stereo depiction, or the plain layout without stereo (this wrote
        // every atom at the origin for a molecule without stereo).
        // Undeclared E/Z double bonds are written "either", so the layout
        // never reads back as a configuration the molecule does not have.
        let (block, loss) =
            chematic_mol::write_laid_out_mol(&self.inner, &chematic_mol::MolMetadata::default());
        Ok((block, stereo_loss_dict(py, &loss)?))
    }

    /// Serialize this molecule to MDL MOL V2000 format with 2D layout coordinates.
    ///
    /// Preserves the 2D layout obtained from :func:`from_mol_block_with_coords`.
    /// Each element of ``coords`` is an ``[x, y]`` pair in Å.
    ///
    ///     mol, name, coords_2d = chematic.from_mol_block_with_coords(block)
    ///     new_block = mol.to_mol_block_2d(coords_2d, name=name)
    ///
    /// A block that loses stereo warns with :class:`StereoLossWarning`;
    /// ``strict=True`` raises ``ValueError`` instead (see :meth:`to_mol_block`).
    #[pyo3(signature = (coords, name = None, strict = false))]
    fn to_mol_block_2d(
        &self,
        py: Python<'_>,
        coords: Vec<[f64; 2]>,
        name: Option<&str>,
        strict: bool,
    ) -> PyResult<String> {
        let metadata = chematic_mol::MolMetadata {
            name: name.unwrap_or("").to_string(),
            comment: String::new(),
            ..Default::default()
        };
        let coords_2d: Vec<(f64, f64)> = coords.iter().map(|c| (c[0], c[1])).collect();
        let (block, loss) =
            chematic_mol::write_mol_with_stereo_report(&self.inner, &metadata, &coords_2d);
        strict_mol_block(py, block, &loss, strict)
    }

    /// Serialize this molecule to MDL MOL V3000 format with 2D layout coordinates.
    ///
    /// V3000 supports >999 atoms and extended atom/bond features.
    /// Accepts the same ``[[x, y], ...]`` coordinate format as :meth:`to_mol_block_2d`.
    /// Pass an empty list to write zero coordinates.
    ///
    /// Equivalent to RDKit ``Chem.MolToV3KMolBlock(mol)``.
    ///
    ///     block = mol.to_mol_v3000(coords_2d, name="my_mol")
    ///
    /// A block that loses stereo warns with :class:`StereoLossWarning`;
    /// ``strict=True`` raises ``ValueError`` instead (see :meth:`to_mol_block`).
    #[pyo3(signature = (coords, name = None, strict = false))]
    fn to_mol_v3000(
        &self,
        py: Python<'_>,
        coords: Vec<[f64; 2]>,
        name: Option<&str>,
        strict: bool,
    ) -> PyResult<String> {
        let metadata = chematic_mol::MolMetadata {
            name: name.unwrap_or("").to_string(),
            comment: String::new(),
            ..Default::default()
        };
        let coords_2d: Vec<(f64, f64)> = coords.iter().map(|c| (c[0], c[1])).collect();
        let (block, loss) =
            chematic_mol::write_mol_v3000_with_stereo_report(&self.inner, &metadata, &coords_2d);
        strict_mol_block(py, block, &loss, strict)
    }

    /// Serialize this molecule to Chemical Markup Language (CML) XML.
    ///
    /// ``coords``: optional list of ``[x, y]`` pairs (Å) — one per heavy atom.
    /// If omitted or ``None``, no coordinate attributes are written.
    ///
    /// Equivalent to RDKit ``Chem.MolToCMLBlock(mol)``.
    ///
    ///     cml = mol.to_cml()
    ///     cml_with_layout = mol.to_cml(coords_2d)
    #[pyo3(signature = (coords = None))]
    fn to_cml(&self, coords: Option<Vec<[f64; 2]>>) -> String {
        let coords_2d: Option<Vec<(f64, f64)>> =
            coords.map(|c| c.iter().map(|xy| (xy[0], xy[1])).collect());
        chematic_mol::write_cml(&self.inner, coords_2d.as_deref())
    }

    /// Serialize this molecule to ChemAxon Marvin (MRV) XML.
    ///
    /// ``kekulize=True`` (RDKit's own default) writes alternating
    /// single/double bonds for aromatic rings instead of an aromatic bond
    /// order token; re-reading that output back does not restore the
    /// aromatic flag (a different, chemically-equivalent representation --
    /// re-perceive aromaticity if the flag itself must survive a round
    /// trip). Only single/double/triple/aromatic bonds are supported;
    /// any other bond order raises ``ValueError``.
    ///
    /// Equivalent to RDKit ``Chem.MolToMrvBlock(mol)``.
    ///
    ///     mrv = mol.to_mrv_block()
    #[pyo3(signature = (kekulize = true, include_stereo = true))]
    fn to_mrv_block(&self, kekulize: bool, include_stereo: bool) -> PyResult<String> {
        let record = chematic_mol::MoleculeRecord::new((*self.inner).clone());
        let options = chematic_mol::MrvWriteOptions {
            precision: 4,
            kekulize,
            include_stereo,
        };
        chematic_mol::write_mrv(&record, &options).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Serialize this molecule to MRV XML, preserving 2D/3D layout coordinates.
    ///
    /// Pass an empty list for either ``coords_2d``/``coords_3d`` to omit
    /// that dimensionality. Use with :func:`from_mrv_block_with_coords` for
    /// a coordinate-preserving round trip.
    ///
    ///     mol, coords_2d, coords_3d = chematic.from_mrv_block_with_coords(block)
    ///     new_block = mol.to_mrv_block_with_coords(coords_2d, coords_3d)
    #[pyo3(signature = (coords_2d, coords_3d, kekulize = true, include_stereo = true))]
    fn to_mrv_block_with_coords(
        &self,
        coords_2d: Vec<[f64; 2]>,
        coords_3d: Vec<[f64; 3]>,
        kekulize: bool,
        include_stereo: bool,
    ) -> PyResult<String> {
        let mut record = chematic_mol::MoleculeRecord::new((*self.inner).clone());
        if !coords_2d.is_empty() {
            record.coordinates_2d = Some(coords_2d);
        }
        if !coords_3d.is_empty() {
            record.coordinates_3d = Some(coords_3d);
        }
        let options = chematic_mol::MrvWriteOptions {
            precision: 4,
            kekulize,
            include_stereo,
        };
        chematic_mol::write_mrv(&record, &options).map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Serialize this molecule to ChemDraw XML (CDXML).
    ///
    /// ``coords``: optional list of ``[x, y]`` pairs — one per heavy atom,
    /// in ChemDraw's Y-down convention. If omitted, atoms are written at
    /// ``(0, 0)``.
    ///
    /// ``preserve_wedges`` retains existing directional bonds instead of
    /// selecting new ones. Use it only with their original 2D coordinates,
    /// converted to CDXML's Y-down units; this does not validate the marks.
    ///
    /// Targets self-round-trip correctness (``chematic.from_cdxml`` can read
    /// what this writes), not full ChemDraw-application compatibility.
    ///
    ///     cdxml = mol.to_cdxml()
    ///     cdxml_with_layout = mol.to_cdxml(coords_2d)
    #[pyo3(signature = (coords = None, *, preserve_wedges = false))]
    fn to_cdxml(&self, coords: Option<Vec<[f64; 2]>>, preserve_wedges: bool) -> PyResult<String> {
        let coords_2d: Vec<(f64, f64)> = coords
            .unwrap_or_default()
            .iter()
            .map(|xy| (xy[0], xy[1]))
            .collect();
        if preserve_wedges {
            if coords_2d.len() != self.inner.atom_count()
                || coords_2d
                    .iter()
                    .any(|(x, y)| !x.is_finite() || !y.is_finite())
            {
                return Err(PyValueError::new_err(
                    "preserving wedges requires finite coordinates for every atom",
                ));
            }
            Ok(chematic_mol::cdxml::write_cdxml_with_source_wedges(
                &self.inner,
                &coords_2d,
            ))
        } else {
            Ok(chematic_mol::write_cdxml(&self.inner, &coords_2d))
        }
    }

    /// Write this molecule to AutoDock PDBQT format.
    ///
    /// Args:
    ///     coords: list of ``(x, y, z)`` tuples (Å), one per atom of this
    ///             molecule. Pass ``[]`` to write zero coordinates.
    ///     charges: list of partial charges (float), one per atom. Pass
    ///              ``[]`` to write zeros. For docking, call this on the
    ///              explicit-hydrogen molecule (``rdkit_add_hydrogens()``)
    ///              with its :meth:`gasteiger_charges`, so polar hydrogens
    ///              are written as ``HD`` donors.
    ///     name: ligand name embedded in the REMARK header (e.g. ``"LIG"``).
    ///
    /// Returns:
    ///     str: PDBQT-format string (rigid body, no torsion tree).
    ///
    /// Example::
    ///
    ///     mol = chematic.from_smiles("CCO")
    ///     pdbqt = mol.to_pdbqt([], [], "ETH")
    ///     with open("ethanol.pdbqt", "w") as f:
    ///         f.write(pdbqt)
    fn to_pdbqt(&self, coords: Vec<(f64, f64, f64)>, charges: Vec<f64>, name: &str) -> String {
        chematic_mol::write_pdbqt(&self.inner, &coords, &charges, name)
    }
}
