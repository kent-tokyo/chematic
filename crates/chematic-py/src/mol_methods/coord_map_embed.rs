//! RDKit ``coordMap`` embedding and ``AllChem.ConstrainedEmbed``.

use super::identity_helpers::*;
use super::*;
use std::collections::BTreeMap;

fn coord_map_entries(coord_map: BTreeMap<i64, [f64; 3]>) -> PyResult<Vec<(usize, [f64; 3])>> {
    coord_map
        .into_iter()
        .map(|(atom, point)| {
            usize::try_from(atom)
                .map(|atom| (atom, point))
                .map_err(|_| PyValueError::new_err("coordMap atom index is out of range"))
        })
        .collect()
}

fn options(
    random_seed: i32,
    max_iterations: u32,
    enforce_chirality: bool,
    ignore_smoothing_failures: bool,
) -> PyResult<chematic_3d::rdkit_embed::RdkitEmbedOptions> {
    rdkit_embed_options(
        random_seed,
        max_iterations,
        true,
        true,
        2,
        false,
        true,
        true,
        enforce_chirality,
        ignore_smoothing_failures,
    )
}

#[pymethods]
impl Mol {
    /// ETKDGv3 coordinates with some atoms held at given relative positions:
    /// RDKit's ``AllChem.EmbedMolecule(mh, coordMap=..., randomSeed=...)``.
    ///
    /// ``coord_map`` maps atom index to ``(x, y, z)``. Every pair of mapped
    /// atoms keeps its distance from the map (bounds fixed before triangle
    /// smoothing, 0.05 Å tolerance); mapped atoms skip RDKit's tetrahedral
    /// and E/Z checks and get no torsion-preference term among themselves.
    /// As in RDKit the result is not moved onto the map; use
    /// :meth:`rdkit_constrained_embed` for that. Raises ``RuntimeError`` when
    /// embedding fails and ``ValueError`` for an out-of-range index, a
    /// non-finite position or a molecule with several fragments (RDKit only
    /// warns and ignores the map there).
    #[pyo3(signature = (coord_map, *, random_seed = 42, max_iterations = 0,
                        enforce_chirality = true, ignore_smoothing_failures = false))]
    fn rdkit_embed_with_coord_map(
        &self,
        py: Python<'_>,
        coord_map: BTreeMap<i64, [f64; 3]>,
        random_seed: i32,
        max_iterations: u32,
        enforce_chirality: bool,
        ignore_smoothing_failures: bool,
    ) -> PyResult<Vec<[f64; 3]>> {
        let map = coord_map_entries(coord_map)?;
        let o = options(
            random_seed,
            max_iterations,
            enforce_chirality,
            ignore_smoothing_failures,
        )?;
        let mol = self.inner.clone();
        py.detach(move || {
            chematic_3d::rdkit_embed::rdkit_embed_molecule_with_coord_map(&mol, &o, &map)
        })
        .map_err(map_rdkit_embed_error)
    }

    /// ``AllChem.EmbedMultipleConfs(mh, num_confs, coordMap=..., randomSeed=...)``
    /// with ETKDGv3 defaults: the ensemble version of
    /// :meth:`rdkit_embed_with_coord_map`. Failed attempts are omitted, as in
    /// :meth:`rdkit_embed_multiple_confs`.
    #[pyo3(signature = (num_confs, coord_map, *, random_seed = 42, max_iterations = 0,
                        enforce_chirality = true, ignore_smoothing_failures = false))]
    #[allow(clippy::too_many_arguments)]
    fn rdkit_embed_multiple_confs_with_coord_map(
        &self,
        py: Python<'_>,
        num_confs: usize,
        coord_map: BTreeMap<i64, [f64; 3]>,
        random_seed: i32,
        max_iterations: u32,
        enforce_chirality: bool,
        ignore_smoothing_failures: bool,
    ) -> PyResult<Vec<Vec<[f64; 3]>>> {
        let map = coord_map_entries(coord_map)?;
        let o = options(
            random_seed,
            max_iterations,
            enforce_chirality,
            ignore_smoothing_failures,
        )?;
        let mol = self.inner.clone();
        py.detach(move || {
            chematic_3d::rdkit_embed::rdkit_embed_multiple_confs_with_coord_map(
                &mol, num_confs, &o, &map,
            )
        })
        .map_err(map_rdkit_embed_error)
    }

    /// RDKit's ``AllChem.ConstrainedEmbed``: embed with ``coord_map`` (atom
    /// index to target ``(x, y, z)``, e.g. a core's coordinates at its
    /// substructure match), superimpose the mapped atoms on their targets,
    /// clean up with UFF and superimpose again. Returns ``(coords, rms)``,
    /// where ``rms`` is RDKit's ``EmbedRMS`` property.
    ///
    /// With ``use_tethers=True`` (RDKit's default) each mapped atom is pulled
    /// to its target by a k = 100 tether; otherwise mapped pairs are held at
    /// their distances. ``random_seed`` defaults to RDKit's 2342.
    /// Raises ``ValueError`` if any atom lacks UFF parameters, rather than
    /// minimizing a partial force field.
    #[pyo3(signature = (coord_map, *, use_tethers = true, random_seed = 2342,
                        max_iterations = 0))]
    fn rdkit_constrained_embed(
        &self,
        py: Python<'_>,
        coord_map: BTreeMap<i64, [f64; 3]>,
        use_tethers: bool,
        random_seed: i32,
        max_iterations: u32,
    ) -> PyResult<(Vec<[f64; 3]>, f64)> {
        let map = coord_map_entries(coord_map)?;
        let o = options(random_seed, max_iterations, true, false)?;
        let mol = self.inner.clone();
        py.detach(move || {
            chematic_3d::rdkit_embed::rdkit_constrained_embed(&mol, &o, &map, use_tethers)
        })
        .map(|out| (out.coords, out.rms))
        .map_err(map_rdkit_embed_error)
    }
}
