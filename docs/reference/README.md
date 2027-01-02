# Reference documents

This directory contains the detailed API, chemistry, file-format, migration,
and reliability contracts linked from the documentation site.

Start with the site [home page](../index.md), the curated navigation in
`mkdocs.yml`, or these entry points:

- [Choosing chematic](choosing-chematic.md)
- [Compatibility scope](compatibility-scope.md)
- [Validation evidence](validation.md)
- [Crystal, structure and polymer validation](crystal-polymer-validation.md)
- [Benchmark method](benchmark.md)
- [Approximate isotope distributions](isotope-approximation.md)
- [Format capabilities](format-capabilities.md)
- [ASE-style reading and writing](ase-io.md)
- [1H splitting patterns](nmr-splitting.md)
- [GRO trajectory reading and writing](gro-trajectory.md)
- [TRR-specific frames in Python](trr-native.md)
- [Trajectory atom selection](trajectory-atom-selection.md)
- [Trajectory conversion CLI](trajectory-convert.md)

- [Batch conformer generation from the CLI](conformer-batch-cli.md)
- [Which Python 3D method to use](python-3d-methods.md)
- [Errors and limits](error-and-limits.md)
- [Operations shared by all four bindings](binding-operations.md)
- [Stereo that a 2D drawing cannot carry](stereo-drawing-limits.md)

Historical audits live under `docs/archive/`; active plans live under
`docs/plans/`. New reference pages should be linked from an existing entry
point, added to the curated MkDocs navigation, or listed below.

## More reference pages

Pages that no other page links to.

### Fingerprints and datasets

- [Stored fingerprints across releases](fingerprint-compatibility.md)
- [Migrating fingerprint snapshots](fingerprint-snapshot-migration.md)
- [Checked NumPy fingerprint output](numpy-fingerprint-output.md)
- [Custom SMARTS feature patterns](custom-feature-patterns.md)
- [Scaffold-based dataset splitting](scaffold-split.md)
- [Normalize a molecular table](normalize-table.md)

### SDF, MOL and MOL2

- [Python filesystem paths](python-filesystem-paths.md)
- [Python SDF readers for binary streams](python-forward-sdf.md)
- [Per-input gzip selection for SDF](sdf-gzip-input.md)
- [Source-preserving SDF file partitions](sdf-file-partitions.md)
- [Bounded MOL and SDF titles](mol-title-width.md)
- [MOL2 section-order compatibility](mol2-section-order.md)

### PDB, CIF, CML and reactions

- [Typed PDB atom attributes](pdb-atom-records.md)
- [Explicit PDB CONECT graph](pdb-conect-graph.md)
- [Checked CIF-to-XSF geometry output](cif-xsf-output.md)
- [Keep CML source through ordinary conversion](cml-source-retention.md)
- [CJSON to CML with checked graph, geometry and name](cjson-cml-projection.md)
- [Reaction drawings and template-matched layouts](reaction-drawing.md)
- [Checked single-step reaction CDXML output](reaction-cdxml-output.md)

### Calculation inputs and grids

- [Gaussian Cartesian geometry integrity](gjf-cartesian-integrity.md)
- [GAMESS-US explicit internal coordinates](gamess-zmat-output.md)
- [Explicit CUBE dataset selection](cube-dataset-selection.md)
- [XSF and AXSF 3D datagrids](xsf-datagrid.md)
- [DelPhi binary PHI map profile](delphi-phi.md)
- [Checked XBS scene input and output](xbs-output.md)

### Trajectories

- [Reporting TRR fields omitted by common trajectory frames](trajectory-source-loss.md)
- [XTC to Extended XYZ](trajectory-xtc-to-extxyz.md)
- [Checking ambiguous DCD cells](dcd-cell-conventions.md)
- [Reading four-dimensional DCD](dcd-four-dimensional.md)

### 3D geometry and force fields

- [Filling a compact conformer ensemble](compact-conformer-fill.md)
- [Cooperative force-field minimization](cooperative-force-field-minimization.md)
- [Updating a prepared MMFF dielectric constant](mmff-dielectric-updates.md)
- [MMFF with caller-supplied partial charges](mmff-partial-charges.md)
- [UFF optimization report](uff-optimization-report.md)
- [Experimental UFF terminal-angle retry](uff-terminal-angle-rescue.md)
- [Aromatic-ring geometry](aromatic-geometry.md)
- [Typed point alignment](point-alignment.md)
- [Point-charge electrostatic potential](point-charge-potential.md)
- [Spatial selection](spatial-selection.md)
- [Checked SASA with caller-supplied radii](checked-sasa-radii.md)

### Isotopes, stereo and editing

- [Isotope mass catalogue](isotope-catalog.md)
- [Selecting isotope masses for bounded distributions](isotope-mass-source.md)
- [Nuclide mass and lifetime lookup](nuclide-info.md)
- [Evaluated nuclide masses in Python](evaluated-nuclide-mass.md)
- [Full alternatives of relative stereo groups](stereo-group-inversion.md)
- [Reset an editable molecule completely](molecule-clear.md)
- [Semantic model API](semantic-model.md)

### Project records

- [Compatibility dashboard](compatibility-dashboard.md)
- [Release-key custody](release-key-custody.md)
- [AMBER NetCDF trajectory: scope assessment](amber-netcdf-assessment.md)
- [MØD GML reaction rules: adoption assessment](mod-gml-assessment.md)
