# XSF and AXSF 3D datagrids

`chematic_mol::xsf_grid::extract_xsf_grids` extracts standard
`BEGIN_BLOCK_DATAGRID_3D` blocks from an already parsed `XsfRecord`. It retains
the block and grid labels separately. The original record retains structures,
animation and opaque blocks; extracted grids do not imply an animation frame.

XSF stores grid values with x varying fastest. The resulting `VolumetricGrid`
uses third-axis-fastest storage. The origin and spanning vectors are in Å;
the grid's per-step vectors are each spanning vector divided by `(size - 1)`.
Each dimension must contain at least two samples. Grids within one block must
share shape and geometry. Grid count, per-grid samples and total samples are
bounded; malformed, non-finite or excess values are rejected. Unsupported block
variants and 2D or band grids are not interpreted. The existing XSF parser
materializes the input and preserved blocks before extraction.

`VolumetricGrid.from_xsf(text, grid_index=0)` in Python and
`xsf_grid_json(text, grid_index)` in WASM select a zero-based grid. These
views omit the XSF labels, atoms and animation metadata. No unit or physical
meaning is assigned to scalar values. The geometry and data ordering follow
the [XCrySDen XSF specification](https://web.mit.edu/xcrysden_v1.5.60/www/XCRYSDEN/doc/XSF.html).
