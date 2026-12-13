# Exact Rust function-body inventory

This is an initial inventory for the R32 review. The source baseline is
`474c058e61c75c3c4b7878fa79f42b4a6562f39f`. The machine-readable snapshot is
[`validation/exact_rust_duplicate_inventory_474c058e.json`](https://github.com/kent-tokyo/chematic/blob/07a8ec559d1feebea98dd7b01e9be4882d5dc653/validation/exact_rust_duplicate_inventory_474c058e.json).

The scanner visited 1,286 Rust source files and 14,721 lexically identified
functions. At a minimum of five nonblank body lines it found 62 groups with
identical function bodies in different files. A group is a review candidate,
not a count of safe changes or of all duplication in the repository.

Run `python3 scripts/checks/inventory_exact_rust_duplicates.py --output /tmp/duplicates.json`
on a checkout of the baseline commit to reproduce the snapshot. The scanner
uses the existing refactor budget scanner for source discovery and function
boundaries. It preserves interior whitespace, comments and literal bytes when
comparing bodies. It ignores the outer body whitespace, skips inline
`#[cfg(test)] mod tests`, and requires locations in at least two files.

The scan does not compare function signatures, types, call sites, error
contracts, compilation features or performance. It does not normalize names
or formatting, find similar implementations, or cover Python and other
languages. Some test-only functions and generated or compatibility code can
appear. Files outside `crates/*/src` are outside this measurement.

## Initial review of ten groups

Paths are relative to the repository. Each entry describes an investigation,
not an instruction to unify the implementations.

1. `chematic-mol/src/mol3000/writer.rs` and `mol3000/writer_reference.rs`
   contain `append_collections`. The reference writer is test-only and is an
   independent comparison target. Preserve that independence.
2. `chematic-py/src/formats/materials.rs` and
   `chematic-wasm/src/format_io.rs` contain protein projection JSON assembly.
   Review the binding contracts and size limits before extracting it.
3. `cross` appears in 3D, force-field, molecular format, surface and
   trajectory code. PRs #2129 and #2132 address portions of this group.
   Arithmetic order and signed zero require special care.
4. Several `chematic-mol` output readers duplicate `next_line`. Their reader
   limits, EOF behavior and typed errors need comparison. PR #2128 changes
   nearby numeric parsing in several of those files.
5. Multiple format limit defaults contain the same values. The values can
   evolve independently by format, so review their contracts before sharing.
6. Python and WASM batch stream record JSON is duplicated. PR #2133 proposes
   a shared binding representation. Validate published artifact behavior.
7. `chematic-smiles/src/rdkit/mol2_read.rs` and `rdkit/xyz_read.rs` have
   identical `get_line` bodies. Compare seek, EOF and CRLF semantics before
   sharing stream machinery.
8. `chematic-chem/src/smarts_stereo.rs` and
   `chematic-smarts/src/explain/report.rs` contain `json_str`. Verify JSON
   escaping and error behavior across both public outputs.
9. `chematic-chem/src/estate.rs` and `topo_descriptors.rs` contain matching
   traversal bodies. Verify hydrogen filtering and distance conventions before
   considering a shared graph operation.
10. Python and WASM `pipeline_v2.rs` contain matching `snake_case_debug`
    bodies. Compare binding-visible values and resource behavior before moving
    the conversion to a shared layer.

The broader R32 audit remains open until near-duplicates, other languages and
intentional exceptions have been reviewed. No reduction percentage should be
calculated from this exact-match snapshot alone.
