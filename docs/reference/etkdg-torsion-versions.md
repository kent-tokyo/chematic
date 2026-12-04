# Experimental torsion parameter versions

`RdkitEmbedOptions::et_version` selects experimental torsion parameters for the RDKit-compatible embedding APIs. chematic implements versions 1 and 2. Version 4 uses a different Gaussian torsion representation in RDKit and is not implemented here. Embedding APIs reject every version other than 1 or 2 with `RdkitEmbedError::Unsupported`, including when torsion preferences are disabled; the Python binding also validates this option. Requesting version 4 does not enable RDKit's ETKDGv4.

In chematic 1.2.13, Rust embedding silently used table 2 for any value other than 1. If a saved workflow used an unsupported value, explicitly select 2 only when reproducing that earlier behavior is intended. It is not equivalent to running the originally requested version.

The existing low-level `rdkit_embed::etk::get_experimental_torsions` helper retains the historical fallback for API compatibility. New Rust callers should use `try_get_experimental_torsions`, which returns `UnsupportedTorsionVersion` for unsupported versions. This checked helper does not implement version 4.
