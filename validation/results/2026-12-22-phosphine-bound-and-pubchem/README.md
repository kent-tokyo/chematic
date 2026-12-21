# Phosphine wedge follow-up

The probe selects the 16 `[P@`-containing SMILES in a previously used PubChem
benchmark corpus (SHA-256 `c2ef7a75450129fb2620d1764a6e4c10c098dc3979aa13ce9274a02e565c124a`).
RDKit 2025.09.3 generated 2D MOL inputs; a separate referee compared each
input to its source SMILES before testing conversion. Eight drawings were
excluded because the referee did not confirm the generated input.

Of the eight eligible inputs, the v1.3.10 macOS wheel produced three correct
results and five stereo losses. The local candidate produced eight correct
results. This is a small development sample, not an independent holdout or
an estimate of accuracy across phosphorus compounds.

Reproduce with `PYTHONPATH=/path/to/extracted/wheel python3
scripts/validation/isomer_truth/probe_phosphorus_wedges.py /path/to/db.smi
--sha256 c2ef7a75450129fb2620d1764a6e4c10c098dc3979aa13ce9274a02e565c124a`.
The input and exact output classifications are in the adjacent JSON files.

A bounded work budget also rejects a dense synthetic graph without assigning
stereo. A separate regression comparison found unchanged classifications for
552 modeled 3D CIPVS conditions, 168 seven-priority-case conditions and 900
existing PDB development records. These sets were previously used in development.
