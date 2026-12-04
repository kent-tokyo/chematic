# Aromatic SDF to PDB CONECT

The published chematic 1.2.13 wheel writes aromatic bonds as single PDB CONECT bonds. For example, an aromatic-bond-type V2000 benzene is read back by RDKit as cyclohexane. The candidate Kekulizes aromatic bonds and writes repeated CONECT partners for double bonds. Unkekulizable input returns an error instead of silently becoming all single bonds.

On macOS 27.0.1 arm64 and CPython 3.12.13 we sampled 500 SMILES from the pinned 10k corpus with `random.Random(7)`, using RDKit 2026.9.3 to generate 2D V2000 SDF with `kekulize=False`. Six inputs were invalid or disconnected and 72 had no aromatic bonds. A further 31 generated SDF records could not be sanitized when read back by RDKit; these are excluded, rather than attributing an input-stage loss to PDB output. In two of the 391 remaining cases, RDKit read back the generated aromatic SDF as a different non-stereo structure from the original SMILES. The reference for the comparison is therefore the **read-back SDF**, not the original SMILES. Both are in the [per-case data](2026-12-04-hub-pdb-aromatic/cases.json).

Each wheel converted the same 391 records to PDB. RDKit read the PDB without proximity bonding, so connectivity and bond order come from CONECT. We removed stereo labels and compared canonical isomeric SMILES, which retains isotope and charge distinctions. Both wheels returned output for all 391; RDKit sanitized all outputs. The published wheel matched the source on 1/391 and the candidate on 390/391. The remaining candidate mismatch is a cyclic iodine whose source `[I]` is read from PDB as `[IH]`. This comparison does not establish stereo, S-group, isotope-field or dative-bond retention, or behavior on other inputs. The source generation itself is not lossless, as the excluded and changed-source counts show.

Wheel SHA-256: published chematic `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`; local candidate `52ebf9be451dd26e9cd6a33e9b0a6b2e0db2a8bf6584639d4f417bd06694e22b`; published RDKit `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The candidate is a local source wheel reporting 1.2.13, not the published artifact. Reproduce with extracted wheel directories and NumPy available to the interpreter:

```sh
python scripts/benchmarks/pdb_aromatic_wheel_differential.py --rdkit /path/to/rdkit-site \
  --arm published=/path/to/published-site --arm candidate=/path/to/candidate-site --output cases.json
```
