# Bridgehead nitrogen 3D fixtures

These fixtures derive from CIP Validation Suite VS132, using the same pinned
source as `validation/results/2026-12-21-coupled-stereo/README.md`. The
original and atom-permuted V2000 structures were converted to V3000 with the
toolkit-free isomer referee. The mirrored V2000 structures have their x
coordinates negated and their expected stereochemistry inverted. They exercise
one development molecule, not an independent holdout.

The `heterocycle-*` files exercise a different scaffold from the project's
published-wheel chemistry-gate record. They were generated with RDKit
2025.09.3 from `Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21`,
using `AddHs`, `EmbedMolecule(randomSeed=42)`, `RemoveHs`, and
`MolToMolBlock(includeStereo=False)`, followed by reading and writing the block
again with RDKit; this removes a nitrogen bond direction retained by the first
writer call. The two atom orders rotate indices by zero and seven; mirrored
files negate x. The toolkit-free referee independently graded the resulting
coordinates. Its nitrogen assignment differs from the original input SMILES,
so the fixture tests the generated geometry and must not be treated as evidence
that embedding retained the input nitrogen stereo. For the rewritten blocks,
the baseline loses nitrogen stereo and the candidate recovers it.
