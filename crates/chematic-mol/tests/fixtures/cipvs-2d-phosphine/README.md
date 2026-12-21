# Phosphine wedge fixtures

The `VS138` original and permuted V2000, V3000 and CDXML files are generated
from the pinned CIP Validation Suite inputs by the toolkit-free referee. Its
source hashes are listed in `validation/results/2026-12-21-coupled-stereo/`.
The mirrored V2000 files negate x coordinates while preserving wedge codes,
so their expected phosphorus configuration is the enantiomer.

The methyl-fluorochloro and methyl-fluorobromo pairs are independent small
structures drawn with RDKit 2025.09.3 from the corresponding `C[P@](F)Cl`,
`C[P@@](F)Cl`, `C[P@](F)Br` and `C[P@@](F)Br` SMILES. The toolkit-free
referee graded each 2D MOL against its source SMILES before these fixtures
were used. They test two simple ligand combinations, not broad experimental
validation of all trivalent phosphorus chemistry.

The `pubchem-565349` files are generated from source line 565349 of the
previously used PubChem corpus, in two atom orders and their reflected forms.
The toolkit-free referee compared the drawings with the source SMILES. The
`symmetric-ring-wedge` fixture checks that equivalent ring arms do not acquire
phosphorus stereo. These are development fixtures, not a holdout set.
