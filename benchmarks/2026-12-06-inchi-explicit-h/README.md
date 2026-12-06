# Explicit hydrogen parsing in InChI comparisons

Several residual rows in the exposed 4,072-input InChI stress comparison use
SMILES such as `[H]=C(O)C`. On RDKit 2026.09.3, `MolFromSmiles` with its
standard `removeHs=True` parses this input as the graph `CCO`, while
`removeHs=False` rejects it for hypervalent hydrogen. The standard InChI
reported for that input is therefore the InChI of the hydrogen-removed graph.
An ordinary single-bonded explicit hydrogen has the same InChI in either
mode; isotope-labelled `[2H]=C(O)C` is rejected in both modes.

This is an input-model difference to account for when attributing the observed
InChI residuals. It does not by itself establish that either graph's InChI
writer is wrong or justify changing how existing molecules are represented.
`compare.py` reproduces the four targeted examples with RDKit 2026.09.3.
The release wheel SHA-256 used was
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
