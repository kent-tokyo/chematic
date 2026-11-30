# Böttcher molecular complexity

`Mol.bottcher_complexity` (Rust `chematic_chem::bottcher::bottcher_complexity`)
computes the additive complexity score `C_m` of Böttcher, *J. Chem. Inf.
Model.* 2016, 56, 462-470 (doi:10.1021/acs.jcim.5b00723), eq. 3:

```
C_m = Σ_i d_i e_i s_i log2(V_i b_i) − ½ Σ_{i symmetric} d_i e_i s_i log2(V_i b_i)
```

The sums run over heavy atoms. For atom `i`:

| term | meaning |
| --- | --- |
| `d_i` | heavy neighbours, with symmetry-equivalent neighbours counted once |
| `e_i` | distinct elements (isotopes are distinct) among the atom and its heavy neighbours |
| `s_i` | 2 for a potential tetrahedral stereocentre, otherwise 1; on a double bond that can carry E/Z stereo, the end with the smaller term also gets `s = 2` |
| `V_i` | `8 − valence + formal charge`, where the valence uses Kekulé bond orders and counts every hydrogen |
| `b_i` | sum of Kekulé bond orders to heavy neighbours; the two terminal oxygens of `O=X−O` (carboxylate, nitro) get 1.5 per bond instead and count as equivalent |

The second sum subtracts half the term of every atom that has a
symmetry-equivalent partner. An atom with `V_i b_i ≤ 0` contributes 0, and a
molecule with fewer than two atoms scores 0.
`Mol.bottcher_complexity_terms()` returns the per-atom terms.

RDKit does not provide this score (rdkit/rdkit#5678).

## Conventions and differences

The conventions for `V_i`, the mesomeric oxygens and the E/Z rule follow
the ForliLab `bottchscore` program. This is an independent implementation,
and it differs from that program in four ways:

- Symmetry classes come from iterative refinement of the
  hydrogen-suppressed graph. Inside a conjugated ring system, single, double
  and aromatic bonds are treated alike, so Kekulé and aromatic spellings
  score the same.
- Stereo is counted wherever the graph allows it (potential stereocentres
  and stereogenic double bonds), whether or not the input specifies it.
- The program's azete mesomery pattern is not applied.
- Refinement can be coarser than exact automorphism orbits in rare, highly
  regular graphs.

## Evidence

The unit tests check the eight scores from the `bottchscore` documentation
for E/Z handling. One of them, `CC(/C=C/C1=CC=CC=C1)=O` = 80.60, is the value
in the paper's Figure S6. All eight match to within 0.006. With two random
SMILES per molecule from RDKit, the score is identical for every row of the
ChEMBL 4,999 corpus. On the rdkit-js 10k corpus it differs for one row only:
the perchlorate salt, where RDKit's random SMILES write a charge-separated
structure.
