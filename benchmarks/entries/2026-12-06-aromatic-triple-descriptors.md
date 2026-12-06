# Preserve aromatic triple bonds for descriptor calculations

An aromatic ring can contain a triple bond: RDKit retains triple bond order
while marking the atoms and bond aromatic. Chematic's descriptor aromatic view
replaced that bond with an aromatic bond, so the prior SMARTS hybridization
correction did not reach Gasteiger charges, Hall–Kier shape indices, BCUT or
fragment matches. For this case the descriptor calculation now uses the
retained triple order where needed and an aromatic atom view for fragment
matching. Unaffected molecules keep the previous path.

Pinned RDKit 2026.09.3 tests cover per-atom charges and BCUT/fragment values
for carbon and nitrogen rings, including aromatic and Kekulé input. On the
[charged/metal stress selection](2026-12-06-charged-descriptor-stress.md),
all 217 compared values were within relative or absolute `1e-6` on all 1,082
comparable rows; one selected canonical SMILES failed RDKit reparse and 14
original corpus entries failed RDKit parsing. The two previously differing
rows now agree; see [after-triple-descriptors.json](../2026-12-06-charged-descriptor-stress/after-triple-descriptors.json).

Separately, [compare_aromatic_triples.py](../2026-12-06-charged-descriptor-stress/compare_aromatic_triples.py)
selects all 10 RDKit-parsed stress inputs with a bond that is both aromatic and
triple. The number of rows with a descriptor difference fell from 10 to one;
the remaining QED difference was present before this change. See
[before](../2026-12-06-charged-descriptor-stress/triples-descriptors-before.json)
and [after](../2026-12-06-charged-descriptor-stress/triples-descriptors-after.json)
for values and provenance. The existing 10,000-row exposed browser corpus also
matched all 217 descriptors within tolerance; its
[summary](../2026-12-06-charged-descriptor-stress/10k-after-triple-descriptors.json)
records the result.

These tests use local macOS arm64 CPython 3.12 debug wheels and exposed
development corpora; they do not establish independent chemical accuracy,
published-wheel behavior or performance on other platforms.
