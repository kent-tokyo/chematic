# PubChem residual differences vs RDKit: classification and full-prefix rescan

The ten-million similarity benchmark excluded 949 of the first 10,000,949
PubChem CID-SMILES rows ([baseline list](../2026-12-08-pubchem-hetero-aromaticity/baseline-exclusions.jsonl),
chematic 1.3.1 vs RDKit 2026.09.3): 215 RDKit failures, 604 atom-count
differences and 130 radius-2/2,048-bit Morgan differences. #1744 and the
donor-order change fixed 125 of the 130. This record classifies the rest.

## Causes

| Rows | Cause | Status |
|---:|---|---|
| 604 | Every row writes an explicit `[H]` next to an isotopic H (`[H][C@@]([2H])…`). `Mol.atom_count` counts explicit `[H]` atoms (chematic's graph model); RDKit's `MolFromSmiles` removes them. `Mol.rdkit_num_atoms()` and the Morgan bits already equal RDKit on 604/604. | Model difference, not a defect. Compare `rdkit_num_atoms()` with `GetNumAtoms()`. |
| 3 | Saturated oxadiaziridine `N1N(C)O1` (RDKit aromatic) in a molecule with a multiple bond elsewhere, e.g. CID 349551 `CC(=O)OC1(CCCCC1)N2N(O2)C`. The all-single heteroatom check only ran for molecules without any multiple bond. | Fixed: a ring component with ≥3 non-carbon atoms takes the candidate-cycle check. |
| 2 | Bracket `[Si]` in a ring (CID 11052284, 11065002). RDKit gives it two radical electrons, which disqualify it as an aromatic candidate. | Fixed: bracket Si below valence four goes through the RDKit model. |

## Full rescan

[`pubchem-prefix-rdkit-rescan.yml`](../../.github/workflows/pubchem-prefix-rdkit-rescan.yml)
run [48039719692](https://github.com/kent-tokyo/chematic/actions/runs/48039719692)
built the wheel from this change and compared all 10,000,949 rows on GitHub
runners (8 shards, about 6 minutes each):

| Category | Rows |
|---|---:|
| Atom count (`rdkit_num_atoms`) and Morgan bits equal | 10,000,731 |
| Equal, but `atom_count` keeps explicit `[H]` (`explicit_h_model`) | 604 |
| RDKit fails to read | 215 |
| `rdkit_num_atoms` differs | 0 |
| Morgan bits differ | 0 |
| chematic refuses (`rdkit_num_atoms` only) | 3 |

Against the baseline, keyed by CID: 130 Morgan differences → equal, 604
atom-count rows → `explicit_h_model`, 215 RDKit failures unchanged.

The 3 refusals (CID 10855309, 10855310, 10975351; bis-strapped porphyrins)
are `rdkit_num_atoms()` failing closed because RDKit falls back to its
approximate ring finder there. Their `atom_count` and Morgan bits equal
RDKit, so under the original comparison (`atom_count` + Morgan) they are not
differences.

PubChem rewrote the bulk file after the original download: the downloaded
prefix SHA-256 was `7079044340dcea640ae3bf8665c7eef752c32475f73fcfabc828a4ac23c28eb9`,
not the recorded `1cb96800…`. The baseline was therefore matched by CID
rather than row position. All 215 baseline RDKit failures and all 604
explicit-`[H]` rows reappeared under the same CIDs.

Scanner: [`pubchem_prefix_rdkit_rescan.py`](../../scripts/validation/pubchem_prefix_rdkit_rescan.py),
merge: [`pubchem_prefix_rdkit_merge.py`](../../scripts/validation/pubchem_prefix_rdkit_merge.py).

## Update 2026-12-10: the 3 refusals

The 3 refused rows are now fixed tests
([`rdkit_num_atoms_approx_rings.rs`](../../crates/chematic-smiles/tests/rdkit_num_atoms_approx_rings.rs)),
and Python `Mol.rdkit_num_atoms()` answers them: 95, 92 and 95 atoms, as
`Chem.MolFromSmiles(s).GetNumAtoms()` in RDKit 2026.09.3.

**When RDKit needs its approximate ring finder.** RDKit's `FindSSSR`
trims degree-1 atoms, then repeatedly searches rings from degree-2 atoms,
or from a degree-3 atom when none is left. If a fragment ends with fewer
rings than its cycle rank (bonds − atoms + 1), RDKit gives up on the exact
SSSR (its Issue 3514824 path) and runs the approximate finder. In these
porphyrins four 1,2-diol straps tie the meso aryl groups together, so the
trimmed graph has 17 independent cycles but the degree-2/degree-3 search
stops short. chematic's RDKit port reproduces the exact search and refuses
(`Unsupported: ring perception falls back to RDKit's approximate ring
finder`) instead of guessing RDKit's approximate rings.

**Supported scope of the atom count.** The atoms `MolFromSmiles` keeps
depend only on which hydrogens `removeHs` drops, and those rules read no
ring information. Rings only decide whether sanitization succeeds. So
`chematic_smiles::rdkit::rdkit_num_atoms_approx_rings` (and Python
`rdkit_num_atoms`) answers when

- RDKit's exact SSSR succeeds (same as `rdkit_num_atoms`), or
- the input is Kekulé (no aromatic atoms or bonds) and has no added graph
  hydrogens: `Kekulize` has nothing to do and aromaticity perception cannot
  fail, so `cleanUp`, `cleanupOrganometallics` and the strict valence check
  decide success.

An aromatic input on such a ring system (for example RDKit's own aromatic
SMILES of CID 10855310) still refuses, because `Kekulize` reads the ring
set. Morgan bits and `atom_count` were already equal to RDKit for all 3
rows. The Rust `rdkit_num_atoms` keeps its strict behaviour.
