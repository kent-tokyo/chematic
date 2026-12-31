# Formal verification

chematic's core algorithms have a formal specification in
[Lean 4](https://lean-lang.org/), with machine-checked proofs about it. The
Rust implementation is then run against a checker that the proofs justify.
"Core algorithms" means the areas in [What is covered](#what-is-covered), not
all of chematic. This page lists what is proved, what is only checked, and what is not
covered. The Lean sources are in
[`formal/`](https://github.com/kent-tokyo/chematic/tree/main/formal).

!!! note "What is not claimed"
    No Lean theorem here is about the Rust code itself. Each one is about a Lean
    reference model of an algorithm. The Rust code is compared with that model
    on generated and real inputs, so it is **tested against a proof, not
    proved**. The `formal/` directory is not part of the Cargo workspace, not
    a required CI check, and not shipped in any package.
    One small file is checked directly, within bounds: see
    [Rust code checked with Kani](#rust-code-checked-with-kani).

## Models of multi-step procedures

Release publishing, the MCP HTTP server's connection slots, crash safety of
fingerprint index files, resuming a checkpointed CLI run and reading one open
file from forked processes are modelled in
TLA+ and model-checked on small instances; see
[`formal/tla/`](https://github.com/kent-tokyo/chematic/tree/main/formal/tla).
The models are written by hand and are not checked against the code.

## Three levels of assurance

The README's "How correctness is established" table uses the same levels.

| Level | Meaning |
| --- | --- |
| **Proved** | A Lean 4 theorem about the reference model, with no `sorry` and only Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`). |
| **Checked against the proof** | The Rust output is judged by a Lean checker whose verdicts the theorems justify, on generated and real inputs. |
| **Differentially tested** | The Rust output is compared with an independent implementation such as RDKit. Most of chematic is at this level, and this page does not cover it. |

## What is covered

The figures below are from the projects' `run.sh` runs, as of 2026-12-16 (index deltas: 2026-12-25; SDF records: 2026-12-26).

| Area | Proved (in short) | Checked against the proof |
| --- | --- | --- |
| Kekulé assignment | The checker decides the specification. The reference search finds an assignment exactly when one exists. An aromatize → kekulize round trip keeps every atom's valence. | About 2.2 million random graphs and 33,000 molecules. Round trip on 32,412 molecules and 16,848 fused systems. |
| Graph edits and renumbering | Removing atoms or bonds and renumbering keep every side-table entry on the same atom or bond. | About 950,000 edit steps. |
| Maximum common substructure | Embedding certificates are sound. The exact reference attains the optimum for atom-first and bond-first objectives. The reachability bound and the include/exclude branching never lose an optimum. | 67,016 exhaustive comparisons. Every returned MCS embeds in both inputs. |
| SMARTS screens and matching | The atom-count, element, bond, two-bond-path and atom-label screens never reject a real match. An exhaustive reference decides matches with bonds. | 300,054 bond-screen, 40,044 atom-label and 300,051 match cases, plus 7,000 ChEMBL pairs. |
| Ring atoms and ring sets | `[R]` holds exactly when a simple cycle passes through the atom. A ring set that passes the certificate check is a cycle basis. | 300,042 graphs and 3,256 molecules. 6,032 graphs and 5,105 molecules for SSSR. |
| Canonical SMILES | If two canonical strings parse back to certified-isomorphic graphs, the molecules are isomorphic. This includes tetrahedral stereo and E/Z. Skipping automorphic branches in the canonical search does not change the result, given that refinement and the writer respect automorphisms. | 26,138 molecules in four atom orders (104,752 strings). |
| Fingerprint similarity search | The population range, intersection cutoff and fold screen never drop a hit. The pruned top-k search returns the full-scan ranking. This assumes monotone IEEE division, which is checked for denominators up to 4,096. | 3.84 million query/fingerprint pairs. |
| Fingerprint index deltas | A written delta replays to exactly the target index. Any accepted delta keeps IDs ordered, changes no fingerprint and revives no deleted entry. A delta can be written exactly for deletions, compaction and appends. Byte format and checksums are not modelled. | 60,000 base/target pairs and 260,000 tampered deltas. |
| SDF records and resume | The records of an input, joined, are the input. Resuming at any checkpoint yields exactly the remaining records. Record parsing and output files are not modelled. | 150,000 random inputs. |
| 3D geometry | The optimal RMSD does not depend on the input poses. DG bound smoothing never excludes a valid geometry. The MMFF94 bond, vdW, electrostatic, angle, stretch-bend, out-of-plane and torsion derivatives are derivatives of the energy terms. Rotations keep R/S, mirror images swap it, and both keep E/Z. The periodic neighbor search box of crystal structures misses no image within the cutoff. All of this is over exact rationals. | 4,000 random clouds and 1,378 conformer pairs; 6,000 bound matrices; 1.31 million MMFF pair terms and 260,046 angular terms; 1,378 molecules for R/S and E/Z; 4,000 random crystal lattices. |

Every check found 0 failures on its latest run.

## Bugs the checks found

| Bug | How it was found | State |
| --- | --- | --- |
| An exhaustive maximum common substructure search could return a result that was too small, and its size could change when the inputs were swapped. | Rust returned less than a common substructure Lean had verified, on 346 of 20,000 random pairs and 4 of 1,778 ChEMBL pairs. | Fixed in #1371, released in v1.2.9 |
| The SMILES parser accepted a ring closure from an atom to itself (`C11`). | The Kekulé check met a self-loop bond. | Fixed in #1323 |
| `rdkit_sssr` returns fewer rings than the cycle rank on some dense cages. | Comparison with the cycle rank. | Not changed: it follows RDKit 2026.03, and `find_sssr` is not affected |

## Experimental proofs in AnTT

[`formal/rattle/`](https://github.com/kent-tokyo/chematic/tree/main/formal/rattle)
holds proofs in AnTT, the proof checker of
[Rattle](https://github.com/anthropics/rattle), built from a
[maintained fork](https://github.com/rattlelang/rattle) of that research preview.
The checker is new and has known faults; the page says
[how far to trust it](https://github.com/kent-tokyo/chematic/tree/main/formal/rattle#how-far-to-trust-the-checker).
They are also about models, and the Rust output is compared with
them. They are not in the theorem list below.

| Area | Proved (in short) |
| --- | --- |
| Fingerprint bit vectors | Setting a bit changes only that bit. Word-wise popcount, AND and OR count and combine the set bits. Tanimoto and Dice are symmetric, lie in `[0, 1]`, and are 1 for a vector with itself. |
| SMILES ring labels | Opening or closing one ring label leaves the others unchanged, and the smallest open label is found. |
| Building a molecular graph | Adding atoms and bonds keeps neighbour lists equal to the bonds, and a refused bond changes nothing. |

## Rust code checked with Kani

[`formal/kani/`](https://github.com/kent-tokyo/chematic/tree/main/formal/kani)
is a trial of [Kani](https://github.com/model-checking/kani), a bounded model
checker that works on the Rust code itself. It covers one file,
[`bitvec.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/bitvec.rs).

| Type | Verified for every input within the bound |
| --- | --- |
| `BitVec2048` (all 2,048-bit values) | Setting a bit changes only that bit. AND, OR, popcount, the fast intersection count, XOR folding and byte conversion give the right bits. Out-of-range indices and unsupported fold widths always panic. |
| `BitVecN` (widths 1, 7, 63, 64, 65 and 100 only) | Set, get, popcount and byte conversion give the right bits. Out-of-range indices always panic (width 130). |

Not covered: Tanimoto and Dice (floating point), other widths, 32-bit targets
such as WebAssembly, and all other files.

## How the proofs are kept honest

- **Planted bugs.** Each project has `mutate-*.sh` scripts. They plant
  realistic bugs in the Rust source, and each bug must be caught by the
  checker.
- **Frozen statements.** Every main theorem is restated in
  `Challenges/Statements.lean`, apart from the proof. The build fails if a
  proof is weakened, for example `↔` changed to `→` or a hypothesis added.
  The idea follows openai/math's
  [ComparatorChallenges](https://github.com/openai/math/tree/main/lean/ComparatorChallenges).
- **Axiom audit and statement lock.** `formal/audit.sh <project>` rejects
  `sorry` and extra axioms. It also hashes each catalogued statement, plus
  the definitions it uses, against `formal/<project>/statements.lock`.
- **Catalog.** [`formal/catalog.json`](https://github.com/kent-tokyo/chematic/blob/main/formal/catalog.json)
  lists every theorem the READMEs cite. `scripts/checks/check_formal_catalog.py`
  checks it against the Lean sources and regenerates the list below.

## Not covered

- The Rust code is not proved, and nothing bounds its floating-point error.
  3D statements are over exact rationals, and Rust's `f64` output is compared
  under stated tolerances.
- Descriptors, 2D layout, conformer generation as a whole, atom typing and
  pKa/ADMET have no proofs. They are tested, mostly against RDKit.
- Some steps sit outside the models:
    - CIP ranking itself.
    - Smallest-total-size SSSR.
    - The Cartesian gradient of the MMFF out-of-plane angle.
    - The chain-rule factors from `dE/dr` and `dE/dθ` to Cartesian gradients
      (`(p_i − p_j)/r` and `d arccos`).
- Parsers and writers are covered only where a check round-trips through
  them, as canonical SMILES does, and for SDF record splitting.

## Reproducing

Each project builds with Lean 4.29.1 alone (no Mathlib) and cargo:

```bash
formal/kekule/run.sh
formal/graph/run.sh
formal/fp/run.sh
formal/sdf/run.sh
formal/geom/run.sh
formal/audit.sh graph      # or kekule, fp, sdf, geom
python3 scripts/checks/check_formal_catalog.py
```

GitHub Actions runs the matching `formal-*.yml` workflow on pull requests
that touch the covered Rust files, and `formal-audit.yml` on any change under
`formal/`. Per-project details are in the READMEs:

- [kekule](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/README.md)
- [graph](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/README.md)
- [fp](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/README.md)
- [sdf](https://github.com/kent-tokyo/chematic/blob/main/formal/sdf/README.md)
- [geom](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/README.md)

## Theorem list

Generated from `formal/catalog.json`. `main` marks a headline result with a
frozen statement; `supporting` marks a step towards one.

<!-- formal-catalog:start (generated by scripts/checks/check_formal_catalog.py --write-docs) -->

### Kekulé assignment

4 theorems, 2 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`checkKekule_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/Spec.lean) | main | The executable Kekulé checker returns true exactly when the assignment meets IsKekule (double bonds on aromatic bonds only, no atom with two, every must-match atom covered). | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs) |
| [`search_none_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/Search.lean) | main | The reference search returns none if and only if no Kekulé assignment exists. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs) |
| [`search_complete`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/Search.lean) | supporting | If a Kekulé assignment exists, the reference search returns one. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs) |
| [`search_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/Search.lean) | supporting | Every assignment the reference search returns is a Kekulé assignment. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs) |

### Graph edits and renumbering

17 theorems, 2 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`removeAtom_dir_follows_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | main | After removing an atom, every stored bond direction sits on the same physical bond it sat on before. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`renumber_id`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | main | Renumbering a well-formed molecule with the identity order changes nothing. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`atomBondRemap_inj`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | After removing an atom, surviving bonds get distinct new indices. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeAtom_atom`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Removing an atom keeps every other atom's payload at its remapped index. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeAtom_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Removing an atom keeps every surviving bond, joining the remapped end atoms. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeAtom_dir_kept`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Removing an atom loses no bond direction of a surviving bond. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeAtom_frame_follows_atom`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Stereo frames stay on their atom and only lose the removed neighbour. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeAtom_unspec_follows_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | After removing an atom, every unspecified-stereo mark sits on the same physical bond. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeBond_anchor_follows_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | After removing a bond, every anchor-bearing bond is the same physical bond. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`removeBond_dir_follows_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | After removing a bond, every stored bond direction sits on the same physical bond. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`renumber_atom`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Renumbering moves atom i to inv[i] with the same payload. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`renumber_bond`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Renumbering keeps each bond's index and joins the renumbered atoms. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`renumber_dirs`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Edit.lean) | supporting | Renumbering keeps bond directions on their bonds. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`dropRemap_inj`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Remap.lean) | supporting | Deleting one slot maps distinct surviving indices to distinct new indices. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`dropRemap_mono`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Remap.lean) | supporting | Deleting one slot preserves the order of surviving indices. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`dropRemap_onto`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Remap.lean) | supporting | Every new index below n - 1 is the image of a surviving old index. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |
| [`keepRemap_inj`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Remap.lean) | supporting | Filtering a list maps distinct kept indices to distinct new indices. | [`metadata.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/metadata.rs), [`renumber.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/molecule/renumber.rs) |

### Maximum common substructure

17 theorems, 9 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`best_ge_subgraph`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | main | The exact MCS reference score bounds every connected common subgraph of a valid correspondence. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`bond_best_ge_subgraph`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | main | The bond-first exact MCS reference score bounds every connected common subgraph of a valid correspondence. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`bond_optimum_attained`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | main | The bond-first exact MCS reference score is attained by a candidate or is the empty result. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`branch_cover`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Prune.lean) | main | The include branch and the exclude state (edges dropped, frontier atom excluded under the Rust test) together cover every valid extension of a search node, for any objective or comparator. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`certified_completion_bound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Reach.lean) | main | The per-element reachability bound never cuts off a valid injective, label-preserving completion. | [`mcs_reach.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_reach.rs), [`mcs_bounds.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_bounds.rs) |
| [`checkEmbedding_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Embed.lean) | main | The embedding checker returns true exactly when the map is an embedding (IsEmbedding). | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`embedding_iso`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Embed.lean) | main | An embedding with as many atoms and bonds as the simple graph G is onto on atoms and bonds. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`optimum_attained`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | main | The exact MCS reference score is attained by a candidate or is the empty result. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`threshold_pair_maximum`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Threshold.lean) | main | For three-input threshold MCS, the largest pairwise maximum is attained and bounds every candidate valid in at least one pair. | [`mcs_threshold.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_threshold.rs) |
| [`certificate_contains_growth`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Reach.lean) | supporting | A checked reachability closure contains every atom of a valid growth sequence. | [`mcs_reach.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_reach.rs), [`mcs_bounds.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_bounds.rs) |
| [`connected_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | supporting | The cut-based connectivity check decides connectivity. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`embedding_atoms_le`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Embed.lean) | supporting | A simple query that embeds into G has no more atoms than G. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`embedding_bonds_le`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Embed.lean) | supporting | A simple query that embeds into G has no more bonds than G. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`exclude_atom_safe`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Prune.lean) | supporting | Excluding a frontier atom whose neighbours are all excluded or cut off from it removes no valid extension. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`growth_split`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Prune.lean) | supporting | A valid extension either attaches the frontier atom to the mapping through an allowed edge or stays valid once those edges are dropped. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`mem_assignments`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Maximum.lean) | supporting | The exact MCS reference enumerates every in-range correspondence. | [`mcs.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs.rs) |
| [`rankSize_le_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Threshold.lean) | supporting | The combined atom-first score orders by atoms, then bonds, for fewer than 16 bonds. | [`mcs_threshold.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/mcs_threshold.rs) |

### SMARTS screens and matching

10 theorems, 5 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`required_present`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/AtomScreen.lean) | main | If every query atom label is consistent with some target atom, every atom-label key the query requires is offered by the target. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs), [`set.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/set.rs) |
| [`implied_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Screen.lean) | main | An implied element is necessary for every atom that satisfies the modeled atom predicate. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs) |
| [`matchRef_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/BondMatch.lean) | main | The exhaustive SMARTS reference (single, double, any, unspecified bonds) answers yes exactly when a match exists. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |
| [`passes_of_fits`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Screen.lean) | main | An injective assignment for a nonempty atom-only query passes the size and element-count screens. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs) |
| [`required_present`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/BondScreen.lean) | main | Every bond and two-bond-path key a simple query requires is present in each target it embeds in. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs) |
| [`bits_present`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/AtomScreen.lean) | supporting | Hashing the atom-label keys to bits keeps the screen sound, whatever the hash. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs), [`set.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/set.rs) |
| [`bits_present`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/BondScreen.lean) | supporting | Hashing the keys to bits keeps the screen sound, whatever the hash. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs) |
| [`checkEmbedding_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/BondScreen.lean) | supporting | The bond-screen certificate checker accepts only real embeddings. | [`prefilter.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2/prefilter.rs) |
| [`matchAtoms_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Screen.lean) | supporting | The executable atom-only matcher decides the injective-assignment specification. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |
| [`mem_injections`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/BondMatch.lean) | supporting | The reference enumerates exactly the injective atom assignments. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |

### Ring atoms ([R])

4 theorems, 1 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`onCycle_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Ring.lean) | main | The ring-atom check answers yes exactly when a simple cycle passes through the atom ([R]). | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |
| [`length_le_of_nodup`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Ring.lean) | supporting | A simple path is no longer than the atom count. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |
| [`mem_grow`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Ring.lean) | supporting | Path growth yields exactly the simple paths extending a given one. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |
| [`search_eq`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Ring.lean) | supporting | The early-exit cycle search computes the same answer as full enumeration. | [`match_vf2.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smarts/src/match_vf2.rs) |

### Fingerprint similarity search pruning and ranking

15 theorems, 7 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`exact_path_eq`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Exact.lean) | main | The threshold-1.0 path (population bucket in database order, fold and bit equality, first k) equals the full ranking at threshold 1.0. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`fold_dist_le`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Bits.lean) | main | The Hamming distance between the XOR folds of two fingerprints never exceeds the distance between the fingerprints (parity_fold_128 is a sound lower bound). | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs), [`bitvec.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/bitvec.rs) |
| [`keep_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Search.lean) | main | A candidate survives the population, cutoff, parity-fold and intersection screens exactly when its rounded score reaches the threshold, whenever the fold screen is used. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`minIntersection_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/MinIntersection.lean) | main | A candidate whose rounded score reaches the threshold has an intersection of at least min_passing_intersection(q, p, threshold). | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`population_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Population.lean) | main | A candidate whose rounded Tanimoto score reaches the threshold has its population inside population_bounds(q, threshold). | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`threshold_search_bounded_eq`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Search.lean) | main | The same with the bounded heap used for small k. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`threshold_search_eq`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Search.lean) | main | The pruned threshold search, visiting candidates in any order, returns the same top k as scoring every fingerprint. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`bounded_eq_topK`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/TopK.lean) | supporting | Keeping the best k after each insertion (bounded heap) gives the same k hits as ranking everything. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`dist_add_inter`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Bits.lean) | supporting | Hamming distance plus twice the intersection equals the sum of the populations. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs), [`bitvec.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/bitvec.rs) |
| [`eq_of_inter`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Bits.lean) | supporting | An intersection equal to both populations means the fingerprints are equal. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs), [`bitvec.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/bitvec.rs) |
| [`minIntersection_le`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/MinIntersection.lean) | supporting | min_passing_intersection never exceeds min(q, p), so q + p - 2m does not underflow. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`one_le_score_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Exact.lean) | supporting | For fingerprints of at most 2048 bits, only an identical fingerprint has a rounded score of 1.0 or more. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`rank_topK`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/TopK.lean) | supporting | Sorting the selected top k again leaves it unchanged. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`score_mono`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Score.lean) | supporting | The rounded score does not decrease as the intersection grows (for intersections that fit). | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |
| [`topK_perm`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/TopK.lean) | supporting | The top k by (score descending, index ascending) does not depend on the order hits are found in. | [`search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search.rs) |

### Ring perception (SSSR as a cycle basis)

5 theorems, 1 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`checkBasis_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CycleSpace.lean) | main | A ring set that passes the certificate check consists of simple cycles whose bond sets are independent and span the cycle space, i.e. it is a cycle basis. | [`basis.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/sssr/basis.rs) |
| [`comb_assoc`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CycleSpace.lean) | supporting | XOR combination is associative across a matrix product over GF(2). | [`basis.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/sssr/basis.rs) |
| [`inSpace_comb`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CycleSpace.lean) | supporting | XOR combinations of cycle-space bond sets stay in the cycle space. | [`basis.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/sssr/basis.rs) |
| [`peel_zero`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CycleSpace.lean) | supporting | A cycle-space bond set that uses only bonds of a peelable forest is empty. | [`basis.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/sssr/basis.rs) |
| [`restrict_comb`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CycleSpace.lean) | supporting | Restricting to the non-forest bonds commutes with XOR combination. | [`basis.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/sssr/basis.rs) |

### Aromatize/kekulize round trip (valence-preserving bond assignment)

3 theorems, 1 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`roundTrip_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/RoundTrip.lean) | main | A round trip that passes the check keeps every atom's valence, hydrogens and charge, changes only aromatic bonds, and its aromatic double bonds form a Kekulé assignment covering exactly the atoms that had one before. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs), [`aromaticity.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/aromaticity.rs) |
| [`doubles_pairwise`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/RoundTrip.lean) | supporting | If no atom has two aromatic double bonds, the aromatic double bonds share no atom. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs), [`aromaticity.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/aromaticity.rs) |
| [`val_dbl`](https://github.com/kent-tokyo/chematic/blob/main/formal/kekule/lean/Kekule/RoundTrip.lean) | supporting | At every atom, the change in bond-order sum equals the change in the number of aromatic double bonds. | [`kekulization.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-core/src/kekulization.rs), [`aromaticity.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-perception/src/aromaticity.rs) |

### Canonical SMILES (equal strings mean isomorphic molecules)

16 theorems, 5 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`pruned_min`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Orbit.lean) | main | In an abstract individualization tree, descending only into representatives that reach every child by a symmetry gives the same smallest leaf string as the full tree. That refinement and the writer respect automorphisms is assumed. | [`canonical_search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_search.rs), [`canonical_automorphism.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_automorphism.rs) |
| [`sameCanonEZ_both`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonEZ.lean) | main | With checked certificates in both directions, neither of two such molecules has an E/Z configuration that the other lacks. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs), [`ez_planning.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/ez_planning.rs) |
| [`sameCanonEZ_iso`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonEZ.lean) | main | Two molecules whose canonical SMILES parse to the same graph, with checked certificates including double bonds, are isomorphic, and every E/Z configuration of the first is in the second. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs), [`ez_planning.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/ez_planning.rs) |
| [`sameCanon_iso`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Canon.lean) | main | Two molecules whose canonical SMILES parse to the same graph, with checked certificates, are isomorphic (atom labels and bonds). | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`sameCanonStereo_iso`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonStereo.lean) | main | Two molecules whose canonical SMILES parse to the same graph, with checked certificates including stereo, are isomorphic with every tetrahedral configuration kept. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`checkEZ_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonEZ.lean) | supporting | The executable double-bond check implies that every specified double bond maps to one with the same configuration. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs), [`ez_planning.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/ez_planning.rs) |
| [`checkIso_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Canon.lean) | supporting | The executable isomorphism check implies a label-preserving bijection carrying the bonds exactly. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`checkStereo_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonStereo.lean) | supporting | The executable stereo check implies that every center maps to a center with the same configuration. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`ez_trans`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonEZ.lean) | supporting | Double-bond configurations compose along isomorphisms. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs), [`ez_planning.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/ez_planning.rs) |
| [`flips_perm`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonStereo.lean) | supporting | The number of ligand pairs a map reverses does not depend on the order the ligands are listed in. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`inv_map`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonStereo.lean) | supporting | Relabelling a ligand list by an injective map changes its inversion parity by the number of pairs the map reverses. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`iso_trans`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Canon.lean) | supporting | Isomorphisms of labelled graphs compose. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`leaves_symm`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Orbit.lean) | supporting | A state and its image under a symmetry have the same leaf values. | [`canonical_search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_search.rs), [`canonical_automorphism.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_automorphism.rs) |
| [`pruned_leaves`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Orbit.lean) | supporting | The pruned tree has exactly the leaf values of the full tree. | [`canonical_search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_search.rs), [`canonical_automorphism.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_automorphism.rs) |
| [`stereo_trans`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/CanonStereo.lean) | supporting | Tetrahedral configurations compose along isomorphisms. | [`core.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/core.rs), [`writer.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical/writer.rs) |
| [`comp`](https://github.com/kent-tokyo/chematic/blob/main/formal/graph/lean/Graph/Orbit.lean) | supporting | Symmetries compose, so orbits joined from verified pairs stay covered. | [`canonical_search.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_search.rs), [`canonical_automorphism.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-smiles/src/canonical_automorphism.rs) |

### Rigid superposition (RMSD)

5 theorems, 3 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`fits_invariant`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Rigid.lean) | main | Moving either point set by a proper rigid motion does not change which squared deviations a proper superposition can attain, so the optimal RMSD does not depend on the input poses. | [`align.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/align.rs) |
| [`translate_attained`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Rigid.lean) | main | The centroid shift attains that bound. | [`align.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/align.rs) |
| [`translate_bound`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Rigid.lean) | main | For a fixed rotation no translation gives a smaller sum of squared deviations than n·Σ\|d_i\|² − \|Σd_i\|² (over n). | [`align.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/align.rs) |
| [`nsq_app`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Rigid.lean) | supporting | An orthogonal matrix keeps squared lengths. | [`align.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/align.rs) |
| [`ssd_motion`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Rigid.lean) | supporting | Moving both sets by the same proper motion keeps the sum of squared deviations. | [`align.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/align.rs) |

### Distance-geometry bound smoothing

3 theorems, 2 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`smooth_none`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Smooth.lean) | main | Smoothing reports inconsistent bounds only when no metric satisfies them. | [`dg.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/rdkit_embed/dg.rs) |
| [`smooth_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Smooth.lean) | main | Triangle smoothing of a bounds matrix (the RDKit loop, tolerance ≤ 1) never excludes a metric that satisfied the input bounds. | [`dg.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/rdkit_embed/dg.rs) |
| [`step_sound`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Smooth.lean) | supporting | One update step (i, j through k) keeps every metric inside the bounds. | [`dg.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/rdkit_embed/dg.rs) |

### MMFF94 energy and analytic gradient

12 theorems, 12 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`angle_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | angle_grad's dE/dθ is the derivative of the cubic angle-bend energy. | [`angles.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff/angles.rs) |
| [`angle_linear_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | For a linear angle the energy c1·ka·(1+cos θ) has slope c1·ka in the cosine. | [`angles.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff/angles.rs) |
| [`bond_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Mmff.lean) | main | bond_grad's closed-form dE/dr is the derivative of bond_energy's quartic stretch term at every distance. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`cos_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | The dcos vector of the angle and torsion gradients is the gradient of the cosine between two vectors. | [`angles.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff/angles.rs) |
| [`ele_const_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Mmff.lean) | main | The constant-dielectric electrostatic dE/dr is the derivative of 332.0716 q s/(r + 0.05) for r > 0. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`ele_dist_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Mmff.lean) | main | The distance-dielectric electrostatic dE/dr is the derivative of 332.0716 q s/(r + 0.05)² for r > 0. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`oop_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | oop_grad's dE/dχ is the derivative of the out-of-plane energy. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`stbn_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | stbn_grad's coefficients are the three partial derivatives of the stretch-bend energy (angle and both bond lengths). | [`angles.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff/angles.rs) |
| [`torsion_chain`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | calc_torsion_grad's twelve components are dE/dcos φ carried through both cross products to the four atoms. | [`rdkit_fp.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_fp.rs) |
| [`torsion_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | The consistent torsion sin_term is the derivative of torsion_energy by cos φ. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`torsion_sin_form`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Angular.lean) | main | The default torsion sin_term, −dE/dφ / sin φ, equals dE/dcos φ wherever sin φ ≠ 0. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |
| [`vdw_deriv`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Mmff.lean) | main | nonbonded_grad's buffered 14-7 dE/dr is the derivative of vdw_energy for r > 0, R* > 0. | [`rdkit_mmff.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-ff/src/rdkit_mmff.rs) |

### R/S and E/Z from 3D coordinates

8 theorems, 2 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`dihedral_dot_motion`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | main | The dihedral cosine numerator n1·n2 that decides E/Z is unchanged by any orthogonal map (proper or not) plus translation. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_affine`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | main | signed_volume of four points moved by x ↦ A x + t is det A times the original, so rotations and translations keep R/S and reflections swap it. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`binet_cauchy`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | (a × b)·(c × d) = (a·c)(b·d) − (a·d)(b·c). | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_mirror`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | A map with determinant −1 negates the signed volume. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_rot`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | A proper motion keeps the signed volume. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_swap12`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | Exchanging the first two neighbours negates the signed volume. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_swap23`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | Exchanging the second and third neighbours negates the signed volume. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |
| [`vol_swap34`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Chiral.lean) | supporting | Exchanging the third and fourth neighbours negates the signed volume. | [`stereo3d.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-3d/src/stereo3d.rs) |

### Periodic neighbor search

6 theorems, 4 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`bins_adjacent`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | main | Two points within the cutoff fall in the same or neighbouring Cartesian bins of width at least the cutoff. | [`neighbor.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/neighbor.rs) |
| [`image_range`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | main | Every periodic image within the cutoff has its shift inside the box built from cutoff times the reciprocal row lengths. | [`periodic.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/periodic.rs), [`neighbor.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/neighbor.rs) |
| [`mem_images`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | main | The exact enumeration over a search box built from the reciprocal rows lists exactly the periodic images within the cutoff, out of all integer shifts. | [`periodic.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/periodic.rs), [`neighbor.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/neighbor.rs) |
| [`min_image_global`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | main | The shortest displacement over a box covering one of its own candidate distances is the shortest over all periodic images. | [`periodic.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/periodic.rs) |
| [`cauchy_schwarz`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | supporting | Cauchy-Schwarz in three dimensions over the rationals. | [`periodic.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/periodic.rs) |
| [`shared_range`](https://github.com/kent-tokyo/chematic/blob/main/formal/geom/lean/Geom/Periodic.lean) | supporting | One image range built from the extreme site offsets covers the range of every pair. | [`neighbor.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-crystal/src/neighbor.rs) |

### Fingerprint index delta write and replay

5 theorems, 4 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`apply_diff`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Delta.lean) | main | A delta written from a base to a target applies to that base and gives exactly the target. | [`dynamic_delta.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search/dynamic_delta.rs) |
| [`apply_extends`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Delta.lean) | main | An accepted delta never changes a fingerprint, revives a deleted slot or reuses an old ID. | [`dynamic_delta.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search/dynamic_delta.rs) |
| [`apply_wf`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Delta.lean) | main | Whatever delta is accepted, the result keeps IDs strictly increasing and below the next ID. | [`dynamic_delta.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search/dynamic_delta.rs) |
| [`diff_isSome_iff`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Delta.lean) | main | A delta can be written exactly when the target differs from the base only by deletions, compaction and appends. | [`dynamic_delta.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search/dynamic_delta.rs) |
| [`walk_good`](https://github.com/kent-tokyo/chematic/blob/main/formal/fp/lean/Fp/Delta.lean) | supporting | The comparison loop's deleted, pruned and appended lists rebuild the target from the base. | [`dynamic_delta.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-fp/src/search/dynamic_delta.rs) |

### SDF record splitting and resumed runs

3 theorems, 3 main.

| Theorem | Role | Statement (about the Lean model) | Rust code it describes |
| --- | --- | --- | --- |
| [`reader_eq_records`](https://github.com/kent-tokyo/chematic/blob/main/formal/sdf/lean/Sdf/Split.lean) | main | The SDF molecule readers see the validator's records: each record's text before its $$$$ line, except those that are blank there. | [`sdf.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mol/src/sdf.rs), [`dataset.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mol/src/sdf/dataset.rs) |
| [`records_flatten`](https://github.com/kent-tokyo/chematic/blob/main/formal/sdf/lean/Sdf/Split.lean) | main | The records of an SDF input, joined, are the input: no line is lost or repeated (an all-blank input yields none). | [`sdf_validate.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mol/src/sdf_validate.rs) |
| [`resume_eq`](https://github.com/kent-tokyo/chematic/blob/main/formal/sdf/lean/Sdf/Split.lean) | main | Resuming at the checkpoint after any number of records yields exactly the remaining records. | [`sdf_validate.rs`](https://github.com/kent-tokyo/chematic/blob/main/crates/chematic-mol/src/sdf_validate.rs) |

<!-- formal-catalog:end -->
