# Lean 4 specification and differential tests for graph edits, MCS and SMARTS screens

Status: **experimental**, second step after the [Kekulé pilot](../kekule/README.md).
Not part of the workspace, not a required CI check, not shipped in any
package. Same model as the pilot: a proved specification in Lean, an
executable checker proved equal to it, and a Rust harness whose results Lean
judges.

## What is here

| Path | What |
| --- | --- |
| `lean/Graph/Remap.lean` | The two index maps edits use: delete one slot (`dropRemap`) and filter a list (`keepRemap`). Injective, order preserving, onto, and the element at the new index is the one at the old index. |
| `lean/Graph/Edit.lean` | Reference `removeAtom`, `removeBond`, `renumber` on a model of `Molecule` (atoms, bonds, neighbour slots, bond directions + anchors, unspecified-stereo marks, stereo frames, stereo groups). |
| `lean/Graph/Embed.lean` | `IsEmbedding Q G f` (a query graph embeds into a labelled graph, non-induced), its checker, size bounds and the "equal counts ⇒ isomorphism" theorem. |
| `lean/Graph/Maximum.lean` | Independent exhaustive reference for the default two-input MCS objective. |
| `lean/Graph/Threshold.lean` | Pairwise maximum theorem and a common atom-first score for three-input threshold MCS. |
| `lean/Graph/Reach.lean` | Reachability closure and per-element upper bound for atom-objective MCS branches. |
| `lean/Graph/Screen.lean` | Soundness of the atom-count and implied-element screens, plus an executable matcher for atom-only queries. |
| `lean/Graph/Ring.lean` | Ring atoms: "some simple cycle passes through the atom", and a depth-first check proved to decide it. |
| `lean/Graph/CycleSpace.lean` | The cycle space over GF(2) and `checkBasis`, a certificate check proved to accept only cycle bases (simple cycles, independent, spanning). |
| `lean/Graph/Canon.lean` | Labelled-graph isomorphism certificates: `checkIso` (proved sound) and `sameCanon_iso` (two molecules whose canonical SMILES parse to the same graph are isomorphic). |
| `lean/Graph/CanonStereo.lean` | Tetrahedral stereo on top of `Canon.lean`: configurations as frame + tag up to parity, `stereo_trans` (they compose along isomorphisms) and `sameCanonStereo_iso`. |
| `lean/Graph/BondMatch.lean` | Exhaustive reference for SMARTS matches with single / double / any / unspecified bonds on small graphs, proved to decide the existence of a match. |
| `lean/Graph/BondScreen.lean` | Soundness of the bond and two-bond-path bits `PreparedQuery` requires, the Rust hash, and an embedding-certificate checker. |
| `lean/Graph/Prune.lean` | MCS branching: the include branch and the exclude state together cover every valid extension. |
| `lean/Graph/AtomScreen.lean` | Soundness of the atom-label bits `PreparedQuery` requires (signature words 0..8) and the Rust hash. |
| `lean/Main.lean` | `graph-check edit`, `graph-check mcs`, `graph-check screen`, `graph-check screen-bonds`, `graph-check atom-screen`, `graph-check smarts-match`, `graph-check ring-atoms`, `graph-check cycle-basis`, `graph-check canon` and `graph-check orbit` judge Rust results read on stdin. |
| `lean/Challenges/` | Frozen statements of the main theorems and the check that the proofs match them (see [formal/README.md](../README.md)). |
| `harness/` | Standalone Rust binary (own `[workspace]`) that runs the Rust edits / MCS and exports inputs and results. |
| `run.sh` | Builds both and runs everything below. |
| `mutate-mcs-prune.sh` | Plants three wrong MCS branching / bound steps into `mcs.rs` (restored on exit) and requires the exact check to catch each. |
| `mutate-atom-screen.sh` | Plants three wrong atom-label screens into `set.rs` / `prefilter.rs` (restored on exit) and requires the check to catch each. |
| `mutate-screen-bonds.sh` | Temporarily puts a wrong bond/path screen into `prefilter.rs` (restored on exit) and requires the check to fail (run last by `run.sh`). |
| `mutate-smarts-match.sh` | The same for `smarts-match` in `match_vf2/primitives.rs`: an unspecified bond that also matches a double bond. |
| `mutate-ring-atoms.sh` | The same for `ring-atoms`: `[R]` answered by the 2-core, which also keeps a chain joining two rings. |
| `mutate-canon.sh` | The same for `canon`, in `chematic-smiles`' canonical writer: ties left to input atom order, a +1 charge not written, chirality tags not corrected for the written neighbour order, `@` written as `@@`, a marker that adds E/Z kept, no `/` `\` written. |
| `mutate-orbit.sh` | The same for `orbit`: every cell treated as one orbit, a swap accepted without checking it. |
| `mutate-cycle-basis.sh` | The same for `cycle-basis`, in `chematic-perception`'s SSSR: a dependent ring accepted, one ring short, ring atoms out of order. |

No `sorry`; `#print axioms` on the main theorems reports only `propext`,
`Classical.choice`, `Quot.sound` (the bond-screen theorems use only `propext`
and `Quot.sound`). No Mathlib.

## What is proved, what is tested

**Proved (Lean, about the reference model):**

* Atom removal: atoms and surviving bonds keep their payload under the index
  maps (`removeAtom_atom`, `removeAtom_bond`); new bond indices are distinct
  (`atomBondRemap_inj`).
* No misattribution: every stashed bond direction, anchor-bearing bond and
  "unspecified" mark of the result sits on the **same physical bond** it sat on
  in the input (`removeAtom_dir_follows_bond`, `removeAtom_unspec_follows_bond`,
  `removeBond_dir_follows_bond`, `removeBond_anchor_follows_bond`); no
  direction of a surviving bond is lost (`removeAtom_dir_kept`); stereo frames
  stay on their atom and only lose the removed neighbour
  (`removeAtom_frame_follows_atom`).
* Renumbering: atom `i` becomes atom `inv[i]` with the same payload
  (`renumber_atom`), bonds join the renumbered atoms and keep their index
  (`renumber_bond`, `renumber_dirs`), and the identity order changes nothing at
  all on a well-formed molecule (`renumber_id`). RDKit drops molecule
  properties and S-groups on any atom reordering, even the identity; this
  model makes keeping them a theorem.
* MCS certificates: `checkEmbedding_iff` (the checker decides `IsEmbedding`),
  `embedding_atoms_le` / `embedding_bonds_le` (an embedded simple query is no
  larger than the graph), `embedding_iso` (an embedding with as many atoms and
  bonds as a simple graph `G` is onto on atoms and bonds, i.e. the query is
  `G`).

* The exact MCS reference has four main theorems. `mem_assignments` proves that all in-range
  correspondences are enumerated. `connected_iff` proves the cut-based
  connectivity check decides the specification. `best_ge_subgraph` bounds
  every connected subgraph of the common edges for a valid correspondence,
  and `optimum_attained` shows the computed score is attained by a candidate
  or is the empty result.
  `bond_best_ge_subgraph` and `bond_optimum_attained` are the same two
  facts for the bond-first objective (common bonds first, then atoms; RDKit
  `FindMCS`'s default and `McsObjective::BondCount`).

* MCS branching (`Prune.lean`). At each node the search explores an include
  branch (the frontier atom `f` mapped along an edge from the mapping, every
  target atom tried), then continues with the edges from the mapping to `f`
  dropped and, for the atom objective, `f` excluded once every unmapped
  neighbour joined by an allowed bond is excluded. On the `Graph.Reach`
  model (a `Growth` is a connected extension of the mapping, `adjacent` its
  common edges), `branch_cover` proves that every valid extension of the node
  is covered by the include branch or stays valid in the exclude state:
  `growth_split` for the edges, `exclude_atom_safe` for the atom (no
  extension of the dropped state can attach `f`). It holds for any
  objective, comparator or option, since those only change which pairs are
  `adjacent`. With the bounds of `Graph.Reach` this is the argument that
  pruning never loses an optimum; the recursion of `grow` itself is not
  modelled. Excluding `f` unconditionally was the #1371 bug.

* SMARTS screens. `implied_sound` proves that an implied element is necessary
  for any atom that satisfies the modeled predicate. `passes_of_fits` proves
  that successful injective assignments for nonempty queries pass the
  size and element-count checks. `matchAtoms_iff` connects the executable
  atom-only matcher to the injective-assignment specification.

* Ring atoms (`Ring.lean`). On a simple undirected graph, `OnCycle n bonds v`
  says some simple path of at least three distinct atoms, consecutive atoms
  bonded, runs from `v` to an atom bonded back to `v`, i.e. a simple cycle
  passes through `v`. `mem_grow` proves that the path enumeration yields
  exactly the simple paths extending a given one (up to the length bound),
  `length_le_of_nodup` bounds a simple path by the atom count, `search_eq`
  shows the early-exit search computes the same answer, and `onCycle_iff`
  proves `onCycle n bonds v = true ↔ OnCycle n bonds v`.

* Cycle bases (`CycleSpace.lean`). Bonds `0 … m-1` are coordinates over
  GF(2); `InSpace bonds x` says every atom has an even number of bonds of
  `x` (the cycle space), `IsRing bonds r` says `r` lists at least three
  distinct atoms, each bonded to the next and the last to the first, and
  `ringVec` is a ring's bond set. `checkBasis` checks every ring, its bond
  set's parity, a spanning forest given as a peeling order (each forest bond
  has an end touched by no later forest bond), that every bond is in the
  forest or in `K`, that there are exactly `|K|` rings (the cycle rank
  `m - n + c`), and that the rings restricted to `K` form a matrix `A` with
  a given `B` satisfying `A·B = I` and `B·A = I`. `checkBasis_sound` proves
  that a passing ring set is a cycle basis: simple cycles, bond sets in the
  cycle space, independent (`Independent`: only the empty selection XORs to
  zero), and spanning (every bond set in the cycle space is the XOR of some
  rings). The forest, the peeling order and `B` are computed by untrusted
  code; only the check is trusted. Minimality (smallest total size) is
  **not** proved.

* Canonical SMILES (`Canon.lean`). A labelled graph has atom labels and
  labelled bonds (undirected, except dative bonds). `IsIso G H f`: `f` maps
  the atoms one-to-one into `H`'s, keeps every label, and carries `G`'s
  bonds exactly onto `H`'s (as a multiset). `checkIso_sound` proves the
  executable check (labels, injectivity, sorted bond keys) implies it;
  `iso_trans` composes isomorphisms; `sameCanon_iso`: if `G → P` and
  `P → H` pass the check, `G` and `H` are isomorphic. So two inputs whose
  canonical strings parse to the same `P` are the same molecule (in the
  modelled labels). The other half, that isomorphic inputs always get the
  same string, is **tested, not proved** (renumberings below).
  `CanonStereo.lean` adds tetrahedral centers `(atom, frame, tag)` (an
  implicit H is the center itself in the frame). Two frames of a center
  agree when one is a permutation of the other and `tag xor parity` is
  equal. `inv_map` (relabelling changes the parity by the number of pairs
  the map reverses) and `flips_perm` (that number does not depend on the
  listing order) give `stereo_trans`, and `sameCanonStereo_iso` extends
  `sameCanon_iso`: equal canonical strings with checked certificates mean
  the same molecule with every tetrahedral configuration kept.
  `CanonEZ.lean` adds double bonds `(a, b, ra, rb, cis)`: whether one chosen
  substituent on each end is on the same side. A match is required on every
  pair of substituents, `ez_trans` composes it, `checkEZ_sound` covers the
  executable check, and `sameCanonEZ_iso` extends
  `sameCanon_iso`: equal canonical strings with checked certificates mean the
  same molecule, with every E/Z configuration of the first kept in the second.
  That direction alone does not rule out an added one (equally long fact
  lists can repeat a fact); `sameCanonEZ_both` takes the certificates of both
  directions, which `graph-check canon` checks, and then neither molecule has
  an E/Z the other lacks. Allene and non-tetrahedral
  stereo are not modelled.

* Orbit pruning (`Orbit.lean`). The canonical search descends into one atom
  per automorphism orbit of the target cell. In a tree model (`kids`, leaf
  string `val`), a `Symmetry` carries children to children and keeps leaf
  strings; `pruned_min` proves that representatives reaching every child by a
  symmetry give the same smallest string as the full tree, and
  `Symmetry.comp` covers orbits joined from several verified pairs. **Not**
  proved: that the Rust automorphism test is right, and that refinement and
  the writer do not depend on atom indices. `graph-check orbit` compares the
  pruned search with every leaf of the unpruned tree (symmetric generated
  molecules and the four corpora); `mutate-orbit.sh` plants two wrong prunes.

* SMARTS matches with bonds (`BondMatch.lean`). A query is a list of atom
  predicates (as in `Screen.lean`) and bonds that are single (`-`), double
  (`=`), any (`~`) or unspecified (`CC`: single or aromatic); a target has
  atoms (atomic number, aromatic flag) and bonds with orders single, double,
  triple or aromatic. `HasMatch` says some injective atom assignment
  satisfies every atom predicate and puts every query bond on a target bond
  whose order it accepts (non-induced). `matchRef` tries every injective
  assignment (`mem_injections` proves the enumeration is exactly those), and
  `matchRef_iff` proves `matchRef Q T = true ↔ HasMatch Q T`.

* SMARTS bond and two-bond-path screen (`BondScreen.lean`). `PreparedQuery`
  sets one bit per query bond whose atoms both imply an element (unordered
  element pair) and one per two-bond path `l - m - r` whose three atoms imply
  elements (middle element, unordered end elements); a target missing any bit
  is answered "no match" without a search. `required_present` proves that
  when a query embeds in a target (injective atom map, atom predicates hold,
  every query bond lands on a target bond in either orientation), every key
  the query requires is among the target's keys; `bits_present` lifts this to
  any hash, so collisions can only let extra targets through.
  `checkEmbedding_sound` proves the certificate checker the harness uses.
  The theorem needs one hypothesis, `Simple`: no atom lists the same
  neighbour twice. It is necessary: `C1N1` parses with two C–N bonds,
  requires an N–C–N path, and the plain matcher still matches it in `C1NC1`,
  where `PreparedQuery` says no. Atomic number 0 (`*` targets, `#0` queries)
  sets no bit on either side.

* SMARTS atom-label screen (`AtomScreen.lean`). `PreparedQuery` also gives
  each query atom a label `(mask, value)`: the fields its top-level
  conjunction pins (element, aromatic flag, charge, hydrogen count, degree;
  branches under `,` and `!` pin nothing), and each target atom a property
  word with every field filled in. For each of eight feature masks a query
  atom whose mask covers the feature requires the key (feature index, value
  under the feature); every target atom offers its keys for all eight. A
  query atom is `Consistent` with a target atom when the pinned fields agree.
  `required_present` proves that if every query atom is consistent with some
  target atom (in particular with its image under any match), every required
  key is offered; `bits_present` lifts this to any hash. That the label is a
  necessary condition of the atom predicate is not proved (the SMARTS
  evaluator is not modelled); it is checked on Rust, below.

* Threshold MCS. `threshold_pair_maximum` proves that the maximum of
  three attained pairwise maxima bounds every candidate valid in at least one
  pair. `rankSize_le_iff` proves that the shared score preserves atom-first,
  bond-second ordering when bond counts are at most 15.

* Reachability pruning. `certificate_contains_growth` shows that a
  checked closure contains every valid growth sequence. The
  `certified_completion_bound` theorem combines that containment with
  injective, label-preserving matching to show that the completion's atom
  count cannot exceed the per-element bound. It assumes valid vertex indices,
  labels in 0..255, and the branch invariants stated in `Growth`.

**Tested (differential, Rust vs. Lean):**

* Edits: each Rust step (`remove_atom`, `with_atom_removed`, `remove_bond`,
  `with_bond_removed`, `renumber_atoms` incl. identity and reversal) is
  compared field by field with the reference applied to the previous Rust
  state, plus the remap table `remove_atom` returns. Inputs: random graphs with
  random side tables, and corpus molecules with extra random side tables.
* MCS (default options, and `complete_rings_only` + `ring_matches_ring_only`
  on G vs G): every returned query must embed into both inputs (the Rust
  matcher's embedding is checked by `checkEmbedding`, so a matcher bug cannot
  hide a bad query); the SMARTS round trip (`mcs_query_to_smarts` →
  `parse_smarts`) must have the same size and embed too. For exhaustive runs:
  the size must reach every verified common subgraph Lean has seen for that
  pair — planted ones (the input itself, a renumbered copy, a random connected
  induced subgraph) and the results of the other runs — and swapping the
  inputs or renumbering either one must not change the size. With a planted
  subgraph `B`, the bounds and `embedding_iso` give MCS(A, B) ≅ B (counted as
  `iso_to_planted`).
  The Rust MCS perceives aromaticity first, so the harness perceives the random
  graphs before it exports them; Lean judges the labels the search compares.

* The exact MCS test uses fixed cases and seeded labelled graph pairs with
  up to six atoms per input. The Lean reference enumerates partial injective correspondences
  with equal element labels and includes every pairwise compatible bond.
  Adding such bonds preserves connectivity and can only improve the
  atom-first, bond-second score. The checker compares both Rust input orders
  with that exact score when a run reports `Exhaustive`. Runs `bonds-ab` and
  `bonds-ba` use `McsObjective::BondCount` (element and exact-order
  comparators) and are compared with the bond-first optimum
  (`NON_OPTIMAL_BONDS`). It also exercises
  the limited outcome, where it checks connectivity and embeddings.
  2026-12-16: 3 seeds × 5,000 pairs, 67,016 exhaustive runs (about a third
  bond-first), 0 failures. `mutate-mcs-prune.sh` plants three bugs in
  `mcs.rs`, each caught: the frontier atom always excluded (#1371), the bond
  objective excluding it too, and a bond-count bound that prunes a branch
  one bond better than the best.
  The reduced #1371 fixture yields 3 atoms and 2 bonds with the pre-fix
  Rust search in the first order. The Lean reference and fixed search yield
  4 atoms and 3 bonds.

* SMARTS screen fixtures and seeded cases use unbonded queries made from
  element numbers, symbols, aromaticity, wildcard, and Boolean operators.
  Lean computes whether a match exists and compares it with both Rust
  matcher APIs. It also compares the public required-element and
  target-element presence masks, including wildcard targets with atomic
  number zero. For SMARTS with bond predicates, dropping the bonds still
  gives a necessary atom assignment, so the size and count argument applies
  wherever the atom predicates have the modeled semantics.

* Threshold MCS. Four fixed inputs and 128 seeded triples of connected
  labelled graphs (up to six atoms per input) exercise all six input orders.
  For each nonempty result Lean checks a connected query and embeddings in at
  least two inputs. The proven pairwise reference supplies the mathematical
  optimum, and a checked-in baseline records the Rust result sizes for all
  792 exhaustive runs. On this corpus 301 exhaustive runs produce a smaller
  answer than the mathematical optimum. This includes `N`, `CC`, `CC`,
  where the result is empty even though `CC` appears twice. RDKit 2026.09.3
  has the same result for that fixed example. The count is reported separately,
  while invalid embeddings, results above the reference and changes to the
  baseline fail the test. A search-node limit additionally exercises partial
  results. A temporary mutation requiring matches in all three inputs produced
  341 baseline mismatches.
* Reachability bounds. A test-only trace compares 520 constructed branch
  states and up to 4,096 states collected during actual MCS searches with a
  Lean closure and class-count reference. The checker verifies a closure
  certificate independently for each state. Fixed constructed cases exercise
  63, 64 and 65 atoms and a vertex reached through an alternate path after a
  direct frontier edge was excluded. A temporary mutation that incorrectly
  excludes that vertex fails the fixed case (Rust bound 2, Lean bound 3).
  Both the single-word and multiword paths are exercised.

* Ring atoms. `graph-check ring-atoms` takes the atoms Rust's
  `find_matches` returns for `[R]` and for `[!R]` and checks, atom by atom,
  that ring atoms (by `onCycle`) are exactly the `[R]` ones and the others
  exactly the `[!R]` ones (false positives and false negatives counted
  separately), and that `PreparedQuery` finds a match for each query
  exactly when some atom qualifies. Both Rust paths are exercised: the
  bridge-based flags (graphs built without SMILES ring closures, fused
  SMILES) and the fast path for SMILES with exactly one ring closure.
  Inputs: 14 fixed cases (chain, branched chain, single ring, ring with
  substituents, fused, spiro, bridged, two rings joined by a chain and by a
  single bond, ring–atom–ring written with closures, cubane, macrocycle with
  a tail, two components, aromatic fused with a tail), seeded random sparse
  graphs of up to 10 atoms (only single bonds), and ChEMBL / RDKit-split
  molecules of up to 24 atoms with only ordinary covalent bonds.
  `mutate-ring-atoms.sh` answers `[R]` with the 2-core instead; the chain
  atoms joining two rings (`C1CC1CCCC1CC1` atoms 3–5, `C1CC1CC2CC2` atom 3)
  are then accepted and the run fails, while every other fixed case passes.

* Cycle bases. `graph-check cycle-basis` reads, per molecule, the
  ring-eligible bonds (single, double, triple, quadruple, aromatic, up,
  down: the graph `find_sssr` works on) and the rings of both
  `find_sssr` (the production SSSR) and `find_sssr_horton_reference`, builds
  the certificate (union-find forest, leaf peeling, Gauss-Jordan inverse
  over GF(2)) and requires `checkBasis` to accept. Failures are `NOT_RING`,
  `NOT_IN_SPACE`, `NOT_BASIS` (ring count differs from the cycle rank, or
  the rings are dependent) and `CHECK_FAILED`. Inputs: 16 fixed cases
  (fused, spiro, bridged, norbornane, adamantane, cubane, K4, pyrene, two
  components, macrocycle, rings through zero-order and dative bonds),
  seeded random graphs of up to 12 atoms from trees to dense graphs (some
  zero-order bonds), and ChEMBL / RDKit-split molecules of up to 30 atoms.
  `mutate-cycle-basis.sh` plants three bugs in
  `crates/chematic-perception/src/sssr/basis.rs`, each of which must be
  caught. `rdkit_sssr` (the port of RDKit 2026.03's Figueras search used for
  RDKit ring order) is not checked: like RDKit 2026.03 it can return fewer
  rings than the cycle rank on dense cages (`CC1C23CC14C2C34`: 3 rings,
  rank 4; RDKit 2026.09 returns 4).

* Canonical SMILES. For each molecule and three (fixtures: eight) random
  renumberings, which also shuffle the bond list and the written direction
  of undirected bonds, the harness writes
  `canonical_smiles_with_atom_order`, parses the string back to `P`, and
  exports both graphs with the writer's atom order. `graph-check canon`
  requires both certificates (`G → P` and `P → G`) to pass `checkIso`
  (`NOT_ISO_G_TO_P`, `NOT_ISO_P_TO_G`) and every renumbering of one molecule
  to give the same string (`NOT_INVARIANT`), and the tetrahedral centers
  to pass `checkStereo` both ways (`NOT_STEREO_G_TO_P`, `NOT_STEREO_P_TO_G`).
  Atom labels: element, charge, total hydrogens, isotope, aromatic flag;
  bond labels: order (dative bonds keep their direction). Centers are read
  from the chirality tag and the stored neighbour frame (with the SMILES
  reader's trivalent-N ring-closure convention undone). The specified double
  bonds of `G` and `P` go through `checkEZ` both ways (`NOT_EZ_G_TO_P`,
  `NOT_EZ_P_TO_G`). Molecules with allene or non-tetrahedral stereo are
  skipped. Stereo molecules
  are renumbered with `renumber_atoms` (which remaps the frames), others are
  rebuilt with the bond list shuffled too. Inputs: 30 fixtures (tetrahedral
  centers, E/Z, and tie-heavy ones: benzene, cubane,
  adamantane, prism, two identical components, …), seeded random molecules
  of up to 9 atoms (C/N/O/S, some charges and double bonds; graphs that
  break valence rules are skipped, they have no SMILES that parses back),
  seeded random
  acyclic alkenes with `/` `\`, and molecules of up to 80 atoms from ChEMBL, the RDKit split,
  the stress corpus and the rdkit-js 10k set. `mutate-canon.sh` writes from
  plain Morgan ranks (ties then follow input order), drops `+1` charges,
  keeps a marker that adds E/Z, writes no `/` `\`,
  writes stored chirality tags without correcting them for the written
  neighbour order, and writes `@` as `@@`; all four are caught.

* SMARTS matches with bonds. `graph-check smarts-match` runs `matchRef` and
  compares it with three Rust answers, all with no visit budget:
  `has_match_with_config` on the target as given, and
  `has_match_perceived` and `PreparedQuery::has_match_perceived` on the
  RDKit-parity perceived target, which the harness exports as well (the
  perception itself is taken as input, not verified). False positives and
  false negatives are counted separately per matcher. Inputs: 17 fixed
  cases (unspecified bond vs single, double, triple and aromatic; single vs
  aromatic; any vs triple and aromatic; double in either direction; a Kekulé
  benzene, which matches `C=C` as given but not after perception; a chain
  in a three-ring; branches; repeated elements with and without a 4-chain;
  wildcards) and seeded random cases with up to 4 query and 6 target atoms
  (C/N/O/Cl/`*`, all four bond orders, aromatic flags; two thirds of the
  queries are planted from the target with random bond predicates).
  `mutate-smarts-match.sh` lets an unspecified bond also match a double bond;
  the fixed case `CC` vs `C=C` then reports a false positive for all three
  matchers.

* SMARTS bond and two-bond-path screen. `graph-check screen-bonds` recomputes
  the bits from the exported graphs with the proved key functions and the
  same `u32` hash as `prefilter.rs`, and requires Rust's
  `query_bond_path_signature` and `target_bond_path_signature` to be exactly
  those bits, on both sides. When the plain matcher's first embedding passes
  `checkEmbedding` and the query is `Simple`, the theorem says Rust's query
  bits must be among its target bits (`SCREEN_DROPS_MATCH` otherwise).
  `PreparedQuery::has_match_perceived` must also agree with the unprepared
  `has_match_perceived`, which uses no bit screen (`PREPARED_DIFFERS`; a
  Rust-vs-Rust check, not proved). Inputs: 18 fixed cases (C–N–O with the
  target read in either direction, inside a chain and a ring; three- and
  four-way branches; repeated elements; wildcard ends and middles; `#0`;
  same-element `or`; ring closure; two cases that must not embed), random
  graphs of up to eight C/N/O/Cl/`*` atoms with planted or unrelated queries
  (bond orientation and atom order shuffled), and ChEMBL / RDKit-split
  molecules with planted queries of up to eight atoms.
  `mutate-screen-bonds.sh` makes only the target side keep the direction a
  path is read in. The fixed case `CNO` query vs `ONC` target then fails with
  `TARGET_BITS`, `SCREEN_DROPS_MATCH` and `PREPARED_DIFFERS`; the opposite
  direction (`ONC` query vs `CNO` target) does not, which is why both are
  fixed cases.

* SMARTS atom-label screen. `graph-check atom-screen` recomputes the
  atom-label bits from Rust's exported labels and property words with the
  proved key functions and the same `u64` hash as `prefilter.rs`, and
  requires `query_atom_label_signature` and `target_atom_label_signature` to
  be exactly those bits (`QUERY_BITS`, `TARGET_BITS`); the feature masks must
  equal the Lean list. For every target atom the predicate of each query atom
  accepts on its own (a one-atom query run by the Rust matcher), the label
  must be `Consistent` with the target's property word
  (`LABEL_NOT_NECESSARY`). This is the hypothesis of the theorem, so when the
  query embeds (its first match uses accepted pairs only), Rust's query bits
  must be among its target bits (`SCREEN_DROPS_MATCH`), and `PreparedQuery`
  must agree with the unprepared matcher (`PREPARED_DIFFERS`). Inputs: 22
  fixed cases (negative and +2 charges, `+0`, H counts with explicit and
  isotopic H neighbours, degree, aromatic and aliphatic symbols, wildcard
  targets, a contradiction, `,` and `!` that pin nothing, all fields at
  once, two-atom queries), random queries of up to four atoms built from 16
  small targets (1–4 primitives joined by `&` or `;`, sometimes an `,`
  alternative, non-label primitives such as `R`, `X2`, `v4`, values exact or
  jittered, and atoms of one target screened against another), and ChEMBL /
  RDKit-split molecules with planted queries of up to six atoms.
  2026-12-16: 40,044 generated and 7,000 real cases (23,422 embedding, 10,872
  rejected by the bits), 438,600 accepted atom pairs, 0 failures.
  `mutate-atom-screen.sh` plants three bugs, each caught: `[H<n>]` pins the
  degree field, target hydrogen counts leave out explicit H neighbours, and a
  query requires a key for a feature its mask covers only in part.

**Not covered:** chemistry of the edits (valence, implicit H, whether a frame
still describes the same parity after a neighbour is removed); threshold optimality outside the tested triples; the Rust
implementation itself (it is tested, not proved); MCS optimality for inputs larger than six atoms or non-default options; MCS
options other than the two listed; connectivity of the larger witnesses is
checked by an unproved executable check; higher-level edits (`delete_substructs`, `replace_substructs`, CDXML
document edits). The SMARTS differential cases cover the listed atom predicates
and leave recursive queries, rings, and stereochemistry to their existing tests.

Verdicts that fail the run: edit `MISMATCH`, `BAD_INPUT`; MCS `INVALID_EMBEDDING`,
`NO_EMBEDDING`, `SMARTS_*`, `NOT_SIMPLE`, `UNDERSIZED`, `NOT_INVARIANT`,
reachability `REACH_MISMATCH`, `REACH_CERTIFICATE`; and for exact cases `NON_OPTIMAL`, `NON_OPTIMAL_BONDS`, `DISCONNECTED`, `UNSUPPORTED_QUERY` and
`INVALID_DEFAULT_QUERY`. Screen failures report `SCREEN_MATCH`,
`REQUIRED_MASK`, `PRESENCE_MASK` or `BAD_INPUT`; bond-screen failures report
`QUERY_BITS`, `TARGET_BITS`, `NO_EMBEDDING`, `FIXTURE`, `SCREEN_DROPS_MATCH`,
`PREPARED_DIFFERS` or `BAD_INPUT`; match failures report `FALSE_POSITIVE`,
`FALSE_NEGATIVE` (with the matcher name) or `BAD_INPUT`; ring failures report
`FALSE_RING`, `MISSED_RING`, `NOT_R`, `PREPARED_R`, `PREPARED_NOT_R` or
`BAD_INPUT`.
Runs that hit the search-node limit are only checked for validity.

## Running

```sh
formal/graph/run.sh                                  # needs lake (elan) and cargo
GRAPH_EDIT_CASES=20000 GRAPH_MCS_CASES=1000 formal/graph/run.sh   # quicker
# GRAPH_MCS_EXACT_CASES sets the random small-graph pair count (default 512).
# GRAPH_SCREEN_CASES sets the random SMARTS case count (default 4096).
# GRAPH_SCREEN_BOND_CASES sets the random bond-screen case count per seed (default 100000).
# GRAPH_SMARTS_MATCH_CASES sets the random bonded-SMARTS case count per seed (default 100000).
# GRAPH_RING_CASES sets the random ring-atom graph count per seed (default 100000).
# GRAPH_CYCLE_CASES sets the random cycle-basis graph count per seed (default 3000).
# GRAPH_CANON_CASES sets the random canonical-SMILES molecule count per seed (default 5000).
# GRAPH_MUTANT=0 skips the mutation checks.
```

## Results (2026-11-29, Lean 4.29.1)

* Canonical SMILES (2026-12-16): 7,088 random and fixed molecules (2
  seeds, 28,552 strings) and 19,050 corpus molecules (76,200 strings,
  35,872 tetrahedral centers): every string parses back to a graph
  certified isomorphic to its input with every tetrahedral configuration
  kept, every renumbering gives the same string, **0 failures**. 2,400
  corpus inputs share a string with another input (duplicates across
  corpora); all are certified isomorphic. All four mutants are caught. Adds
  about 15 s plus four incremental rebuilds of `chematic-smiles`.

* Cycle bases (2026-12-16): 6,032 random graphs and fixed cases (2 seeds)
  and 5,105 corpus molecules of up to 30 atoms; 22,274 ring sets (SSSR and
  Horton reference), 68,878 rings, every set certified as a cycle basis,
  **0 failures** (a one-off run up to 60 atoms, 10,258 molecules, also
  passed). The three mutants are caught. Adds about 1 minute plus three
  incremental rebuilds of `chematic-perception`.

* Ring atoms (2026-12-11): 300,042 random graphs and fixed cases (1,650,010
  atoms, 444,311 ring atoms) and 3,256 corpus molecules of up to 24 atoms
  (62,251 atoms); a one-off run up to 30 atoms (5,105 molecules, 112,701
  atoms) also passed. `[R]` false positives 0, false negatives 0; `[!R]` and
  `PreparedQuery` agree. The 2-core mutant is caught. Adds about 25 s plus
  one incremental rebuild.

* SMARTS matches with bonds (2026-12-11): 300,051 cases (3 seeds × 100,000
  + 17 fixed; 176,050 plain matches; about 5 % of targets change under
  perception). False positives / false negatives: plain 0 / 0, perceived
  0 / 0, `PreparedQuery` 0 / 0. The mutant is caught. Adds about 10 s plus
  one incremental rebuild.

* SMARTS bond and two-bond-path screen (2026-12-11): 300,054 generated cases
  (3 seeds × 100,000 + 18 fixed; 251,622 with an embedding, 17,725 rejected
  by the bits) and 7,000 ChEMBL / RDKit-split molecules: Rust bits equal the
  Lean reference on both sides, **0 mismatches**. The mutant above is caught.
  These steps add about 16 s to `run.sh`, plus one incremental rebuild of
  `chematic-smarts` for the mutant (7 s locally).

* Edits: about 950 k Rust edit steps (300 k random cases, 11 k corpus
  molecules): **no mismatch**.
* MCS: **real bug found.** The atom-objective search could return an
  `Exhaustive` MCS smaller than a common substructure Lean had verified, and
  MCS(A, B) ≠ MCS(B, A) in size: 346 of 20 k random pairs, and 4 of 1,778
  consecutive ChEMBL accuracy-corpus pairs (≤30 heavy atoms). Cause: a frontier
  atom was excluded for the rest of a branch although, with non-induced
  matching, it can still join later through another atom. Fixed in #1371;
  with the fix every run above passes. Molecule-vs-itself and planted-subgraph
  runs on the corpus never failed, so MCS(G, G) ≅ G held throughout.
* Mutation check: the edit checker catches each of five injected bugs within
  20 k cases — `remove_bond` not shifting bond directions (the bug a comment in
  `remove_bond` records), `remove_atom` keeping the removed neighbour in a
  stereo frame, `with_atom_removed` dropping unspecified marks, `renumber_atoms`
  not remapping direction anchors, `remove_bond` keeping emptied stereo
  groups. Emitting MCS query bonds that are not common to both inputs is
  caught as `NO_EMBEDDING`; the original MCS search bug as `UNDERSIZED`.
