# Chematic extension plan: review snapshot, 2026-12-09

This is a review aid for the oxidane/MolNova-inspired P0–P6 plan. It describes
open pull requests as of 2026-12-09 06:12 JST, not functionality already
merged or released. The PRs include independent work and stacked changes;
individual PR descriptions contain their exact scope, validation and limits.
A green individual PR does not establish that all of the branches compile
when combined. The status and CI results will change after this snapshot.

## Pull requests by plan area

| Area | Pull requests |
| --- | --- |
| P0: correctness, release and measurements | [#1793](https://github.com/kent-tokyo/chematic/pull/1793), [#1794](https://github.com/kent-tokyo/chematic/pull/1794), [#1797](https://github.com/kent-tokyo/chematic/pull/1797), [#1802](https://github.com/kent-tokyo/chematic/pull/1802), [#1803](https://github.com/kent-tokyo/chematic/pull/1803), [#1815](https://github.com/kent-tokyo/chematic/pull/1815), [#1818](https://github.com/kent-tokyo/chematic/pull/1818), [#1821](https://github.com/kent-tokyo/chematic/pull/1821), [#1823](https://github.com/kent-tokyo/chematic/pull/1823), [#1824](https://github.com/kent-tokyo/chematic/pull/1824) |
| P1: normalization and scaffold split | [#1767](https://github.com/kent-tokyo/chematic/pull/1767), [#1768](https://github.com/kent-tokyo/chematic/pull/1768), [#1807](https://github.com/kent-tokyo/chematic/pull/1807) |
| P2: trajectory model, alignment and periodic geometry | [#1770](https://github.com/kent-tokyo/chematic/pull/1770), [#1771](https://github.com/kent-tokyo/chematic/pull/1771), [#1784](https://github.com/kent-tokyo/chematic/pull/1784), [#1785](https://github.com/kent-tokyo/chematic/pull/1785), [#1786](https://github.com/kent-tokyo/chematic/pull/1786), [#1795](https://github.com/kent-tokyo/chematic/pull/1795), [#1799](https://github.com/kent-tokyo/chematic/pull/1799), [#1800](https://github.com/kent-tokyo/chematic/pull/1800), [#1801](https://github.com/kent-tokyo/chematic/pull/1801), [#1812](https://github.com/kent-tokyo/chematic/pull/1812), [#1822](https://github.com/kent-tokyo/chematic/pull/1822) |
| P3: trajectory formats and conversions | [#1772](https://github.com/kent-tokyo/chematic/pull/1772), [#1773](https://github.com/kent-tokyo/chematic/pull/1773), [#1774](https://github.com/kent-tokyo/chematic/pull/1774), [#1783](https://github.com/kent-tokyo/chematic/pull/1783), [#1787](https://github.com/kent-tokyo/chematic/pull/1787), [#1790](https://github.com/kent-tokyo/chematic/pull/1790), [#1806](https://github.com/kent-tokyo/chematic/pull/1806), [#1814](https://github.com/kent-tokyo/chematic/pull/1814), [#1816](https://github.com/kent-tokyo/chematic/pull/1816), [#1817](https://github.com/kent-tokyo/chematic/pull/1817) |
| P4: surfaces, volumes and Playground | [#1776](https://github.com/kent-tokyo/chematic/pull/1776), [#1777](https://github.com/kent-tokyo/chematic/pull/1777), [#1778](https://github.com/kent-tokyo/chematic/pull/1778), [#1780](https://github.com/kent-tokyo/chematic/pull/1780), [#1788](https://github.com/kent-tokyo/chematic/pull/1788), [#1789](https://github.com/kent-tokyo/chematic/pull/1789), [#1805](https://github.com/kent-tokyo/chematic/pull/1805), [#1811](https://github.com/kent-tokyo/chematic/pull/1811), [#1813](https://github.com/kent-tokyo/chematic/pull/1813) |
| P5: spatial search, RDF, molecular features | [#1779](https://github.com/kent-tokyo/chematic/pull/1779), [#1781](https://github.com/kent-tokyo/chematic/pull/1781), [#1782](https://github.com/kent-tokyo/chematic/pull/1782), [#1791](https://github.com/kent-tokyo/chematic/pull/1791), [#1792](https://github.com/kent-tokyo/chematic/pull/1792), [#1796](https://github.com/kent-tokyo/chematic/pull/1796), [#1808](https://github.com/kent-tokyo/chematic/pull/1808), [#1809](https://github.com/kent-tokyo/chematic/pull/1809), [#1810](https://github.com/kent-tokyo/chematic/pull/1810) |
| Cross-cutting: optional Python/WASM bindings | [#1820](https://github.com/kent-tokyo/chematic/pull/1820) |
| P6: conditional comparison and assessment | [#1798](https://github.com/kent-tokyo/chematic/pull/1798), [#1804](https://github.com/kent-tokyo/chematic/pull/1804) |

The common-frame force addition and several independent adapters conflict at
the source-contract level, even where Git has no textual conflict. Draft
[#1812](https://github.com/kent-tokyo/chematic/pull/1812) contains the tested
integration patch against a **temporary combined snapshot**, not main. Drafts
[#1816](https://github.com/kent-tokyo/chematic/pull/1816) and
[#1817](https://github.com/kent-tokyo/chematic/pull/1817) build on that patch.
Review the actual prerequisite PRs and apply the small compatibility patches
when the accepted changes are combined; do not merge the temporary snapshot
into main as a shortcut. Other PRs also have explicit base branches and should be
reviewed in dependency order.

## Review dependencies

An arrow indicates the explicit PR base as checked at this snapshot. Review
and integrate only accepted prerequisites; the actual branches and mergeability
can change. A branch name beginning with `codex/` below is not itself a PR.

- Scaffold: #1767 → #1807. Normalization #1768 is independent.
- Trajectory core #1770 branches to #1771, #1772, #1773, #1784, #1800 and
  #1801. From #1771: #1782 → #1810, #1786 → #1796 and #1808 → #1809,
  plus #1785 and #1822. From #1772: #1774 → #1790 → #1806, #1774 → #1814,
  and #1783 → #1795. From #1773: #1787. From #1784: #1799.
- Surface: #1776 → #1778 → #1780 and #1776 → #1805 → #1811 → #1813.
  MRC #1777, PHI #1788 and XSF #1789 are independent roots.
- Spatial #1779 → #1791. #1781 and #1792 are independent roots.
- 3D evaluation: #1803 → #1818 → #1821 → #1823 → #1824.
- Draft #1812 uses `codex/trajectory-integration-snapshot`, not main; #1816
  and #1817 use #1812 as their base. Draft #1820 uses the separate
  `codex/bindings-optional-snapshot`. These snapshots are review aids, not
  merge targets. Apply accepted fixes to the actual reviewed combination.

As of this check, all 55 listed work PRs were open; four are drafts (#1812,
#1816, #1817, #1820). GitHub reported #1816 and #1817 mergeability as unknown
at observation time. The unrelated formal-verification PR #1769 is excluded.
The table and counts are a snapshot, not CI or acceptance guarantees.

## Integration checks and limits

- A local, unpushed audit tree combined current main `92d13e76`, the optional
  bindings and representative trajectory, scaffold, normalization and surface
  branches. It also combined MRC/PHI/XSF. Python and WASM builds and focused
  tests passed; the format readers agreed for one synthetic XSF/PHI grid.
  Generated binding inventory and Python/CLI source conflicts were resolved in
  the audit tree. A shared Cargo target produced stale dependencies during one
  wheel build; force rebuilding or an isolated target is needed to reproduce
  reliably. These are not tests of the final merged source or published build.
- #1811 corrected signed-volume cancellation for translated meshes; #1813's
  analytic convergence test passed with that fix in the local audit. DCD
  control headers and XTC source precision are now exposed by the respective
  readers and indices. The metadata integration patch is in draft #1812.

## Open acceptance work

- The 32 Cleanup `chemical_difference` residuals were adjudicated on
  2026-12-09 against RDKit 2026.09.3 with fixed conservation and fixed-point
  criteria: 0 chematic defects, 8 non-conserving RDKit outputs, 16 RDKit
  outputs that change on a second Cleanup, and 8 accepted charge-placement
  divergences. No code change. [Record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/cleanup47-rdkit-2025-2026-12-09/README.md#adjudication-of-the-32-rows-2026-12-09)
- The 210-reference 3D comparison and shared MMFF scorer remain exploratory.
  A later preregistered 100-structure stereochemistry selection screened
  specified tracked trees and the RDKit Book for known connectivity; it cannot
  rule out untracked or private prior exposure. The fixed 3DCS source has
  perturbed theoretical coordinates, not experimental reference poses.
  Both arms converged on the selected set under the recorded protocol; the
  evaluation used a shared RDKit scorer. [#1803](https://github.com/kent-tokyo/chematic/pull/1803),
  [#1818](https://github.com/kent-tokyo/chematic/pull/1818),
  [#1821](https://github.com/kent-tokyo/chematic/pull/1821),
  [#1823](https://github.com/kent-tokyo/chematic/pull/1823)
- Process peak RSS was measured on that selected set: the median was
  50,380,800 bytes for the published chematic 1.3.3 wheel and 73,605,120 for
  RDKit 2025.09.3. These include Python and package loading and are one run
  per structure on one macOS arm64 host. They are not algorithm-only memory,
  repeatability evidence or a general ranking. [#1824](https://github.com/kent-tokyo/chematic/pull/1824)
- McSplit has not met the agreed exactness and hard-input speed gates; no
  production backend was adopted. MØD GML remains conditional on a real
  workflow and pinned independent fixtures. [#1804](https://github.com/kent-tokyo/chematic/pull/1804),
  [#1798](https://github.com/kent-tokyo/chematic/pull/1798)
- Local development WASM and the Playground were exercised in headless
  Chrome, Firefox and Playwright WebKit, including a 390×844 emulated viewport.
  The published 1.3.4 package then matched Node exactly in the Safari 27.0.1
  application on an Apple M4 Mac ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/safari-published-wasm-2026-12-10/README.md));
  iOS and other physical devices remain unverified. [#1780](https://github.com/kent-tokyo/chematic/pull/1780),
  [#1820](https://github.com/kent-tokyo/chematic/pull/1820)
- The optional Python/WASM dependency policy is implemented in a draft against
  a temporary integration snapshot; it still needs review and incorporation.
  One fixed optimized-WASM size comparison is evidence about size, not full
  release validation. [#1815](https://github.com/kent-tokyo/chematic/pull/1815),
  [#1820](https://github.com/kent-tokyo/chematic/pull/1820)
- XTC, TRR and DCD reads were re-measured on 50,000-atom, 400-frame files with
  moving coordinates, cold and warm cache, against MDAnalysis and mdtraj
  ([record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/trajectory-scale-2026-12-09/README.md)).
  TRR/DCD are faster than both; XTC decoding is on par. The new header-only
  `XtcIndex::scan` builds the XTC index in 0.045 s instead of 1.18 s, making
  index plus random reads faster than MDAnalysis. One host and one coordinate
  model; not general scaling. Formats,
  surface topology and DelPhi/MRC support have explicit subsets and limitations
  in the individual PRs. No single test or benchmark proves full compatibility.
- Published-channel checks cover the observed artifacts and endpoints only;
  they are not full cross-platform release qualification. Several CI checks
  were still pending at this snapshot. Review and validate the actual merged
  source and delivery artifacts before treating the plan as complete.
