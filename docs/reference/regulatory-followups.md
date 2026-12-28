# Regulatory follow-ups: phases 3–7

This is the bounded continuation of the regulatory/SDS library plan, on top
of PR #2584. The goal is working library APIs and reviewable English PRs for
all five remaining library phases. An SDS authoring or management application
(phase 8) and legal-compliance assurance remain outside this repository.

## Acceptance ledger

| Phase | Required deliverable | Acceptance evidence | State |
|---|---|---|---|
| 3 | Source-attributed 安衛法, 毒劇法 and 化審法 screening; per-entry effective intervals and amendment history | Real official-source imports, preserved legal scope, date-boundary and missing-data tests, local lookup through bindings | Implemented; validation below |
| 4 | Independent `chematic-ghs`; acquire and normalize published classifications, pictograms, H/P codes and reasons for no classification | Locally acquired source facts, conflict/unknown-class handling, distinction between published classification and prediction, offline lookup | Implemented; validation below |
| 5 | Independent `chematic-sds`; structured 16-section document input/output and consistency validation | JSON roundtrip, section/identity/composition/GHS/provenance cross-checks, measured/predicted/missing value distinction | Implemented; validation below |
| 6 | Mixture concentration intervals, explicit group membership, salt/hydrate/isomer scope, exclusions and four applicability statuses | Inclusive/exclusive threshold boundaries, aggregate group contributions, unknown scope/exclusion behavior, no definitive negative from absent data | Implemented; validation below |
| 7 | EU REACH/CLP, US TSCA, CN IECSC and KR K-REACH source adapters and dated screening | Real official-source material or explicitly licensed local source import, source-specific identifiers/flags/conditions, effective-period and incomplete-inventory tests | Implemented; validation below |

## Delivery and data rules

- Preserve the existing v1 JP 化管法 API and snapshot. Add versioned models for
  broader legal lists, instead of relabelling every regime as PRTR Class I/II.
- Every association and application rule needs an attributable source and
  effective interval. A retrieval date is not an invented historical date.
- Store source terms and explicit redistribution permission separately from
  code licensing. Do not bundle ECHA convenience databases or general CHRIP
  CAS exports when their terms do not authorize redistribution. A local import
  adapter must state which rights the caller needs and must never silently
  fetch or publish their data.
- Absence, confidential inventory entries, unknown group membership, unknown
  exclusions and future amendments must stay visible in results.
- Use official data for integration evidence and clearly labelled synthetic
  fixtures for algorithm boundaries. No synthetic chemical facts may appear
  in a bundled production catalog.
- All routine lookup, SDS validation and mixture screening remain offline.
  Any acquisition is an explicit maintainer/caller action.
- Verify Rust, Python, CLI and WASM compilation/exports at the actual delivery
  surface. Publish PRs at tested phase boundaries; retain the complete ledger
  until every deliverable is implemented and its evidence is recorded.

## Current dependency

PR #2584 supplies the initial crate and 化管法 snapshot. Its facade-format
failure was repaired separately without integrating main. Follow-up PRs
must declare the dependency while it is open and avoid redundant CI pushes.

## Phase 3 validation

- Five archived official sources: ISHL 2,703 entries/revisions, CSCL 68 current
  and 64 previous-edition entries, PDSCL designation order 456 entries and act
  schedules 129 entries. All 3,420 entries pass independent source fidelity
  checks; e-Gov sources retain legal wording and never infer CAS mappings.
- Rust: 9 registry tests, 8 original catalog tests and a doctest pass.
- CLI: 3 regulatory integration tests pass.
- Installed macOS arm64 CPython 3.13 wheel: 11 regulatory and 9 resolver tests
  pass. Third-party pytest plugin autoload is disabled for the local environment.
- Source-verifier negative controls pass; formatting, clippy, stubs, refactor
  budget, unsafe boundary and WASM facade compilation pass.
- CSCL existing-chemical, monitoring and priority-assessment inventories are
  not claimed by the class I/II specified-substance source adapter.

## Phase 4 validation

- Independent GHS crate and Python/CLI/opt-in WASM bindings; no implicit
  network access or bundled third-party GHS database. Explicit acquisition
  and XLSX/HTML import retain source terms, edition bounds and qualifiers.
- Locally acquired real NITE sources: 3,476 bulk records × 35 endpoints,
  plus two HTML records with published H/P wording, pictograms and multiple
  qualified signal words. All 121,730 endpoint rows passed independent
  ZIP/XML/row-scoped HTML fidelity checks and negative controls.
- Portable tests use original synthetic QA data only. Real-source tests are
  explicitly enabled with `SCHEMATIC_GHS_NITE_DIR`; they do not redistribute
  the database. Default catalog is empty; absence is never a safety claim.
- Rust, installed Python wheel, CLI and actual feature-enabled WASM/Node
  artifacts are exercised locally. Source acquisition was also exercised on
  ethanol/sulfuric-acid records separate from the fidelity corpus.

## Phase 5 validation

- Independent `chematic-sds` interchange schema with sixteen numbered sections,
  supplier/emergency contacts, attributable facts, explicit information states,
  concentration basis/ranges, property methods and published GHS evidence.
- Cross-checks retain all errors/warnings for identity, composition feasibility,
  source references, conflicting qualified GHS evidence and supplied regulatory
  assertions. Ingredient classifications never silently become product hazards.
- Original synthetic QA fixtures exercise Rust roundtrip and negative controls,
  installed Python, CLI exit behavior and real feature-enabled WASM/Node exports.
- This is a structural/consistency validator, not complete national SDS standard
  validation or an authoring/management application. It never fills missing text.

## Phase 6 validation

- Exact decimal percent intervals and inclusive/exclusive boundaries; explicit
  group memberships, salt/hydrate/isomer relationships, equivalent-mass factors,
  composition completeness, required/exempting facts and source references.
- All four statuses are exercised, with conflicts/straddling ranges separated
  from missing information. Per-rule negatives never mean universal clearance.
- 649 real e-Gov PRTR/SDS product rules: 23 special 0.1% thresholds and 25
  equivalent-mass bases, independently checked against archived Act/order text.
  All four statutory product exclusions survive; group membership is reviewed
  input, never inferred from a CAS hit. A date after verification is calculated
  without a conclusion.
- Rust mixture and existing registry/catalog/SDS tests, installed Python,
  CLI and actual WASM/Node bindings verify behavior at delivery surfaces.
- SDS composition export leaves identity forms, memberships, relationships,
  factors and product facts unresolved for subsequent explicit review.

## Phase 7 validation

- Explicit local adapters for EPA TSCA ZIP (both tables), Korean existing-chemical
  annexes 1/2 XLSX, IECSC 2013 public/generic baseline and both 2026-40 PDF
  supplements, CLP Annex VI Table 3 and REACH Annexes XIV/XVII main entries.
  No foreign source database is redistributed. Edition/coverage limitations
  and caller-reviewed source rights are recorded in the source guide/receipt.
- Exact reusable indexes distinguish EC, CLP index, KE, accession, PMN, serial
  and entry identifiers. Rust, Python, CLI and actual WASM/Node bindings retain
  candidates, conflicts, inactive/deleted/confidential flags and raw conditions.
- Real locally acquired sources cover 181,993 evidence rows. Independent
  CSV/ZIP/XML checks cover every EPA/Korean field/row; separate Poppler PDF
  extraction checks identifiers/raw columns and selected shared conditions.
  This is bounded source fidelity, not independent legal interpretation.
- Rust real-source integration, portable fixtures, five importer/acquisition
  negative controls and installed-wheel/CLI/WASM tests pass. The final
  cross-phase wheel suite covers 33 tests; actual opt-in WASM/Node has five.
- Final SDS audit also rejects excess concentration precision before floating-
  point parsing, preserves exact nine-decimal mixture export and validates
  supplied references even for unavailable property records.

## Completed library boundary

Phases 1–7 have reviewable stacked PRs; no phase 8 application is created here.
Future source maintenance and new editions remain ongoing work rather than a
promise of current/full legal coverage. The source receipt and supported-format
contracts define the exact delivered scope. None of these APIs guarantees law
conformity or generates unsupported safety advice.
