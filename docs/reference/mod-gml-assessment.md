# MØD GML reaction rules: adoption assessment

Status: investigate interoperability; do not claim general import or execution
support. This assessment was made on 2026-12-09 JST against source
`e98b6f1e` and the published examples linked below. It is not a compatibility
or user-demand survey of all projects.

## Existing usage

[MØD's format specification](https://jakobandersen.github.io/mod/formats/index.html#rule)
defines rules using `left`, `context`, and `right` graph fragments. It also
describes string or term labels and constraints such as `constrainAdj` and
`constrainLabelAny`. The interpretation of the overlapping fragments matters;
a parser must not treat the three sections as independent complete molecules.

[2PathTerpenes](https://github.com/waldeyr/2PathTerpenes/tree/9a8a1d9ba85daf5a5b632207422bf2bd7d99d50b)
provides a public application using MØD rule files. Its pinned
[1,2-hydride shift](https://github.com/waldeyr/2PathTerpenes/blob/9a8a1d9ba85daf5a5b632207422bf2bd7d99d50b/rules/common_1-2_H_shift.gml)
uses an explicit hydrogen vertex and changes carbon charge labels and bonding.
Its [ring-closure rule](https://github.com/waldeyr/2PathTerpenes/blob/9a8a1d9ba85daf5a5b632207422bf2bd7d99d50b/rules/common_1_6_Cyc.gml)
changes a bond order, introduces a bond and changes charge labels while
retaining a larger context. These demonstrate a real use case, not necessarily
a demand for a chematic importer.

A GitHub issue search on 2026-12-09 JST for `repo:kent-tokyo/chematic GML` and
for the quoted phrase `graph grammar` found no results. That search does not
measure private requests, external users, or synonyms, and is not evidence that
nobody needs the feature.

## Relationship to existing reactions

chematic already has mapped reaction SMARTS, prepared templates and
[multi-reactant matching](reaction-template-set.md). Simple charge, bond and
explicit-hydrogen edits can in principle be expressed as mapped reaction
patterns, but a similar-looking pattern is not proof that MØD and chematic
produce identical matches or products. No MØD-versus-chematic execution of the
linked rules was performed for this assessment.

The following require explicit contracts and differential tests before an
importer may claim semantic preservation:

- How left/right/context overlap, vertex identity and graph deletion map to
  reactant and product templates, including dangling-edge behavior.
- Exact graph-label matching versus chemical element, charge, aromaticity,
  isotope and stereochemistry interpretation, including term variables.
- Explicit hydrogen vertices versus implicit hydrogen inference and product
  sanitization; both can affect which matches and products exist.
- Application constraints, multi-component matches, match multiplicity,
  symmetric embeddings and product deduplication.
- Resource limits and unsupported labels, constraints or rewrite operations.

Reaction SMARTS is more expressive in some query dimensions; this assessment
does not claim that each individual GML constraint is impossible to encode in
SMARTS. What remains unverified is an automatic, semantics-preserving mapping
for the supported GML domain.

## Decision and next gate

Defer a production importer until a concrete user workflow and an independently
executable MØD fixture set are available. A future prototype should first
support a declared finite subset in an optional `chematic-rxn` feature,
reject unknown syntax and unsupported semantics with diagnostics, and compare
match sets and product graphs against a pinned MØD version on both positive
and negative examples. Include explicit-H, charge-changing, ring-closure,
constraint and deletion cases; report unsupported rules separately from
mismatches. Preserve external fixture licensing and provenance. Do not silently
translate a rule when its conditions cannot be represented.
