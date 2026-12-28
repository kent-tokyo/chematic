# Handoff notes

Branch `claude/project-thread-4km10e`, from chematic `4c85ae8e4` (v1.3.16).
It includes chematic `main` up to `5fd25546f`.

## Open

1. The provider and model defaults of `chemilva mhlw` are those of sdsforge at
   `8c4d441` and were not checked against current provider documentation.
2. Whether a published Python wheel should include `chemilva.mhlw`.

## Rollback

Each change is its own commit; `git revert` the newest first. PDF handling
(`build(chemilva): use harumi 1.x`), the DOCX reader and writer, the HTML
parser, `eval-corpus`, `chemilva.mhlw` and the two result changes can be told
apart by their commit subjects. Reverting a dependency replacement makes
`cargo deny check` fail again.

## Not verified

- A real LLM provider, PubChem and URL input.
- `chematic-py` Rust unit tests (they do not link locally; CI excludes them).
- MSRV: checked with 1.89.0; 1.88 is not installed.
- Two workspace tests fail on the development Mac with or without these changes:
  `tfd_matches_rdkit_2026_09_3` and
  `ring_and_nontetrahedral_depictions_match_rdkit_reference` (last-digit floats).

## Next version candidates

- SDS enhancements prepared in the chematic project (not in 0.1.0): per-item
  verification status, normalized GHS comparison, units and version diff;
  structured sections 1, 2, 3, 14 and 15 with contradiction detection; CAS, name
  and structure matching, list matching and list-revision impact; MHLW JSON
  read and write (properties without a classification stay unspecified).
- Re-evaluation across data versions, multilingual identification, PDF/Excel
  import into the `chemilva-sds` model, a standalone WASM package, a separate
  repository.
