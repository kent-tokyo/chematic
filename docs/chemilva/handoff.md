# Handoff notes

Branch `claude/project-thread-4km10e`, from chematic `4c85ae8e4` (v1.3.16).
Nothing was pushed or published.

## Open before pushing or publishing

1. **`cargo deny check` fails** because of `chemilva-mhlw`; it passes at
   `4c85ae8e4`. No exception was added to `deny.toml`.
   - Licences: `MPL-2.0` (`scraper` and its CSS parser, also used by `harumi`'s
     HTML feature) and `bzip2-1.0.6` (ZIP support) are not in the allow list.
   - `zip` advisories: old versions required by `docx-rs` and `docx-rust`.
     No newer release of either uses a fixed `zip`.
   - `lopdf` RUSTSEC-2026-0187, required by `harumi` 0.4.
   - Unmaintained `fxhash` and `ttf-parser`.
2. **`scripts/checks/check_refactor_budget.py` fails**: the ported code has three
   files over 1,500 lines and seven functions over the budget. The baseline
   (`validation/refactor_budget_v1.json`) was not changed; either add them there
   or split them in a change of its own.
3. `harumi` 1.x cannot subset CFF fonts (`required table glyf not found`), so
   PDF rendering stays on 0.4.
4. Names, licences and data terms: see [Release procedure](release.md).
5. The provider and model defaults are those of sdsforge at `8c4d441` and were
   not checked against current provider documentation.

## Rollback

Revert the commits, newest first. Each group is independent of the ones listed
above it.

| Group | Commits (subject prefix) |
|---|---|
| sdsforge dependency updates | `build(chemilva): update docx-rs`, `build(chemilva): update calamine` |
| sdsforge port | `feat(chemilva): port sdsforge`, `test(chemilva): freeze sdsforge` |
| CI, docs, publish guards | `build(chemilva): CI` |
| Detailed diagnostics | `feat(chemilva): per-area SDS diagnostics` |
| Python package and CLI | `feat(chemilva): add the chemilva Python`, `feat(chemilva): add the chemilva CLI` |
| Crate split | `refactor(chemilva): move`, `test(chemilva): freeze pre-migration` |

## Later candidates (not done)

SDS version comparison, re-evaluation across data versions, multilingual
identification, unit normalization, PDF/Excel import into the `chemilva-sds`
model, a standalone WASM package, a separate repository, and a Python binding
for `chemilva-mhlw`.
