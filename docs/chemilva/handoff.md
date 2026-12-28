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

`git revert`, in this order. A group cannot be reverted before the groups above
it: later commits edit files that earlier ones add. Steps 1 to 3 were rehearsed
in a clone, with `cargo check --locked` on the CLI, umbrella and Python crates
after step 3. After step 1, `cargo deny check` and the refactor budget pass.

1. sdsforge: `docs(chemilva): record rollback`, `docs(chemilva): sdsforge`,
   `build(chemilva): update docx-rs`, `build(chemilva): update calamine`,
   `feat(chemilva): port sdsforge`, `test(chemilva): freeze sdsforge`
2. Distribution (CI, publish guards, documentation): `build(chemilva): CI`
3. Detailed diagnostics: `feat(chemilva): per-area SDS diagnostics`
4. Python package, CLI, crate split: `feat(chemilva): add the chemilva Python`,
   `feat(chemilva): add the chemilva CLI`, `refactor(chemilva): move`,
   `test(chemilva): freeze pre-migration` (not rehearsed)

Reverting this document removes these steps; copy them first.

## Not verified

- Live LLM, PubChem and URL input.
- Linux and Windows.
- `chematic-py` Rust unit tests (they do not link locally; CI excludes them).
- The WASM and `chematic --features full` tests ran before the sdsforge port.
- MSRV: checked with 1.89.0; 1.88 is not installed.
- Two workspace tests fail on this machine with or without these changes:
  `tfd_matches_rdkit_2026_09_3` and
  `ring_and_nontetrahedral_depictions_match_rdkit_reference` (last-digit floats).

The lockfile also moves two crates chematic already used: `crc32fast`
1.5.1 → 1.5.6 and `libc` 0.2.189 → 0.2.192.

## Later candidates (not done)

SDS version comparison, re-evaluation across data versions, multilingual
identification, unit normalization, PDF/Excel import into the `chemilva-sds`
model, a standalone WASM package, a separate repository, and a Python binding
for `chemilva-mhlw`.
