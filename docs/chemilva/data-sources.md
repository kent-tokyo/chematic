# Bundled data

Moved unchanged from `chematic-regulatory`. Code version (0.1.0), data version (the dataset id) and SDS schema version (1) are separate. Terms of the sources apply separately from the code licence; attribution and processing notes are in each file's `source` block and in [the crate README](https://github.com/kent-tokyo/chematic/blob/main/crates/chemilva-regulatory/README.md). No data was added. External snapshots load through `Catalog::from_json`, `Registry::from_json` and `RuleSet::from_json`. All files are under `crates/chemilva-regulatory/data/`.

## Processed datasets (matched at run time)

| Dataset file | Jurisdiction | Law | Version id | Period | Publisher and terms | Retrieved | Original |
|---|---|---|---|---|---|---|---|
| `jp-kakanho.json` | JP | JP-PRTR-SDS | `nite-jp-kakanho-2026-12-27-4068d8e568a6` | 2023-04-01 to 2026-12-27 (inclusive) | [National Institute of Technology and Evaluation (NITE)](https://www.nite.go.jp/chem/prtr/msds/msmate.html) | 2026-12-27 | `nite-kakanho-2026-12-27.xlsx` |
| `mixture/jp-prtr-rules.json` | JP | rules | `jp-prtr-sds-2b8cab842c74eaaf9121` | 2026-12-27 to 2026-12-28 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `mixture/prtr-order.json` |
| `mixture/jp-prtr-rules.json` | JP | rules | `jp-prtr-sds-2b8cab842c74eaaf9121` | 2026-12-27 to 2026-12-28 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `mixture/prtr-act.json` |
| `registry/jp-cscl-previous.json` | JP | jp_cscl | `jp_cscl-2026-12-27-5006bf3e22b8-adaa89cac8d7` | 2026-06-17 to 2026-11-22 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `registry/cscl-previous-law.json` |
| `registry/jp-cscl.json` | JP | jp_cscl | `jp_cscl-2026-12-27-dd67146c44d6-8369c9008070` | 2026-11-22 to 2026-12-28 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `registry/cscl-law.json` |
| `registry/jp-ishl.json` | JP | jp_ishl | `jp_ishl-2026-12-27-b486c1f13907-46c9a62b50ea` | 2026-04-01 to 2028-04-02 (end exclusive) | [Ministry of Health, Labour and Welfare (MHLW)](https://www.mhlw.go.jp/chosakuken/index.html) | 2026-12-27 | `registry/ishl-20260605.xlsx` |
| `registry/jp-pdscl-act.json` | JP | jp_pdscl | `jp_pdscl-2026-12-27-debf2748cccb-cf1133f7dacc` | 2025-06-01 to 2026-12-28 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `registry/pdscl-act.json` |
| `registry/jp-pdscl-order.json` | JP | jp_pdscl | `jp_pdscl-2026-12-27-9dd465f2d0c6-ccca0230975f` | 2025-11-01 to 2026-12-28 (end exclusive) | [e-Gov / Digital Agency](https://laws.e-gov.go.jp/terms) | 2026-12-27 | `registry/poisons-law.json` |

## File hashes (SHA-256)

Originals are the publisher's files as retrieved; processed files are derived from them. `tests/chemilva/baseline.json` checks every one.

| File | Kind | SHA-256 |
|---|---|---|
| `jp-kakanho.json` | processed | `8435fda8c3c889e81d41e8abe9c03fdd99dcca37aa162d6b4ef646c3ad18bd6c` |
| `mixture/jp-prtr-rules.json` | processed | `1b95e9f44fe719a229fbbe91b8024b86f1560af81ad48693218028d9db91779b` |
| `mixture/prtr-act.json` | original | `c9fc0c43d97f4765ef7994788c319c5a546234a8d0608ecfe020b0383fc4c867` |
| `mixture/prtr-order.json` | original | `6d2ae980880e5b1b2ca6a1ba3a0fd693b01f212303d2bab81ebfc74823a49190` |
| `nite-kakanho-2026-12-27.xlsx` | original | `4068d8e568a6da3c7a9af35ad5821851298af6be105cfea65d011fbfa422ec8b` |
| `registry/cscl-law.json` | original | `dd67146c44d6aff098014a9536d82ac8f0d23874edc55e4156b89203e6e0902f` |
| `registry/cscl-previous-law.json` | original | `5006bf3e22b8981c32569209923a81e51cb388d9e182ab9f4c6a3004f5c092e9` |
| `registry/ishl-20260605.xlsx` | original | `b486c1f13907865c83ee2b405dffbc318e7378bf57359a7c458521f4cbac94a6` |
| `registry/jp-cscl-previous.json` | processed | `addf7fb336db4968d8fa6b8d2f84fe86366f2278e5f90a4e449fe3560cd0d560` |
| `registry/jp-cscl.json` | processed | `0891da6a37e9e13c5a1fef4a4857adeaa77fb1da5f3de233cbc3279373d52a68` |
| `registry/jp-ishl.json` | processed | `d0780eddb4949b018dfdac21f84702b9a2644f389d6e5de7138232f594bf869b` |
| `registry/jp-pdscl-act.json` | processed | `4ae1ff326eef2244c2a8901ae134f4daffb73a0331fb11308387b7d885530ee2` |
| `registry/jp-pdscl-order.json` | processed | `3ffbebd42f4c153acada34680471d65d8bb6ec6085a6ea83129ffc214d2d3754` |
| `registry/pdscl-act.json` | original | `debf2748cccb476fbc0bfab80aba87b4490a064e83e87d6883d28dca5028d0fd` |
| `registry/poisons-law.json` | original | `9dd465f2d0c672997482f983ad1f137d49fb581e610c67a638eecdfe679de338` |
