# Moving from sdsforge

The library is `chemilva-mhlw` (also `chemilva::mhlw` with the `mhlw` feature)
and the commands are `chemilva mhlw …` with the `mhlw` feature of
`chemilva-cli`. The feature is off by default. sdsforge itself is unchanged.

```bash
cargo run -p chemilva-cli --features mhlw -- mhlw validate -i tests/chemilva/mhlw/ethanol.json
```

```bash
cargo run -p chemilva-cli --features mhlw -- mhlw generate -i tests/chemilva/mhlw/single_substance_ethanol.yaml -o target/mhlw-demo --force
```

```rust
use chemilva_mhlw::{validate_typed, SdsRoot};

let sds: SdsRoot = serde_json::from_str("{}")?;
assert!(!validate_typed(&sds).is_empty());
```

| sdsforge | Chemilva |
|---|---|
| `sdsforge_core::*` | `chemilva_mhlw::*` |
| `sdsforge validate` / `generate` / `render` | `chemilva mhlw validate` / `generate` / `render` |
| `sdsforge to-json` / `assist` | `chemilva mhlw to-json` / `assist` |
| `sdsforge extract-text` / `detect-lang` | `chemilva mhlw extract-text` / `detect-lang` |

Exit statuses are those of sdsforge; the `validate` example above exits 1 because
the draft lacks most sections.

## Not ported

- The desktop GUI, REST server, `sdsconv` compatibility crates and Python package.
- `eval-corpus` and its external quality-check script, and the corpus files.
- The deprecated `to-docx`, `to-html` and `to-pdf` aliases (use `render --to`).
- The settings file: pass `--api-key` or set the provider's environment variable.
  A `.env` file is not read.
- Batch progress bars.
- chematic SMILES normalization: `generate --enrich` leaves PubChem structures
  un-normalized.

## How equivalence was checked

`scripts/checks/check_chemilva_mhlw_parity.py` records 71 offline cases from the
original binary and compares `chemilva mhlw` with them: exit status, stdout,
stderr and output files (DOCX by unzipped entries). PDF cases run with `--pdf`
on the recording machine only. LLM conversion, `assist` against a real provider,
URL input and PubChem were not run.
